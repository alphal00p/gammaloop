//! Pair-selection policies for products inside a tensor network.
//!
//! These types are execution-time policies. Each decision inspects the current
//! operands, contracts a selected pair through [`crate::contraction::Contract`],
//! and replaces those operands with the result. The chosen pairs are logged as
//! [`ProductPairs`], which [`ProductContraction::replay`] contracts again
//! without rescoring them (see [`super::ExecutionPlan`]).

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fmt::{Debug, Display, Formatter, Result as FmtResult};
use std::marker::PhantomData;
use std::ops::{AddAssign, MulAssign};
use std::sync::OnceLock;

use eyre::eyre;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::Hedge;
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};

use crate::algebra::ScalarMul;
use crate::contraction::Contract;
use crate::network::graph::{
    NetworkEdge, NetworkLeaf, NetworkNode, NetworkOp, NetworkOperation, ScaledTensorRef,
};
use crate::structure::permuted::ApplyPendingIndexPermutation;
use crate::structure::representation::{LibrarySlot, RepName};
use crate::structure::slot::{AbsInd, DualSlotTo, IsAbstractSlot};
use crate::structure::{Canonicalized, HasStructure, StructureContract, TensorStructure};

use super::graph::NetworkGraph;
use super::library::{Library, LibraryTensor};
use super::plan::{OperandId, ProductPairs};
use super::store::{NetworkStoreAccess, SharedComponentCounts, SharingCostProfile};
use super::{
    FastTensorSum, FastTensorSumContract, FastTensorSumContractible, Ref, TensorCommonFactor,
    TensorContractionPairEstimate, TensorContractionProfile, TensorNetworkError, profile,
};

const MAX_LAZY_TENSOR_SUM_DISTRIBUTED_TERMS: usize = 96;

pub(super) fn max_lazy_tensor_sum_distributed_terms() -> usize {
    static VALUE: OnceLock<usize> = OnceLock::new();
    *VALUE.get_or_init(|| {
        env::var("SPENSO_NETWORK_MAX_LAZY_DISTRIBUTED_TERMS")
            .ok()
            .and_then(|value| value.parse::<usize>().ok())
            .unwrap_or(MAX_LAZY_TENSOR_SUM_DISTRIBUTED_TERMS)
    })
}

/// Upper bound for exact sparse-join estimation during pair scoring.
const EXACT_JOIN_LIMIT: usize = 20_000;

/// One component of the lexicographic pair score.
///
/// Every component is an estimate where smaller is better; a
/// [`PairScorePolicy`] lists the components it compares, most significant
/// first.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ScoreKey {
    /// Number of free slots in the pair result.
    ResultRank,
    /// Estimated number of stored output components.
    EstimatedOutputEntries,
    /// Full dense size of the pair result.
    OutputDenseSize,
    /// Largest estimated products accumulated per output entry.
    MaxOutputEntryProducts,
    /// Prefers a pair with at least one simple numeric tensor.
    SimpleTensorPenalty,
    /// Prefers a pair with an extractable common factor.
    CommonFactorPenalty,
    /// Estimated total symbolic byte/term multiplication work.
    AtomWork,
    /// Estimated worst-case growth of one symbolic output entry.
    MaxEntryGrowth,
    /// Product of the operands' stored-entry counts.
    EntryWork,
    /// Prefers more matched slots.
    InverseDegree,
    /// Estimated symbolic payload of the joined entry products.
    EstimatedOutputBytes,
    /// Estimated symbolic multiplication work of the joined entry products.
    EstimatedSymbolicWork,
    /// Estimated entry products plus the shared definitions the pair is
    /// expected to introduce.
    ///
    /// Definitions are estimated only while the executing store reports a
    /// [`SharingCostProfile`], as the store of
    /// `Network::execute_with_sharing` does until a finite-field coefficient
    /// disables sharing. Otherwise, and for concrete or fully protected
    /// operands, the component equals the estimated product count.
    DagWork,
}

/// Reports whether `order` compares any of `keys`.
const fn order_uses_any(order: &[ScoreKey], keys: &[ScoreKey]) -> bool {
    let mut position = 0;
    while position < order.len() {
        let mut key = 0;
        while key < keys.len() {
            if order[position] as u8 == keys[key] as u8 {
                return true;
            }
            key += 1;
        }
        position += 1;
    }
    false
}

/// Components read from the sparse-join estimate.
const SPARSE_ESTIMATE_KEYS: &[ScoreKey] = &[
    ScoreKey::EstimatedOutputEntries,
    ScoreKey::MaxOutputEntryProducts,
    ScoreKey::EstimatedOutputBytes,
    ScoreKey::EstimatedSymbolicWork,
    ScoreKey::DagWork,
];

/// Components read from the estimated product count, which pair scoring caps
/// at the output size times the contracted size for operands with unique
/// coordinates.
const CAPPED_PRODUCT_KEYS: &[ScoreKey] = &[
    ScoreKey::EstimatedOutputBytes,
    ScoreKey::EstimatedSymbolicWork,
    ScoreKey::DagWork,
];

/// Lexicographic score order of a greedy pair-selection policy.
///
/// The order is fixed at compile time; the helpers below are evaluated in
/// constant context, so a policy that never reads an estimate does not pay for
/// computing it.
pub(super) trait PairScorePolicy {
    /// Compared components, most significant first.
    const ORDER: &'static [ScoreKey];

    /// Whether pair scoring needs the exact or profile sparse-join estimate.
    fn needs_sparse_estimate() -> bool {
        const { order_uses_any(Self::ORDER, SPARSE_ESTIMATE_KEYS) }
    }

    /// Whether pair scoring caps the estimated product count.
    fn needs_capped_products() -> bool {
        const { order_uses_any(Self::ORDER, CAPPED_PRODUCT_KEYS) }
    }

    /// Whether pair scoring needs the dense size of the pair result.
    fn needs_output_dense_size() -> bool {
        const {
            order_uses_any(Self::ORDER, SPARSE_ESTIMATE_KEYS)
                || order_uses_any(Self::ORDER, &[ScoreKey::OutputDenseSize])
        }
    }

    /// Whether pair scoring reads the executing store's sharing profile.
    fn uses_dag_work() -> bool {
        const { order_uses_any(Self::ORDER, &[ScoreKey::DagWork]) }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct ResultRankPairScore {
    estimated_output_bytes: u128,
    estimated_symbolic_work: u128,
    result_rank: u128,
    estimated_output_entries: u128,
    output_dense_size: u128,
    max_output_entry_products: u128,
    simple_tensor_penalty: u128,
    common_factor_penalty: u128,
    atom_work: u128,
    max_entry_growth: u128,
    entry_work: u128,
    inverse_degree: u128,
    dag_work: u128,
}

/// Scoring inputs of one product operand: its storage profile, its number of
/// lazy-sum terms and, while the executing store shares components, how its
/// symbolic components classify under the sharing policy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct OperandCost {
    pub(super) profile: TensorContractionProfile,
    pub(super) shared: SharedComponentCounts,
    /// Terms of the lazy tensor sum the operand stands for; one for a single
    /// tensor.
    pub(super) terms: usize,
}

impl OperandCost {
    /// Mean encoded size, in bytes, of one stored component.
    fn mean_component_bytes(&self) -> u128 {
        (self.profile.total_bytes.max(1) as u128).div_ceil(self.profile.entries.max(1) as u128)
    }

    /// Definitions introduced when execution sums this lazy tensor sum into
    /// one tensor before contracting it: one per summed component whose terms
    /// together reach `min_bytes`, estimated from the mean component size.
    fn materialized_sum_definitions(&self, shares: &ComponentShares, min_bytes: u128) -> u128 {
        if self.terms <= 1 || shares.numeric_only() {
            return 0;
        }
        let terms = self.terms as u128;
        if terms.saturating_mul(self.mean_component_bytes()) < min_bytes {
            return 0;
        }
        let components = (self.profile.entries.max(1) as u128).div_ceil(terms);
        scale_by_fraction(components, shares.unprotected, shares.nonzero)
    }
}

/// Scoring inputs of the product operand made of `terms`, a lazy tensor sum
/// when it holds several, gathered in one pass over the terms.
///
/// While `sharing` is active the store also classifies each term's
/// components, and the operand profile counts every internal handle in them
/// at [`SharingCostProfile::handle_bytes`]. The encoded size of a handle
/// depends on its definition index, so the scores then depend neither on the
/// run identifier of the execution nor on the numbering of its definitions.
pub(super) fn operand_cost<Sc, Store>(
    executor: &Store,
    terms: &[ScaledTensorRef],
    sharing: Option<SharingCostProfile>,
) -> OperandCost
where
    Store: NetworkStoreAccess,
    Store::Tensor: FastTensorSumContractible<Sc>,
{
    let mut profile = TensorContractionProfile {
        entries: 0,
        total_terms: 0,
        max_terms: 0,
        total_bytes: 0,
        max_bytes: 0,
        common_factor_count: 0,
        simple_tensor: true,
    };
    let mut shared = SharedComponentCounts::default();

    for term in terms {
        let mut term_profile = executor.tensor(term.tensor).contraction_profile();
        if sharing.is_some() {
            let counts = executor.shared_component_counts(term);
            if counts.symbolic > 0 {
                term_profile.total_bytes = counts.bytes.max(1);
                term_profile.max_bytes = counts.max_bytes.max(1);
            }
            shared += counts;
        }
        profile.entries = profile.entries.saturating_add(term_profile.entries);
        profile.total_terms = profile.total_terms.saturating_add(term_profile.total_terms);
        profile.max_terms = profile.max_terms.max(term_profile.max_terms);
        profile.total_bytes = profile.total_bytes.saturating_add(term_profile.total_bytes);
        profile.max_bytes = profile.max_bytes.max(term_profile.max_bytes);
        profile.common_factor_count = profile
            .common_factor_count
            .saturating_add(term_profile.common_factor_count);
        profile.simple_tensor &= term_profile.simple_tensor && term.scale.is_none();
    }

    profile.entries = profile.entries.max(1);
    profile.total_terms = profile.total_terms.max(1);
    profile.max_terms = profile.max_terms.max(1);
    profile.total_bytes = profile.total_bytes.max(1);
    profile.max_bytes = profile.max_bytes.max(1);

    OperandCost {
        profile,
        shared,
        terms: terms.len(),
    }
}

/// How the explicitly stored components of one operand take part in
/// sharing, derived from its [`SharedComponentCounts`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ComponentShares {
    /// Nonzero components; zero components form no products.
    nonzero: usize,
    /// Nonzero components that mention no protected symbol, which may enter
    /// a shared sum.
    unprotected: usize,
    /// Unprotected components that are not numbers, the only ones whose
    /// products can become definitions.
    symbolic: usize,
}

impl ComponentShares {
    /// The shares of `counts`, or `None` when the operand forms no product
    /// that sharing rewrites: it stores no classified symbolic component (a
    /// concrete tensor, or components the store cannot visit), every
    /// component is zero, or every nonzero component is protected.
    fn of(counts: &SharedComponentCounts) -> Option<Self> {
        let nonzero = counts.symbolic.saturating_sub(counts.zero);
        let unprotected = nonzero.saturating_sub(counts.protected);
        (unprotected > 0).then(|| Self {
            nonzero,
            unprotected,
            symbolic: counts
                .symbolic
                .saturating_sub(counts.numeric)
                .saturating_sub(counts.protected),
        })
    }

    /// Whether every unprotected nonzero component is a number, so products
    /// with it are rational multiples of the other operand's components.
    fn numeric_only(&self) -> bool {
        self.symbolic == 0
    }
}

/// Scales `value` by `numerator / denominator`, rounding down; a fraction of
/// at least one leaves `value` unchanged.
///
/// Writing `value = q * denominator + r`, the result is exactly
/// `q * numerator + r * numerator / denominator`. Since
/// `numerator < denominator`, `q * numerator <= value`, and since both are
/// `usize`, `r * numerator < denominator^2 < 2^128` on targets whose `usize`
/// has at most 64 bits, so no step overflows there; the saturating steps only
/// keep wider targets panic-free. The result is therefore nondecreasing in
/// `value` and in `numerator`.
fn scale_by_fraction(value: u128, numerator: usize, denominator: usize) -> u128 {
    if numerator >= denominator {
        return value;
    }
    let numerator = numerator as u128;
    let denominator = denominator as u128;
    (value / denominator)
        .saturating_mul(numerator)
        .saturating_add((value % denominator).saturating_mul(numerator) / denominator)
}

/// Estimates how many shared definitions contracting `left` with `right`
/// introduces under `sharing`, following the rewriting rules of
/// `Network::execute_with_sharing`.
///
/// Products with a zero component vanish, so the estimated products are
/// first scaled to the fraction of nonzero components of each operand. A
/// product of two symbolic components whose mean encoded sizes reach
/// `min_bytes` becomes one definition and appears in its output sum as a
/// handle of [`SharingCostProfile::handle_bytes`] bytes. A product with a
/// numeric component is a rational multiple of a component that is already
/// shared or small, and sharing strips that coefficient, so it introduces no
/// product definition. An output component summing several terms that
/// together reach `min_bytes` becomes another definition. Only the fraction
/// of products and output components whose operands mention no protected
/// symbol can be shared.
///
/// Lazy tensor sums are contracted term pair by term pair while there are at
/// most `max_lazy_tensor_sum_distributed_terms()` term pairs, and every term
/// pair keeps its own output components, so the output components number
/// `estimated_output_entries` per term pair. With more term pairs, execution
/// first sums each multi-term operand into one tensor, which introduces the
/// definitions of [`OperandCost::materialized_sum_definitions`] and leaves
/// one term pair with a corresponding share of the products. The fused
/// numeric fast path for sparse lazy sums is estimated like distributed
/// execution.
///
/// Without `sharing`, when an operand has no unprotected nonzero symbolic
/// component, or when both operands are numeric, the estimate is zero.
///
/// Every input is an aggregate profile and all arithmetic saturates, so the
/// estimate is deterministic, independent of hashing, and nondecreasing in the
/// product count. It is not globally monotone in `min_bytes` or the
/// output-component count: raising `min_bytes` above the product size can keep
/// products from shrinking to handles and push enclosing sums over `min_bytes`,
/// and spreading a fixed product count over more output components leaves fewer
/// terms per sum so fewer sums reach `min_bytes`. It ignores deduplication
/// against existing definitions.
pub(super) fn estimated_definitions_created(
    sharing: Option<SharingCostProfile>,
    left: &OperandCost,
    right: &OperandCost,
    pair: &TensorContractionPairEstimate,
) -> u128 {
    let Some(sharing) = sharing else {
        return 0;
    };
    let (Some(left_shares), Some(right_shares)) = (
        ComponentShares::of(&left.shared),
        ComponentShares::of(&right.shared),
    ) else {
        return 0;
    };
    if left_shares.numeric_only() && right_shares.numeric_only() {
        return 0;
    }
    let products = scale_by_fraction(
        pair.estimated_products,
        left_shares.nonzero,
        left.shared.symbolic,
    );
    let products = scale_by_fraction(products, right_shares.nonzero, right.shared.symbolic);
    if products == 0 {
        return 0;
    }
    let min_bytes = sharing.min_bytes as u128;

    let term_pairs = (left.terms.max(1) as u128).saturating_mul(right.terms.max(1) as u128);
    let distributed =
        term_pairs == 1 || term_pairs <= max_lazy_tensor_sum_distributed_terms() as u128;
    let (products, output_copies, materialized_definitions) = if distributed {
        (products, term_pairs, 0)
    } else {
        (
            products.div_ceil(term_pairs),
            1,
            left.materialized_sum_definitions(&left_shares, min_bytes)
                .saturating_add(right.materialized_sum_definitions(&right_shares, min_bytes)),
        )
    };
    let outputs = pair
        .estimated_output_entries
        .max(1)
        .saturating_mul(output_copies)
        .min(products);

    let left_bytes = left.mean_component_bytes();
    let right_bytes = right.mean_component_bytes();
    let (product_definitions, term_bytes) = if left_shares.numeric_only() {
        (0, right_bytes)
    } else if right_shares.numeric_only() {
        (0, left_bytes)
    } else {
        let product_bytes = left_bytes.saturating_add(right_bytes);
        if product_bytes >= min_bytes {
            let shared = scale_by_fraction(products, left_shares.symbolic, left_shares.nonzero);
            (
                scale_by_fraction(shared, right_shares.symbolic, right_shares.nonzero),
                sharing.handle_bytes.max(1) as u128,
            )
        } else {
            (0, product_bytes)
        }
    };
    let terms_per_output = products.div_ceil(outputs);
    let sum_definitions =
        if terms_per_output > 1 && terms_per_output.saturating_mul(term_bytes) >= min_bytes {
            let shared = scale_by_fraction(outputs, left_shares.unprotected, left_shares.nonzero);
            scale_by_fraction(shared, right_shares.unprotected, right_shares.nonzero)
        } else {
            0
        };
    product_definitions
        .saturating_add(sum_definitions)
        .saturating_add(materialized_definitions)
}

/// The sharing profile that DAG-aware scoring reads, queried only when `P`
/// compares [`ScoreKey::DagWork`], so other policies never inspect the store's
/// sharing state.
fn dag_sharing_profile<Store, P>(executor: &Store) -> Option<SharingCostProfile>
where
    Store: NetworkStoreAccess,
    P: PairScorePolicy,
{
    if P::uses_dag_work() {
        executor.sharing_cost_profile()
    } else {
        None
    }
}

impl ResultRankPairScore {
    fn new(
        result_rank: u32,
        degree: u32,
        left: TensorContractionProfile,
        right: TensorContractionProfile,
        pair: super::TensorContractionPairEstimate,
        estimated_definitions: u128,
    ) -> Self {
        let left_entries = left.entries.max(1) as u128;
        let right_entries = right.entries.max(1) as u128;
        let left_terms = left.total_terms.max(1) as u128;
        let right_terms = right.total_terms.max(1) as u128;
        let left_bytes = left.total_bytes.max(1) as u128;
        let right_bytes = right.total_bytes.max(1) as u128;
        let left_max_terms = left.max_terms.max(1) as u128;
        let right_max_terms = right.max_terms.max(1) as u128;
        let left_max_bytes = left.max_bytes.max(1) as u128;
        let right_max_bytes = right.max_bytes.max(1) as u128;
        let left_mean_bytes = left_bytes.div_ceil(left_entries);
        let right_mean_bytes = right_bytes.div_ceil(right_entries);
        let left_mean_terms = left_terms.div_ceil(left_entries);
        let right_mean_terms = right_terms.div_ceil(right_entries);

        Self {
            estimated_output_bytes: pair
                .estimated_products
                .saturating_mul(left_mean_bytes.saturating_add(right_mean_bytes)),
            estimated_symbolic_work: pair.estimated_products.saturating_mul(
                left_mean_bytes
                    .saturating_mul(right_mean_terms)
                    .saturating_add(right_mean_bytes.saturating_mul(left_mean_terms)),
            ),
            result_rank: result_rank as u128,
            estimated_output_entries: pair.estimated_output_entries,
            output_dense_size: pair.output_dense_size,
            max_output_entry_products: pair.max_output_entry_products,
            simple_tensor_penalty: pair.simple_tensor_penalty,
            common_factor_penalty: pair.common_factor_penalty,
            atom_work: left_bytes
                .saturating_mul(right_terms)
                .saturating_add(right_bytes.saturating_mul(left_terms)),
            max_entry_growth: left_max_bytes
                .saturating_mul(right_max_terms)
                .saturating_add(right_max_bytes.saturating_mul(left_max_terms)),
            entry_work: left_entries.saturating_mul(right_entries),
            inverse_degree: (u32::MAX - degree) as u128,
            dag_work: pair
                .estimated_products
                .saturating_add(estimated_definitions),
        }
    }

    /// Whether `self` precedes `other` in the lexicographic `order`.
    fn less_by(&self, other: &Self, order: &[ScoreKey]) -> bool {
        for &key in order {
            let left = self.component(key);
            let right = other.component(key);
            if left != right {
                return left < right;
            }
        }
        false
    }

    fn component(&self, key: ScoreKey) -> u128 {
        match key {
            ScoreKey::EstimatedOutputBytes => self.estimated_output_bytes,
            ScoreKey::EstimatedSymbolicWork => self.estimated_symbolic_work,
            ScoreKey::ResultRank => self.result_rank,
            ScoreKey::EstimatedOutputEntries => self.estimated_output_entries,
            ScoreKey::OutputDenseSize => self.output_dense_size,
            ScoreKey::MaxOutputEntryProducts => self.max_output_entry_products,
            ScoreKey::SimpleTensorPenalty => self.simple_tensor_penalty,
            ScoreKey::CommonFactorPenalty => self.common_factor_penalty,
            ScoreKey::AtomWork => self.atom_work,
            ScoreKey::MaxEntryGrowth => self.max_entry_growth,
            ScoreKey::EntryWork => self.entry_work,
            ScoreKey::InverseDegree => self.inverse_degree,
            ScoreKey::DagWork => self.dag_work,
        }
    }
}

/// Implements `Default`, `Debug`, `Clone` and `Copy` for zero-sized strategy
/// markers without requiring the same traits of their type parameters.
macro_rules! strategy_marker_impls {
    ($($strategy:ident<$($param:ident),*>),+ $(,)?) => {$(
        impl<$($param),*> Default for $strategy<$($param),*> {
            fn default() -> Self {
                Self {
                    phantom: PhantomData,
                }
            }
        }

        impl<$($param),*> Clone for $strategy<$($param),*> {
            fn clone(&self) -> Self {
                *self
            }
        }

        impl<$($param),*> Copy for $strategy<$($param),*> {}

        impl<$($param),*> Debug for $strategy<$($param),*> {
            fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
                formatter.write_str(stringify!($strategy))
            }
        }
    )+};
}

/// Repeatedly contracts the pair with the fewest matching slot pairs.
///
/// Pairs with at least one structural match are preferred to exterior products.
/// When no matched pair remains, disjoint factors are combined by exterior
/// product. Each selection scans the current operand pairs, so pair selection
/// alone is quadratic in the number of remaining tensor operands.
///
/// `CStrat` is forwarded to direct [`Contract`] implementations.
pub struct SmallestDegree<CStrat = ()> {
    phantom: PhantomData<CStrat>,
}

/// Contracts at most `N` pairs of one ready product per invocation, choosing
/// each pair as the greedy order `C` does.
///
/// `C` is one of [`SmallestDegree`], [`MinResultRank`],
/// [`MinIntermediateCost`] or [`MinDagWork`]. Each step contracts the pair
/// that `C` selects next, preferring pairs that share a slot to exterior
/// products, and folds the scalar operands afterwards. The default `N = 1`
/// contracts one pair per invocation.
///
/// This supports in-place partial graph rewriting. It is useful with an
/// execution strategy that repeatedly revisits the updated product, such as
/// [`Steps`](super::Steps); it is not a stored plan or a global limit on a
/// complete network execution, and [`super::Network::execute_recorded`]
/// rejects it. Execution with [`super::Sequential`] revisits the product
/// until it is contracted.
///
/// ```rust
/// use spenso::{
///     network::{
///         ExecutionResult, Incremental, MinResultRank, Network, Sequential, Steps,
///         library::{DummyKey, DummyLibrary, DummyLibraryTensor, panicing::ErroringLibrary},
///         store::NetworkStore,
///     },
///     structure::{
///         OrderedStructure,
///         representation::{Euclidean, RepName},
///     },
///     tensors::data::DenseTensor,
/// };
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
/// let tensors = DummyLibrary::new();
/// let functions = ErroringLibrary::new();
///
/// // A[i,j] B[j,k] c[k] needs two pair contractions.
/// let mut network = tensor(&[0, 1], vec![1.0, 2.0, 3.0, 4.0])
///     * tensor(&[1, 2], vec![5.0, 6.0, 7.0, 8.0])
///     * tensor(&[2], vec![2.0, 3.0]);
/// network
///     .execute::<Steps<1>, Incremental<MinResultRank>, LibraryTensor, _, _>(
///         &tensors, &functions,
///     )
///     .unwrap();
/// assert!(network.result_tensor::<LibraryTensor, _>(&tensors).is_err());
///
/// network
///     .execute::<Sequential, Incremental<MinResultRank>, LibraryTensor, _, _>(
///         &tensors, &functions,
///     )
///     .unwrap();
/// let ExecutionResult::Val(result) =
///     network.result_tensor::<LibraryTensor, _>(&tensors).unwrap()
/// else {
///     panic!("a nonempty product must produce a concrete value");
/// };
/// assert_eq!(result.data, vec![104.0, 236.0]);
/// ```
pub struct Incremental<C = SmallestDegree, const N: usize = 1> {
    phantom: PhantomData<C>,
}

/// Repeatedly contracts the pair with the smallest result rank.
///
/// Ties are broken by the estimated sparse output, the dense output size, the
/// symbolic expression work and finally the contraction degree. The strategy
/// first consumes structurally matched pairs, then combines remaining disjoint
/// factors by exterior product.
///
/// Pair selection scans all current operand pairs and may additionally inspect
/// tensor storage profiles. It recomputes this score after every contraction.
/// [`super::Network::execute_recorded`] retains the chosen pairs in an
/// [`super::ExecutionPlan`], which replays them without rescoring. `CStrat` is
/// forwarded to direct [`Contract`] implementations.
pub struct MinResultRank<CStrat = ()> {
    phantom: PhantomData<CStrat>,
}

/// Repeatedly contracts the pair with the smallest symbolic intermediate.
///
/// Pairs are compared by the estimated symbolic payload of their joined entry
/// products before cancellations, then by sparse and dense output size, with
/// the result rank as a late tie-breaker. The payload estimate is a cost
/// heuristic, not an allocation measurement: four products of large symbolic
/// entries can cost more than eight products of tiny entries despite their
/// lower rank. Dense volume remains meaningful for backends without symbolic
/// profiles. Scalar, trace, library and exterior-product handling match
/// [`MinResultRank`].
///
/// This is the default order of [`ContractionOrder`] and of
/// [`Network::contract`](super::Network::contract).
pub struct MinIntermediateCost<CStrat = ()> {
    phantom: PhantomData<CStrat>,
}

/// Contracts the pair that adds the least work to the shared expression DAG,
/// with the same scalar, trace, library and exterior-product rules as
/// [`MinResultRank`].
///
/// Each candidate pair is scored by its estimated entry products plus, under
/// `Network::execute_with_sharing`, the shared definitions its result is
/// expected to introduce, so pairs whose many large output sums would each
/// become a definition lose to pairs with smaller or numeric operands. Ties
/// fall back to the symbolic intermediate size and the structural estimates of
/// [`MinIntermediateCost`]. Pair selection stays greedy: no subset of operands
/// is optimized jointly.
///
/// Without active sharing no definitions are estimated and the score is the
/// product count, so the choice stays deterministic. This is the case for
/// [`Network::execute`], for concrete tensors, after sharing has disabled
/// itself for a finite-field coefficient, and for
/// [`Network::execute_factorized`]: factorized execution has no sharing store,
/// so there `MinDagWork` is a product-count-first variant of
/// [`MinIntermediateCost`].
///
/// Here `A[i,j] B[j,k]` has more products than `B[j,k] w[k,p,q]` with
/// two-dimensional `p` and `q`, although `B w` has the higher result rank, so
/// this strategy contracts `B w` first, where [`MinResultRank`] contracts
/// `A B` and introduces more definitions:
///
#[cfg_attr(feature = "symbolica", doc = "```rust")]
#[cfg_attr(not(feature = "symbolica"), doc = "```rust,ignore")]
/// # use std::error::Error;
/// use spenso::network::library::panicing::ErroringLibrary;
/// use spenso::network::library::{DummyKey, DummyLibrary};
/// use spenso::network::store::NetworkStore;
/// use spenso::network::{
///     ComponentSharingPolicy, ExecutionResult, MinDagWork, MinResultRank, Network, ScalarAliases,
/// };
/// use spenso::structure::representation::{Euclidean, RepName};
/// use spenso::structure::{OrderedStructure, TensorStructure};
/// use spenso::tensors::data::{DataTensor, DenseTensor};
/// use spenso::tensors::parametric::ParamTensor;
/// use symbolica::atom::{Atom, AtomCore};
/// use symbolica::parse;
///
/// type Tensor = ParamTensor<OrderedStructure<Euclidean>>;
/// type Net = Network<NetworkStore<Tensor, Atom>, DummyKey, DummyKey>;
///
/// // A tensor with components `name_n + x name_{n+1}` over the given slots.
/// let tensor = |name: &str, slots: &[(usize, usize)]| {
///     let rep = Euclidean {};
///     let slots = slots.iter().map(|&(dim, id)| rep.new_slot(dim, id)).collect();
///     let structure = OrderedStructure::new(slots).into_canonical();
///     let data = (0..structure.size().unwrap())
///         .map(|n| parse!(format!("{name}{n} + x * {name}{}", n + 1)))
///         .collect();
///     Net::from_tensor(ParamTensor::composite(DataTensor::Dense(DenseTensor {
///         data,
///         structure,
///     })))
/// };
/// let build = || {
///     tensor("a", &[(6, 0), (6, 1)])
///         * tensor("b", &[(6, 1), (6, 2)])
///         * tensor("w", &[(6, 2), (2, 3), (2, 4)])
/// };
/// let tensors = DummyLibrary::<Tensor, DummyKey>::new();
/// let functions = ErroringLibrary::<DummyKey>::new();
/// let policy = ComponentSharingPolicy::new(64);
///
/// let mut by_dag = build();
/// let mut dag_aliases = ScalarAliases::default();
/// let dag = by_dag
///     .execute_with_sharing::<MinDagWork, _, _>(
///         &tensors,
///         &functions,
///         &policy,
///         &mut dag_aliases,
///     )?;
/// let mut by_rank = build();
/// let mut rank_aliases = ScalarAliases::default();
/// let rank = by_rank
///     .execute_with_sharing::<MinResultRank, _, _>(
///         &tensors,
///         &functions,
///         &policy,
///         &mut rank_aliases,
///     )?;
/// assert!(dag.definitions < rank.definitions);
///
/// // The shared components resolve to the value of ordinary execution, which
/// // contracts in the same order.
/// let mut eager = build();
/// eager.contract_with::<MinDagWork, _, _, _>(&tensors, &functions)?;
/// let ExecutionResult::Val(expected) = eager.result_tensor(&tensors)? else {
///     panic!("the product has open slots");
/// };
/// let ExecutionResult::Val(shared) = by_dag.result_tensor(&tensors)? else {
///     panic!("the product has open slots");
/// };
/// let (DataTensor::Dense(expected), DataTensor::Dense(shared)) =
///     (&expected.tensor, &shared.tensor)
/// else {
///     panic!("dense operands give a dense result");
/// };
/// assert_eq!(expected.structure, shared.structure);
/// for (expected, shared) in expected.data.iter().zip(&shared.data) {
///     let resolved = by_dag.resolve_scalar_aliases(&dag_aliases, shared.clone());
///     assert_eq!((resolved - expected).expand(), Atom::Zero);
/// }
/// # Ok::<(), Box<dyn Error>>(())
/// ```
///
/// [`Network::execute`]: super::Network::execute
/// [`Network::execute_factorized`]: super::Network::execute_factorized
pub struct MinDagWork<CStrat = ()> {
    phantom: PhantomData<CStrat>,
}

/// Contracts scalar factors but leaves distinct nonscalar tensor factors
/// uncontracted.
///
/// Use this for scalar-only execution stages. Extracting one final result still
/// fails if a product contains multiple nonscalar operands afterward.
pub struct ContractScalars<CStrat = ()> {
    phantom: PhantomData<CStrat>,
}

strategy_marker_impls!(
    SmallestDegree<CStrat>,
    MinResultRank<CStrat>,
    MinIntermediateCost<CStrat>,
    MinDagWork<CStrat>,
    ContractScalars<CStrat>,
);

impl<C, const N: usize> Default for Incremental<C, N> {
    fn default() -> Self {
        Self {
            phantom: PhantomData,
        }
    }
}

impl<C, const N: usize> Clone for Incremental<C, N> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<C, const N: usize> Copy for Incremental<C, N> {}

impl<C: Debug + Default, const N: usize> Debug for Incremental<C, N> {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        write!(formatter, "Incremental<{:?}, {N}>", C::default())
    }
}

impl<CStrat> PairScorePolicy for MinResultRank<CStrat> {
    const ORDER: &'static [ScoreKey] = &[
        ScoreKey::ResultRank,
        ScoreKey::EstimatedOutputEntries,
        ScoreKey::OutputDenseSize,
        ScoreKey::MaxOutputEntryProducts,
        ScoreKey::SimpleTensorPenalty,
        ScoreKey::CommonFactorPenalty,
        ScoreKey::AtomWork,
        ScoreKey::MaxEntryGrowth,
        ScoreKey::EntryWork,
        ScoreKey::InverseDegree,
    ];
}

impl<CStrat> PairScorePolicy for MinIntermediateCost<CStrat> {
    const ORDER: &'static [ScoreKey] = &[
        ScoreKey::EstimatedOutputBytes,
        ScoreKey::EstimatedSymbolicWork,
        ScoreKey::EstimatedOutputEntries,
        ScoreKey::OutputDenseSize,
        ScoreKey::MaxOutputEntryProducts,
        ScoreKey::SimpleTensorPenalty,
        ScoreKey::CommonFactorPenalty,
        ScoreKey::MaxEntryGrowth,
        ScoreKey::AtomWork,
        ScoreKey::EntryWork,
        ScoreKey::ResultRank,
        ScoreKey::InverseDegree,
    ];
}

impl<CStrat> PairScorePolicy for MinDagWork<CStrat> {
    const ORDER: &'static [ScoreKey] = &[
        ScoreKey::DagWork,
        ScoreKey::EstimatedOutputBytes,
        ScoreKey::EstimatedSymbolicWork,
        ScoreKey::EstimatedOutputEntries,
        ScoreKey::ResultRank,
        ScoreKey::OutputDenseSize,
        ScoreKey::MaxOutputEntryProducts,
        ScoreKey::SimpleTensorPenalty,
        ScoreKey::CommonFactorPenalty,
        ScoreKey::MaxEntryGrowth,
        ScoreKey::AtomWork,
        ScoreKey::EntryWork,
        ScoreKey::InverseDegree,
    ];
}

/// Runtime selection of the greedy pair-selection order used by
/// [`Network::execute_with_order`](super::Network::execute_with_order) and
/// [`Network::execute_parallel_with_order`](super::Network::execute_parallel_with_order).
///
/// Each variant names one contraction strategy:
///
/// ```
/// use spenso::network::ContractionOrder;
///
/// assert_eq!(ContractionOrder::default(), ContractionOrder::IntermediateCost);
/// ```
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum ContractionOrder {
    /// [`MinIntermediateCost`].
    #[default]
    IntermediateCost,
    /// [`MinResultRank`].
    ResultRank,
    /// [`SmallestDegree`].
    SmallestDegree,
    /// [`MinDagWork`].
    DagWork,
}

/// Selects and evaluates tensor pairs inside one ready product operation.
///
/// The execution strategy owns graph scheduling. A contraction strategy sees
/// the current ready operation and mutable value store, and returns the leaf
/// that replaces that operation. Implementations may support incremental graph
/// rewriting. They do not own a persistent plan, but report their pair choices
/// so that an [`super::ExecutionPlan`] can replay them.
pub trait ContractionStrategy<E, L, K, FK, Aind>: Sized {
    /// Whether this strategy can incrementally rewrite a ready product subgraph in place.
    ///
    /// Execution plans are neither recorded nor replayed with such a strategy.
    const SUPPORTS_PARTIAL_GRAPH_REWRITE: bool = false;

    /// Contracts one ready network operation into its replacement leaf.
    ///
    /// When `replay` is `Some`, products contract those recorded pairs first
    /// ([`ProductContraction::replay`]). When `record` is `Some`, the dense
    /// sequence of pairs actually contracted is written to it; otherwise no
    /// pair log is allocated.
    #[allow(clippy::result_large_err)]
    fn contract(
        executor: &mut E,
        graph: &NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        replay: Option<&ProductPairs>,
        record: Option<&mut ProductPairs>,
    ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display;

    /// Attempts an in-place product rewrite and reports whether it made progress.
    #[allow(clippy::result_large_err)]
    fn contract_product_in_place(
        executor: &mut E,
        graph: &mut NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        ignored: &mut SuBitGraph,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        K: Display + Debug,
        FK: Display + Debug,
        Aind: AbsInd,
    {
        let replacement = Self::contract(executor, graph, operation, lib, None, None)?;
        graph
            .identify_subgraph_nodes_without_deleting_self_edges(
                operation.hedges(),
                NetworkNode::Leaf(replacement),
                ignored,
            )
            .ok_or_else(|| {
                TensorNetworkError::Other(eyre!(
                    "ready operation subgraph did not contain any nodes"
                ))
            })?;
        graph.finish_deferred_node_identifications();
        Ok(true)
    }

    /// Contracts a ready product without exterior products between its
    /// connected slot components.
    ///
    /// Each component is contracted to one leaf and the scalar operands are
    /// combined separately; see [`ProductFactors`]. The graph is not modified.
    /// The default returns `None`, which tells the caller to contract the
    /// product as a whole with this strategy's ordinary semantics instead.
    ///
    /// # Errors
    ///
    /// Propagates the same failures as [`Self::contract`].
    fn contract_factorized(
        _executor: &mut E,
        _graph: &NetworkGraph<K, FK, Aind>,
        _operation: &NetworkOperation<FK>,
        _lib: &L,
    ) -> Result<Option<ProductFactors<K, Aind>>, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        Ok(None)
    }
}

/// Operands of one product grouped by slot connectivity.
///
/// Two tensor operands belong to the same component when a slot edge of the
/// graph joins their source nodes, directly or through other operands of the
/// component. Slot labels alone never join two operands with source nodes:
/// separately sewn subproducts may reuse a dummy label without being
/// contracted with each other. Only an operand without a source node, such as
/// an intermediate result, joins the operands whose slots match its own.
/// Scalar operands, which [`ProductContraction::contract_scalars`] folds into
/// the scalar factor, are kept apart. Components are ordered by their first
/// operand and keep the product's relative operand order, so the split is
/// deterministic.
#[derive(Debug, Clone)]
pub struct ProductComponents<K, Aind> {
    /// The scalar operands in operand order, or `None` when the product has
    /// none.
    pub scalars: Option<ProductContraction<K, Aind>>,
    /// The connected tensor components.
    pub components: Vec<ProductContraction<K, Aind>>,
}

/// Leaves of one product contracted without exterior products between its
/// connected slot components.
///
/// The product of all leaves, in any order, equals the contracted product.
#[derive(Debug, Clone)]
pub struct ProductFactors<K, Aind> {
    /// One leaf per connected component, in component order. A component
    /// without open slots may reduce to a scalar leaf.
    pub factors: Vec<NetworkLeaf<K, Aind>>,
    /// The product of the scalar operands, or `None` when there are none.
    pub scalar: Option<NetworkLeaf<K, Aind>>,
}

#[derive(Debug, Clone)]
/// One current operand in a ready product contraction.
///
/// `source` is a half-edge of the original or incrementally rewritten graph
/// node when one exists. A materialized intermediate may have no source node
/// yet. In-place rewrites renumber nodes but keep half-edges in place, so the
/// node is resolved from this half-edge on use.
pub struct ProductOperand<K, Aind> {
    leaf: NetworkLeaf<K, Aind>,
    source: Option<Hedge>,
    id: OperandId,
    /// Original graph source half-edges merged into this operand.
    graph_sources: Vec<Hedge>,
}

impl<K, Aind> ProductOperand<K, Aind> {
    /// An operand replacing others: [`ProductContraction::replace_operands`]
    /// merges their graph sources into it.
    fn replaced(leaf: NetworkLeaf<K, Aind>, source: Option<Hedge>, id: OperandId) -> Self {
        Self {
            leaf,
            source,
            id,
            graph_sources: Vec::new(),
        }
    }

    /// Returns the leaf value represented by this operand.
    pub fn leaf(&self) -> &NetworkLeaf<K, Aind> {
        &self.leaf
    }

    /// Returns the identity by which logged pairs refer to this operand.
    pub fn id(&self) -> OperandId {
        self.id
    }

    /// Returns the graph node from which this operand came, if retained.
    pub fn source<FK>(&self, graph: &NetworkGraph<K, FK, Aind>) -> Option<NodeIndex> {
        self.source.map(|hedge| graph.graph.node_id(hedge))
    }
}

#[derive(Debug, Clone)]
/// Transient operands for one ready product operation.
///
/// A contraction strategy constructs this from the current graph, rewrites its
/// operands as pairs are evaluated, and then returns a replacement leaf. The
/// contracted pairs are logged by operand identity, so that a later execution
/// of the same operation can [replay](Self::replay) them.
pub struct ProductContraction<K, Aind> {
    operands: Vec<ProductOperand<K, Aind>>,
    pairs: Option<ProductPairs>,
    /// The dense identity of the next actually-contracted pair result.
    next_id: u32,
}

const MAX_DUPLICATE_LOOKAHEAD_STATES: usize = 256;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum LookaheadOutcome {
    Valid,
    Deadlock,
    Unknown,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct DuplicatePriority {
    proven_valid: bool,
    eliminates_duplicate: bool,
}

fn find_disjoint_root(parent: &mut [usize], mut node: usize) -> usize {
    while parent[node] != node {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    node
}

/// Reports whether `left` and `right` carry an equal slot that does not match
/// itself, a non-self-dual or a
/// [`LibraryRep::Dummy`](crate::structure::representation::LibraryRep::Dummy)
/// slot, which would remain unmatched in [`OrderedStructure::merge`].
fn structures_share_duplicate_unmatched_slot<S>(left: &S, right: &S) -> bool
where
    S: TensorStructure,
{
    let left_slots: Vec<_> = left.external_structure_iter().collect();
    right
        .external_structure_iter()
        .any(|right_slot| !right_slot.matches(&right_slot) && left_slots.contains(&right_slot))
}

/// Reports whether `structure` repeats a slot more often than
/// [`OrderedStructure::merge`] accepts on one operand.
///
/// [`OrderedStructure`] partitions slots by [`RepName::is_self_dual`], and the
/// merge checks each partition with [`DualSlotTo::matches`]:
///
/// - The base and dual parts must be strictly increasing, so an equal
///   non-self-dual slot may occur only once. A self-traceable pair of opposite
///   variance, such as `i+` with `i-`, consists of two distinct slots and is
///   accepted.
/// - The self-dual part rejects three mutually matching slots, so an equal
///   self-dual slot that matches itself may occur at most twice.
/// - A self-dual slot that does not match itself, such as a
///   [`LibraryRep::Dummy`](crate::structure::representation::LibraryRep::Dummy)
///   slot, never forms such a triple and may occur any number of times.
fn structure_repeats_unmergeable_slot<S>(structure: &S) -> bool
where
    S: TensorStructure,
{
    let slots: Vec<_> = structure.external_structure_iter().collect();
    slots.iter().enumerate().any(|(position, slot)| {
        let allowed_earlier_copies = if !slot.rep_name().is_self_dual() {
            1
        } else if slot.matches(slot) {
            2
        } else {
            return false;
        };
        slots[..position]
            .iter()
            .filter(|earlier| *earlier == slot)
            .count()
            >= allowed_earlier_copies
    })
}

/// Reports whether [`OrderedStructure::merge`] of `left` and `right` would
/// violate its slot-uniqueness preconditions: an operand repeats a slot (see
/// [`structure_repeats_unmergeable_slot`]) or the operands share an equal slot
/// that does not match itself (see
/// [`structures_share_duplicate_unmatched_slot`]).
pub(super) fn structures_violate_merge_slot_invariants<S>(left: &S, right: &S) -> bool
where
    S: TensorStructure,
{
    structure_repeats_unmergeable_slot(left)
        || structure_repeats_unmergeable_slot(right)
        || structures_share_duplicate_unmatched_slot(left, right)
}

/// Reports whether a slot of `left` that matches a slot of `right` has more
/// than one compatible axis on either side.
///
/// [`TensorStructure::match_indices`] and [`OrderedStructure::merge`] pair
/// axes by slot label alone. When a matched label occurs on two axes of one
/// operand, as after a free port is relabelled to a dummy index of the same
/// operand, they contract whichever axis comes first in canonical order, which
/// need not be the axis that the graph slot edge joins.
fn slots_match_ambiguously<S>(left: &[S], right: &[S]) -> bool
where
    S: DualSlotTo<Dual = S>,
{
    left.iter().any(|left_slot| {
        let mut partners = right
            .iter()
            .filter(|right_slot| left_slot.matches(right_slot));
        partners.next().is_some_and(|partner| {
            partners.next().is_some()
                || left
                    .iter()
                    .filter(|other| partner.matches(other))
                    .nth(1)
                    .is_some()
        })
    })
}

/// Reports whether merging `left` and `right` by slot label is unsound: the
/// merge would violate the slot-uniqueness preconditions of
/// [`OrderedStructure::merge`] (see
/// [`structures_violate_merge_slot_invariants`]) or a matched slot has more
/// than one compatible axis on either operand (see
/// [`slots_match_ambiguously`]).
///
/// Every pair selector applies this check before it scores or merges a pair.
fn structures_merge_unsoundly<S>(left: &S, right: &S) -> bool
where
    S: TensorStructure,
{
    if structures_violate_merge_slot_invariants(left, right) {
        return true;
    }
    let left_slots: Vec<_> = left.external_structure_iter().collect();
    let right_slots: Vec<_> = right.external_structure_iter().collect();
    slots_match_ambiguously(&left_slots, &right_slots)
}

fn biconnected_blocks_containing(adj: &[Vec<usize>], focus: usize) -> Vec<Vec<usize>> {
    let num_vertices = adj.len();
    let mut disc = vec![0usize; num_vertices];
    let mut low = vec![0usize; num_vertices];
    let mut parent = vec![usize::MAX; num_vertices];
    let mut next_edge = vec![0usize; num_vertices];
    let mut timer = 0usize;
    let mut edge_stack: Vec<(usize, usize)> = Vec::new();
    let mut dfs_stack: Vec<usize> = Vec::new();
    let mut blocks: Vec<Vec<usize>> = Vec::new();

    timer += 1;
    disc[focus] = timer;
    low[focus] = timer;
    dfs_stack.push(focus);

    while let Some(&u) = dfs_stack.last() {
        if next_edge[u] < adj[u].len() {
            let v = adj[u][next_edge[u]];
            next_edge[u] += 1;
            if disc[v] == 0 {
                parent[v] = u;
                edge_stack.push((u, v));
                timer += 1;
                disc[v] = timer;
                low[v] = timer;
                dfs_stack.push(v);
            } else if v != parent[u] && disc[v] < disc[u] {
                edge_stack.push((u, v));
                if disc[v] < low[u] {
                    low[u] = disc[v];
                }
            }
        } else {
            dfs_stack.pop();
            let p = parent[u];
            if p != usize::MAX {
                if low[u] < low[p] {
                    low[p] = low[u];
                }
                if low[u] >= disc[p] {
                    let mut block_vertices = BTreeSet::new();
                    while let Some((eu, ev)) = edge_stack.pop() {
                        block_vertices.insert(eu);
                        block_vertices.insert(ev);
                        if eu == p && ev == u {
                            break;
                        }
                    }
                    if block_vertices.contains(&focus) {
                        blocks.push(block_vertices.into_iter().collect());
                    }
                }
            }
        }
    }
    blocks
}

#[derive(Clone, Copy, Debug)]
struct AbstractInternalEdge {
    left: usize,
    right: usize,
}

/// Purely topological slot-incidence view of a product with reused dummy
/// labels, used to reject pair contractions that would leave the remaining
/// graph deadlocked under label-matching tensor contraction.
///
/// Edge connectivity comes from the graph, while each operand's oriented slots
/// (including dual variance) come directly from its tensor structure.
#[derive(Clone, Debug)]
struct AbstractSlotGraph<SlotAind> {
    /// Canonical group representative for each initial operand index.
    groups: Vec<usize>,
    /// Oriented open slots currently carried by each active group.
    open_slots: Vec<Vec<LibrarySlot<SlotAind>>>,
    internal_edges: Vec<AbstractInternalEdge>,
}

impl<SlotAind: AbsInd> AbstractSlotGraph<SlotAind> {
    fn from_product<K, FK, Aind, Store>(
        product: &ProductContraction<K, Aind>,
        executor: &Store,
        graph: &NetworkGraph<K, FK, Aind>,
    ) -> Self
    where
        Aind: AbsInd,
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
        <<Store::Tensor as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = SlotAind>,
    {
        let mut owner_of_node = BTreeMap::new();
        let mut open_slots = Vec::with_capacity(product.operands.len());
        for (operand_index, operand) in product.operands.iter().enumerate() {
            for hedge in &operand.graph_sources {
                owner_of_node.insert(graph.graph.node_id(*hedge), operand_index);
            }
            let slots = product
                .tensor_structure(executor, operand_index)
                .map(|structure| {
                    structure
                        .external_structure_iter()
                        .map(|slot| slot.to_lib())
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default();
            open_slots.push(slots);
        }
        let mut internal_edges = Vec::new();
        for (&node, &owner) in &owner_of_node {
            for hedge in graph.graph.iter_crown(node) {
                if !graph.graph[[&hedge]].is_slot() {
                    continue;
                }
                let inv = graph.graph.inv(hedge);
                if inv == hedge {
                    continue;
                }
                let other = graph.graph.node_id(inv);
                if let Some(&other_owner) = owner_of_node.get(&other)
                    && other_owner != owner
                    && node < other
                {
                    internal_edges.push(AbstractInternalEdge {
                        left: owner,
                        right: other_owner,
                    });
                }
            }
        }
        Self {
            groups: (0..product.operands.len()).collect(),
            open_slots,
            internal_edges,
        }
    }

    fn merged(&self, first: usize, second: usize) -> Self {
        let keep = first.min(second);
        let drop = first.max(second);
        let remap = |group: usize| if group == drop { keep } else { group };
        let groups = self.groups.iter().map(|&g| remap(g)).collect();

        let mut open_slots = self.open_slots.clone();
        let u_slots = &self.open_slots[keep];
        let v_slots = &self.open_slots[drop];
        let mut matched_u = vec![false; u_slots.len()];
        let mut matched_v = vec![false; v_slots.len()];
        for (u_idx, left_slot) in u_slots.iter().enumerate() {
            if let Some(v_idx) = v_slots
                .iter()
                .enumerate()
                .position(|(idx, right_slot)| !matched_v[idx] && left_slot.matches(right_slot))
            {
                matched_u[u_idx] = true;
                matched_v[v_idx] = true;
            }
        }
        let mut combined = Vec::with_capacity(u_slots.len() + v_slots.len());
        for (u_idx, &slot) in u_slots.iter().enumerate() {
            if !matched_u[u_idx] {
                combined.push(slot);
            }
        }
        for (v_idx, &slot) in v_slots.iter().enumerate() {
            if !matched_v[v_idx] {
                combined.push(slot);
            }
        }
        open_slots[keep] = combined;
        open_slots[drop].clear();

        let internal_edges = self
            .internal_edges
            .iter()
            .filter_map(|edge| {
                let left = remap(edge.left);
                let right = remap(edge.right);
                (left != right).then_some(AbstractInternalEdge { left, right })
            })
            .collect();
        Self {
            groups,
            open_slots,
            internal_edges,
        }
    }

    fn open_key_counts(&self) -> BTreeMap<LibrarySlot<SlotAind>, usize> {
        let mut open_counts: BTreeMap<LibrarySlot<SlotAind>, usize> = BTreeMap::new();
        for slots in &self.open_slots {
            for &slot in slots {
                *open_counts.entry(slot.min(slot.dual())).or_default() += 1;
            }
        }
        open_counts
    }

    fn check_without_duplicated_keys(
        &self,
        open_counts: &BTreeMap<LibrarySlot<SlotAind>, usize>,
    ) -> LookaheadOutcome {
        if self.internal_edges.is_empty() {
            return LookaheadOutcome::Valid;
        }
        let mut parent: Vec<usize> = (0..self.open_slots.len()).collect();
        for edge in &self.internal_edges {
            let left_root = find_disjoint_root(&mut parent, edge.left);
            let right_root = find_disjoint_root(&mut parent, edge.right);
            if left_root != right_root {
                parent[right_root] = left_root;
            }
        }
        let mut comp_edges: BTreeMap<usize, usize> = BTreeMap::new();
        for edge in &self.internal_edges {
            let root = find_disjoint_root(&mut parent, edge.left);
            *comp_edges.entry(root).or_default() += 1;
        }
        let mut key_owners: BTreeMap<LibrarySlot<SlotAind>, Vec<(usize, LibrarySlot<SlotAind>)>> =
            BTreeMap::new();
        for (owner, slots) in self.open_slots.iter().enumerate() {
            for &slot in slots {
                let key = slot.min(slot.dual());
                if open_counts.get(&key).copied().unwrap_or(0) == 2 {
                    key_owners.entry(key).or_default().push((owner, slot));
                }
            }
        }
        let mut comp_matching_keys: BTreeMap<usize, usize> = BTreeMap::new();
        for owners in key_owners.values() {
            if owners.len() != 2 {
                continue;
            }
            let (owner_a, slot_a) = owners[0];
            let (owner_b, slot_b) = owners[1];
            if owner_a == owner_b {
                continue;
            }
            let root_a = find_disjoint_root(&mut parent, owner_a);
            let root_b = find_disjoint_root(&mut parent, owner_b);
            if root_a != root_b {
                continue;
            }
            if slot_a.matches(&slot_b) {
                *comp_matching_keys.entry(root_a).or_default() += 1;
            } else if slot_a == slot_b {
                // Two identical same-variance non-self-dual slots in one
                // connected component cannot merge in OrderedStructure::merge.
                return LookaheadOutcome::Deadlock;
            }
        }
        for (root, edge_count) in comp_edges {
            if comp_matching_keys.get(&root).copied().unwrap_or(0) != edge_count {
                return LookaheadOutcome::Deadlock;
            }
        }
        LookaheadOutcome::Valid
    }

    /// Necessary condition for completion: every duplicated key
    /// (`open_counts > 2`) must be reachable by at least one internal edge
    /// whose remaining unresolvable matches do not exceed its edge count and
    /// whose endpoints share no unresolvable equal same-variance slot.
    fn has_unresolvable_duplicated_key(
        &self,
        open_counts: &BTreeMap<LibrarySlot<SlotAind>, usize>,
    ) -> bool {
        let mut pair_edges: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        for edge in &self.internal_edges {
            let pair = (edge.left.min(edge.right), edge.left.max(edge.right));
            *pair_edges.entry(pair).or_default() += 1;
        }
        let mut resolvable: BTreeSet<LibrarySlot<SlotAind>> = BTreeSet::new();
        loop {
            let mut grew = false;
            for (&(u, v), &edge_count) in &pair_edges {
                let u_slots = &self.open_slots[u];
                let v_slots = &self.open_slots[v];
                let mut matched_u = vec![false; u_slots.len()];
                let mut matched_v = vec![false; v_slots.len()];
                let mut mandatory_matches = 0usize;
                let mut pair_unres_keys = Vec::new();
                for (u_idx, &left_slot) in u_slots.iter().enumerate() {
                    if let Some(v_idx) = v_slots.iter().enumerate().position(|(idx, right_slot)| {
                        !matched_v[idx] && left_slot.matches(right_slot)
                    }) {
                        matched_u[u_idx] = true;
                        matched_v[v_idx] = true;
                        let key = left_slot.min(left_slot.dual());
                        if !resolvable.contains(&key) {
                            mandatory_matches += 1;
                            if open_counts.get(&key).copied().unwrap_or(0) > 2 {
                                pair_unres_keys.push(key);
                            }
                        }
                    }
                }
                if pair_unres_keys.is_empty() || mandatory_matches > edge_count {
                    continue;
                }
                let has_unres_same_var = u_slots
                    .iter()
                    .enumerate()
                    .filter(|(idx, _)| !matched_u[*idx])
                    .any(|(_, &left_slot)| {
                        let key = left_slot.min(left_slot.dual());
                        !resolvable.contains(&key)
                            && v_slots
                                .iter()
                                .enumerate()
                                .filter(|(idx, _)| !matched_v[*idx])
                                .any(|(_, &right_slot)| left_slot == right_slot)
                    });
                if has_unres_same_var {
                    continue;
                }
                for key in pair_unres_keys {
                    if resolvable.insert(key) {
                        grew = true;
                    }
                }
            }
            if !grew {
                break;
            }
        }
        open_counts
            .iter()
            .any(|(key, &count)| count > 2 && !resolvable.contains(key))
    }

    /// Commits admissible duplicate-eliminating contractions whose folded
    /// endpoint carries only unique external ports and clean unique internal
    /// edges. Such contractions strictly reduce duplicated-key multiplicities
    /// without altering excess matches or same-variance collisions elsewhere.
    fn reduce_confluent(&self) -> Self {
        let mut current = self.clone();
        loop {
            let open_counts = current.open_key_counts();
            if !open_counts.values().any(|&count| count > 2) {
                break;
            }
            let mut pair_edges: BTreeMap<(usize, usize), usize> = BTreeMap::new();
            for edge in &current.internal_edges {
                let pair = (edge.left.min(edge.right), edge.left.max(edge.right));
                *pair_edges.entry(pair).or_default() += 1;
            }
            let mut key_owners: BTreeMap<
                LibrarySlot<SlotAind>,
                Vec<(usize, LibrarySlot<SlotAind>)>,
            > = BTreeMap::new();
            for (owner, slots) in current.open_slots.iter().enumerate() {
                for &slot in slots {
                    let key = slot.min(slot.dual());
                    if open_counts.get(&key).copied().unwrap_or(0) == 2 {
                        key_owners.entry(key).or_default().push((owner, slot));
                    }
                }
            }
            let is_safe_fold_side = |side: usize, other: usize, matched_side: &[bool]| -> bool {
                let mut unmatched_unique_neighbors: BTreeMap<usize, usize> = BTreeMap::new();
                for (idx, &slot) in current.open_slots[side].iter().enumerate() {
                    if matched_side[idx] {
                        continue;
                    }
                    let key = slot.min(slot.dual());
                    let count = open_counts.get(&key).copied().unwrap_or(0);
                    if count == 1 {
                        continue;
                    }
                    if count != 2 {
                        return false;
                    }
                    let Some(owners) = key_owners.get(&key) else {
                        return false;
                    };
                    if owners.len() != 2 {
                        return false;
                    }
                    let (partner, partner_slot) = if owners[0].0 == side {
                        owners[1]
                    } else {
                        owners[0]
                    };
                    if partner == side || partner == other || !slot.matches(&partner_slot) {
                        return false;
                    }
                    *unmatched_unique_neighbors.entry(partner).or_default() += 1;
                }
                let mut external_edge_neighbors: BTreeMap<usize, usize> = BTreeMap::new();
                for (&(a, b), &count) in &pair_edges {
                    if a == side && b != other {
                        *external_edge_neighbors.entry(b).or_default() += count;
                    } else if b == side && a != other {
                        *external_edge_neighbors.entry(a).or_default() += count;
                    }
                }
                external_edge_neighbors == unmatched_unique_neighbors
            };

            let mut safe_pair = None;
            for (&(u, v), &edge_count) in &pair_edges {
                let u_slots = &current.open_slots[u];
                let v_slots = &current.open_slots[v];
                let mut matched_u = vec![false; u_slots.len()];
                let mut matched_v = vec![false; v_slots.len()];
                let mut label_matches = 0usize;
                let mut eliminates_dup = false;
                for (u_idx, &left_slot) in u_slots.iter().enumerate() {
                    if let Some(v_idx) = v_slots.iter().enumerate().position(|(idx, right_slot)| {
                        !matched_v[idx] && left_slot.matches(right_slot)
                    }) {
                        matched_u[u_idx] = true;
                        matched_v[v_idx] = true;
                        label_matches += 1;
                        let key = left_slot.min(left_slot.dual());
                        if open_counts.get(&key).copied().unwrap_or(0) > 2 {
                            eliminates_dup = true;
                        }
                    }
                }
                if edge_count != label_matches
                    || !eliminates_dup
                    || slots_match_ambiguously(u_slots, v_slots)
                {
                    continue;
                }
                let has_dup_same_var = u_slots
                    .iter()
                    .enumerate()
                    .filter(|(idx, _)| !matched_u[*idx])
                    .any(|(_, left_slot)| {
                        v_slots
                            .iter()
                            .enumerate()
                            .filter(|(idx, _)| !matched_v[*idx])
                            .any(|(_, right_slot)| left_slot == right_slot)
                    });
                if has_dup_same_var {
                    continue;
                }
                if is_safe_fold_side(u, v, &matched_u) || is_safe_fold_side(v, u, &matched_v) {
                    safe_pair = Some((u, v));
                    break;
                }
            }
            let Some((u, v)) = safe_pair else {
                break;
            };
            current = current.merged(u, v);
        }
        current
    }

    /// Decomposes the graph into independent biconnected blocks containing
    /// `focus_group` over group vertices and shared slot-key vertices.
    ///
    /// Two subgraphs sharing at most one articulation group and no shared keys
    /// cannot interfere during internal contractions, so each block can be
    /// checked independently without exploring unrelated pendants or copies.
    fn focus_biconnected_blocks(
        &self,
        focus_group: usize,
        open_counts: &BTreeMap<LibrarySlot<SlotAind>, usize>,
    ) -> Vec<Self> {
        let num_groups = self.open_slots.len();
        let mut key_owners: BTreeMap<LibrarySlot<SlotAind>, Vec<(usize, LibrarySlot<SlotAind>)>> =
            BTreeMap::new();
        for (owner, slots) in self.open_slots.iter().enumerate() {
            for &slot in slots {
                let key = slot.min(slot.dual());
                if open_counts.get(&key).copied().unwrap_or(0) >= 2 {
                    key_owners.entry(key).or_default().push((owner, slot));
                }
            }
        }

        let mut tracked_keys: Vec<LibrarySlot<SlotAind>> = Vec::new();
        for (key, owners) in &key_owners {
            let count = open_counts.get(key).copied().unwrap_or(0);
            let is_shared_pair = count == 2 && owners.len() == 2 && owners[0].0 != owners[1].0;
            if count > 2 || is_shared_pair {
                tracked_keys.push(*key);
            }
        }

        let num_vertices = num_groups + tracked_keys.len();
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); num_vertices];
        for edge in &self.internal_edges {
            if edge.left != edge.right {
                adj[edge.left].push(edge.right);
                adj[edge.right].push(edge.left);
            }
        }
        for (key_idx, key) in tracked_keys.iter().enumerate() {
            let key_vertex = num_groups + key_idx;
            if let Some(owners) = key_owners.get(key) {
                for &(owner, _) in owners {
                    adj[owner].push(key_vertex);
                    adj[key_vertex].push(owner);
                }
            }
        }
        for neighbors in &mut adj {
            neighbors.sort_unstable();
            neighbors.dedup();
        }

        let blocks = biconnected_blocks_containing(&adj, focus_group);
        let mut restricted_blocks = Vec::new();
        for block in blocks {
            let mut block_groups = BTreeSet::new();
            let mut block_keys = BTreeSet::new();
            for vertex in block {
                if vertex < num_groups {
                    block_groups.insert(vertex);
                } else {
                    block_keys.insert(tracked_keys[vertex - num_groups]);
                }
            }
            let internal_edges: Vec<AbstractInternalEdge> = self
                .internal_edges
                .iter()
                .copied()
                .filter(|edge| {
                    block_groups.contains(&edge.left) && block_groups.contains(&edge.right)
                })
                .collect();
            if internal_edges.is_empty() {
                continue;
            }
            let mut open_slots = vec![Vec::new(); num_groups];
            for &group in &block_groups {
                open_slots[group] = self.open_slots[group]
                    .iter()
                    .copied()
                    .filter(|&slot| block_keys.contains(&slot.min(slot.dual())))
                    .collect();
            }
            let groups = self
                .groups
                .iter()
                .map(|&group| {
                    if block_groups.contains(&group) {
                        group
                    } else {
                        usize::MAX
                    }
                })
                .collect();
            restricted_blocks.push(Self {
                groups,
                open_slots,
                internal_edges,
            });
        }
        restricted_blocks
    }

    fn check_completion_after_merge(&self, first: usize, second: usize) -> LookaheadOutcome {
        let merged = self.merged(first, second);
        let open_counts = merged.open_key_counts();
        if !open_counts.values().any(|&count| count > 2) {
            return merged.check_without_duplicated_keys(&open_counts);
        }
        let focus = first.min(second);
        let mut saw_unknown = false;
        for block in merged.focus_biconnected_blocks(focus, &open_counts) {
            match block.check_completion() {
                LookaheadOutcome::Valid => {}
                LookaheadOutcome::Unknown => saw_unknown = true,
                LookaheadOutcome::Deadlock => return LookaheadOutcome::Deadlock,
            }
        }
        if saw_unknown {
            LookaheadOutcome::Unknown
        } else {
            LookaheadOutcome::Valid
        }
    }

    fn check_completion(&self) -> LookaheadOutcome {
        let open_counts = self.open_key_counts();
        if !open_counts.values().any(|&count| count > 2) {
            return self.check_without_duplicated_keys(&open_counts);
        }
        let mut visited = BTreeSet::new();
        let mut budget = self
            .internal_edges
            .len()
            .saturating_mul(4)
            .max(MAX_DUPLICATE_LOOKAHEAD_STATES);
        self.can_complete(&mut visited, &mut budget)
    }

    fn can_complete(
        &self,
        visited: &mut BTreeSet<Vec<usize>>,
        budget: &mut usize,
    ) -> LookaheadOutcome {
        let reduced = self.reduce_confluent();
        if reduced.internal_edges.is_empty() {
            return LookaheadOutcome::Valid;
        }
        let open_counts = reduced.open_key_counts();
        if !open_counts.values().any(|&count| count > 2) {
            return reduced.check_without_duplicated_keys(&open_counts);
        }
        if reduced.has_unresolvable_duplicated_key(&open_counts) {
            return LookaheadOutcome::Deadlock;
        }
        if !visited.insert(reduced.groups.clone()) {
            return LookaheadOutcome::Deadlock;
        }
        if *budget == 0 {
            return LookaheadOutcome::Unknown;
        }
        *budget -= 1;

        let mut pair_edges: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        for edge in &reduced.internal_edges {
            let pair = (edge.left.min(edge.right), edge.left.max(edge.right));
            *pair_edges.entry(pair).or_default() += 1;
        }

        let mut candidates = Vec::new();
        for ((u, v), edge_count) in pair_edges {
            let u_slots = &reduced.open_slots[u];
            let v_slots = &reduced.open_slots[v];
            let mut matched_u = vec![false; u_slots.len()];
            let mut matched_v = vec![false; v_slots.len()];
            let mut label_matches = 0usize;
            let mut eliminates_dup = false;
            for (u_idx, &left_slot) in u_slots.iter().enumerate() {
                if let Some(pos) = v_slots
                    .iter()
                    .enumerate()
                    .position(|(idx, right_slot)| !matched_v[idx] && left_slot.matches(right_slot))
                {
                    matched_u[u_idx] = true;
                    matched_v[pos] = true;
                    label_matches += 1;
                    let key = left_slot.min(left_slot.dual());
                    if open_counts.get(&key).copied().unwrap_or(0) > 2 {
                        eliminates_dup = true;
                    }
                }
            }
            if edge_count != label_matches
                || !eliminates_dup
                || slots_match_ambiguously(u_slots, v_slots)
            {
                continue;
            }
            let has_dup_same_var = u_slots
                .iter()
                .enumerate()
                .filter(|(idx, _)| !matched_u[*idx])
                .any(|(_, left_slot)| {
                    v_slots
                        .iter()
                        .enumerate()
                        .filter(|(idx, _)| !matched_v[*idx])
                        .any(|(_, right_slot)| left_slot == right_slot)
                });
            if !has_dup_same_var {
                candidates.push((u, v));
            }
        }
        let mut saw_unknown = false;
        for (u, v) in candidates {
            match reduced.merged(u, v).can_complete(visited, budget) {
                LookaheadOutcome::Valid => return LookaheadOutcome::Valid,
                LookaheadOutcome::Unknown => saw_unknown = true,
                LookaheadOutcome::Deadlock => {}
            }
        }
        if saw_unknown {
            LookaheadOutcome::Unknown
        } else {
            LookaheadOutcome::Deadlock
        }
    }
}

/// Names of the profiling events reported for one selected pair.
#[derive(Clone, Copy)]
struct PairEvents {
    /// Logged before a large or verbose pair is contracted.
    start: &'static str,
    /// Logged after a slow or verbose pair has been contracted.
    slow: &'static str,
}

impl PairEvents {
    const DEGREE: Self = Self {
        start: "pair_start",
        slow: "slow_pair",
    };
    const SCORED: Self = Self {
        start: "result_rank_pair_start",
        slow: "result_rank_slow_pair",
    };
    const SCORED_EXTERIOR: Self = Self {
        start: "result_rank_exterior_pair_start",
        slow: "result_rank_exterior_slow_pair",
    };
}

enum ProductRewriteProgress {
    NoProgress,
    UpdatedProduct,
    CollapsedProduct,
}

impl ProductRewriteProgress {
    fn made_progress(&self) -> bool {
        !matches!(self, ProductRewriteProgress::NoProgress)
    }
}

impl<K, Aind: AbsInd> ProductContraction<K, Aind> {
    /// Captures the leaf children of a ready product operation.
    ///
    /// # Errors
    ///
    /// Returns an error if `operation` is not a product or one of its children
    /// is still an unevaluated operation node.
    #[allow(clippy::result_large_err)]
    pub fn from_operation<FK>(
        graph: &NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
    ) -> Result<Self, TensorNetworkError<K, FK>>
    where
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
    {
        if !matches!(operation.op(), NetworkOp::Product) {
            return Err(TensorNetworkError::Other(eyre!(
                "contraction strategy received non-product operation: {}",
                operation.op()
            )));
        }

        let next_id = u32::try_from(operation.children().len()).map_err(|_| {
            TensorNetworkError::Other(eyre!("product has more operands than operand identities"))
        })?;
        let mut operands = Vec::with_capacity(operation.children().len());
        for (id, child) in (0..next_id).zip(operation.children()) {
            match &graph.graph[*child] {
                NetworkNode::Leaf(leaf) => {
                    let source = graph.graph.iter_crown(*child).next();
                    operands.push(ProductOperand {
                        leaf: leaf.clone(),
                        source,
                        id: OperandId(id),
                        graph_sources: source.into_iter().collect(),
                    });
                }
                NetworkNode::Op(op) => {
                    return Err(TensorNetworkError::Other(eyre!(
                        "ready product child was still an operation: {op}"
                    )));
                }
            }
        }

        Ok(Self {
            operands,
            pairs: None,
            next_id,
        })
    }

    /// Enables pair logging so [`Self::pairs`] collects the dense sequence of
    /// pairs contracted by this product.
    pub fn with_pair_logging(mut self, enabled: bool) -> Self {
        self.pairs = enabled.then(ProductPairs::default);
        self
    }

    /// Returns the product operands in their current rewrite order.
    pub fn operands(&self) -> &[ProductOperand<K, Aind>] {
        &self.operands
    }

    /// Returns the pairs contracted so far, if pair logging is enabled.
    pub fn pairs(&self) -> Option<&ProductPairs> {
        self.pairs.as_ref()
    }

    fn write_pairs(&mut self, record: Option<&mut ProductPairs>) {
        if let Some(target) = record {
            *target = self.pairs.take().unwrap_or_default();
        }
    }

    pub fn local_tensor_index(&self, operand: usize) -> Option<usize> {
        match &self.operands.get(operand)?.leaf {
            NetworkLeaf::LocalTensor(index) => Some(*index),
            NetworkLeaf::ScaledTensor(term) if term.scale.is_none() => Some(term.tensor),
            NetworkLeaf::TensorSum(_)
            | NetworkLeaf::ScaledTensor(_)
            | NetworkLeaf::ScaledTensorSum(_)
            | NetworkLeaf::LibraryKey { .. }
            | NetworkLeaf::Scalar(_) => None,
        }
    }

    pub fn tensor_structure<'a, Store>(
        &self,
        executor: &'a Store,
        operand: usize,
    ) -> Option<&'a <Store::Tensor as HasStructure>::Structure>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
    {
        match &self.operands.get(operand)?.leaf {
            NetworkLeaf::LocalTensor(index) => Some(executor.tensor(*index).structure()),
            NetworkLeaf::TensorSum(indices) => Some(executor.tensor(*indices.first()?).structure()),
            NetworkLeaf::ScaledTensor(term) => Some(executor.tensor(term.tensor).structure()),
            NetworkLeaf::ScaledTensorSum(terms) => {
                Some(executor.tensor(terms.first()?.tensor).structure())
            }
            NetworkLeaf::LibraryKey { .. } | NetworkLeaf::Scalar(_) => None,
        }
    }

    pub fn local_tensor_structure<'a, Store>(
        &self,
        executor: &'a Store,
        operand: usize,
    ) -> Option<&'a <Store::Tensor as HasStructure>::Structure>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
    {
        self.tensor_structure(executor, operand)
    }

    /// Whether [`Self::contract_scalars`] folds this operand into its scalar
    /// accumulator: a scalar leaf, or a scalar-valued tensor whose type does
    /// not preserve scalar metadata.
    fn is_scalar_operand<Store>(&self, executor: &Store, operand: usize) -> bool
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
    {
        let tensor = match &self.operands[operand].leaf {
            NetworkLeaf::Scalar(_) => return true,
            NetworkLeaf::LocalTensor(index) => *index,
            NetworkLeaf::ScaledTensor(term) => term.tensor,
            NetworkLeaf::TensorSum(_)
            | NetworkLeaf::ScaledTensorSum(_)
            | NetworkLeaf::LibraryKey { .. } => return false,
        };
        !Store::Tensor::PRESERVE_SCALAR_METADATA && executor.tensor(tensor).scalar_ref().is_some()
    }

    fn tensor_operand_profile<Sc, Store>(
        &self,
        executor: &Store,
        operand: usize,
    ) -> Option<(Option<usize>, TensorContractionProfile)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: FastTensorSumContractible<Sc>,
    {
        let (single_tensor, cost) =
            self.tensor_operand_cost::<Sc, Store>(executor, operand, None)?;
        Some((single_tensor, cost.profile))
    }

    /// Scoring inputs of `operand` and its tensor when it is a single term,
    /// from one pass over its terms; see [`operand_cost`]. Shared-component
    /// counts are queried only when `sharing` is active and stay zero
    /// otherwise.
    fn tensor_operand_cost<Sc, Store>(
        &self,
        executor: &Store,
        operand: usize,
        sharing: Option<SharingCostProfile>,
    ) -> Option<(Option<usize>, OperandCost)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: FastTensorSumContractible<Sc>,
    {
        let terms = self.scaled_tensors(operand)?;
        let single_tensor = (terms.len() == 1).then_some(terms[0].tensor);
        Some((
            single_tensor,
            operand_cost::<Sc, Store>(executor, &terms, sharing),
        ))
    }

    #[allow(clippy::result_large_err)]
    pub fn materialize_libraries<LT, T, L, Sc, FK, Store>(
        &mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure + From<LT::WithIndices>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        for operand in &mut self.operands {
            if matches!(operand.leaf, NetworkLeaf::LibraryKey { .. }) {
                let source = operand.source(graph).ok_or_else(|| {
                    TensorNetworkError::Other(eyre!("library product operand lost source node"))
                })?;
                let tensor = graph.get_lib_data(lib, source)?;
                let index = executor.push_tensor(T::from(tensor));
                operand.leaf = NetworkLeaf::LocalTensor(index);
            }
        }
        Ok(())
    }

    fn multiply_scalar_indices<Sc, Store>(
        executor: &mut Store,
        left: Option<super::graph::ScalarRef>,
        right: Option<super::graph::ScalarRef>,
    ) -> Option<super::graph::ScalarRef>
    where
        Store: NetworkStoreAccess<Scalar = Sc>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
    {
        match (left, right) {
            (None, None) => None,
            (Some(index), None) | (None, Some(index)) => Some(index),
            (Some(left), Some(right)) => {
                let mut scalar = executor.scalar_ref(left).clone();
                scalar *= executor.scalar_ref(right).refer();
                Some(executor.push_scalar(scalar).into())
            }
        }
    }

    fn multiply_scalar_value_with_term<Sc, Store>(
        executor: &mut Store,
        scalar: &Sc,
        term: &ScaledTensorRef,
    ) -> ScaledTensorRef
    where
        Store: NetworkStoreAccess<Scalar = Sc>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
    {
        let scalar = match term.scale {
            Some(index) => {
                let mut combined = scalar.clone();
                combined *= executor.scalar_ref(index).refer();
                executor.push_scalar(combined)
            }
            None => executor.push_scalar(scalar.clone()),
        };

        ScaledTensorRef::scaled(term.tensor, scalar)
    }

    /// A product of closed tensor carriers keeps their metadata while the
    /// scalar-only strategy collapses the whole operation in one step.
    #[allow(clippy::result_large_err)]
    fn closed_tensor_product<T, Sc, CStrat, FK, Store>(
        &self,
        executor: &mut Store,
    ) -> Result<Option<NetworkLeaf<K, Aind>>, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        T: HasStructure
            + Clone
            + Ref
            + FastTensorSum
            + Contract<T, CStrat, LCM = T>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<T::Ref<'a>>,
        Sc: Clone + Ref + for<'a> MulAssign<Sc::Ref<'a>>,
    {
        if !T::PRESERVE_SCALAR_METADATA {
            return Ok(None);
        }
        let mut tensors = Vec::new();
        let mut coefficient: Option<Sc> = None;
        for (pos, operand) in self.operands.iter().enumerate() {
            if let NetworkLeaf::Scalar(index) = &operand.leaf {
                let factor = executor.scalar_ref(*index);
                if let Some(coefficient) = &mut coefficient {
                    *coefficient *= factor.refer();
                } else {
                    coefficient = Some(factor.clone());
                }
            } else if let Some(terms) = self.scaled_tensors(pos)
                && !terms.is_empty()
                && terms
                    .iter()
                    .all(|term| executor.tensor(term.tensor).structure().is_scalar())
            {
                tensors.push(terms);
            } else {
                return Ok(None);
            }
        }
        let mut product: Option<T> = None;
        for terms in tensors {
            let index = match terms.as_slice() {
                [term] if term.scale.is_none() => term.tensor,
                _ => Self::materialize_scaled_tensors(executor, &terms),
            };
            let factor = executor.tensor(index);
            product = Some(match product {
                None => factor.clone(),
                Some(product) => product.contract(factor)?,
            });
        }
        let Some(product) = product else {
            return Ok(None);
        };
        let product = if let Some(coefficient) = coefficient {
            product
                .scalar_mul(&coefficient)
                .expect("a scalar tensor supports its own coefficients")
        } else {
            product
        };
        Ok(Some(NetworkLeaf::LocalTensor(
            executor.push_tensor(product),
        )))
    }

    /// Multiplies the scalar operands into one operand.
    ///
    /// With a single tensor operand, the scalars scale it. Otherwise they are
    /// combined into one scalar operand. The result keeps the identity of the
    /// tensor operand, or the smallest identity of the combined scalars.
    /// Returns whether the operands changed.
    ///
    /// # Errors
    ///
    /// Propagates library resolution and scalar multiplication failures.
    #[allow(clippy::result_large_err)]
    pub fn contract_scalars<LT, T, L, Sc, FK, Store>(
        &mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure + Clone + ScalarMul<Sc, Output = T>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.absorb_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib, None)
    }

    /// [`Self::contract_scalars`], pointing the identity of every absorbed
    /// operand at the identity of the result in `parents` when given.
    #[allow(clippy::result_large_err)]
    fn absorb_scalars<LT, T, L, Sc, FK, Store>(
        &mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
        parents: Option<&mut [OperandId]>,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure + Clone + ScalarMul<Sc, Output = T>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        let mut accumulator = None;
        let mut scalar_positions = Vec::new();
        let mut tensor_positions = Vec::new();

        for (position, operand) in self.operands.iter().enumerate() {
            let is_scalar = match &operand.leaf {
                NetworkLeaf::Scalar(index) => {
                    if let Some(accumulator) = &mut accumulator {
                        *accumulator *= executor.scalar_ref(*index).refer();
                    } else {
                        accumulator = Some(executor.scalar_ref(*index).clone());
                    }
                    true
                }
                NetworkLeaf::LocalTensor(index) => {
                    if !T::PRESERVE_SCALAR_METADATA
                        && let Some(scalar) = executor.tensor(*index).scalar_ref()
                    {
                        if let Some(accumulator) = &mut accumulator {
                            *accumulator *= scalar;
                        } else {
                            accumulator =
                                Some(Sc::from(executor.tensor(*index).clone().scalar().unwrap()));
                        }
                        true
                    } else {
                        false
                    }
                }
                NetworkLeaf::ScaledTensor(term) => {
                    if !T::PRESERVE_SCALAR_METADATA
                        && let Some(tensor_scalar) = executor.tensor(term.tensor).scalar_ref()
                    {
                        if let Some(term_scalar) = term.scale {
                            if let Some(accumulator) = &mut accumulator {
                                *accumulator *= executor.scalar_ref(term_scalar).refer();
                            } else {
                                accumulator = Some(executor.scalar_ref(term_scalar).clone());
                            }
                        }

                        if let Some(accumulator) = &mut accumulator {
                            *accumulator *= tensor_scalar;
                        } else {
                            accumulator = Some(Sc::from(
                                executor.tensor(term.tensor).clone().scalar().unwrap(),
                            ));
                        }
                        true
                    } else {
                        false
                    }
                }
                NetworkLeaf::TensorSum(_)
                | NetworkLeaf::ScaledTensorSum(_)
                | NetworkLeaf::LibraryKey { .. } => false,
            };

            if is_scalar {
                scalar_positions.push(position);
            } else {
                tensor_positions.push(position);
            }
        }

        let Some(accumulator) = accumulator else {
            return Ok(false);
        };

        match tensor_positions.len() {
            0 => {
                if scalar_positions.len() == 1
                    && matches!(
                        self.operands[scalar_positions[0]].leaf,
                        NetworkLeaf::Scalar(_)
                    )
                {
                    return Ok(false);
                }
                let index = executor.push_scalar(accumulator).into();
                let id = self.smallest_id(&scalar_positions);
                self.absorb_operands(
                    &scalar_positions,
                    ProductOperand::replaced(NetworkLeaf::Scalar(index), None, id),
                    parents,
                );
                Ok(true)
            }
            1 => {
                let tensor_position = tensor_positions[0];
                let leaf = self.scalar_multiply_operand::<LT, T, L, Sc, FK, Store>(
                    tensor_position,
                    accumulator,
                    executor,
                    graph,
                    lib,
                )?;
                let id = self.operands[tensor_position].id;
                let mut positions = scalar_positions;
                positions.push(tensor_position);
                positions.sort_unstable();
                self.absorb_operands(
                    &positions,
                    ProductOperand::replaced(leaf, None, id),
                    parents,
                );
                Ok(true)
            }
            _ if scalar_positions.len() > 1 => {
                let index = executor.push_scalar(accumulator).into();
                let id = self.smallest_id(&scalar_positions);
                self.absorb_operands(
                    &scalar_positions,
                    ProductOperand::replaced(NetworkLeaf::Scalar(index), None, id),
                    parents,
                );
                Ok(true)
            }
            _ => Ok(false),
        }
    }

    /// The smallest identity of the operands at `positions`.
    fn smallest_id(&self, positions: &[usize]) -> OperandId {
        positions
            .iter()
            .map(|position| self.operands[*position].id)
            .min()
            .expect("scalar absorption combines at least one operand")
    }

    /// Replaces the operands at the sorted `positions` by `replacement`, which
    /// keeps the identity of one of them, and updates `live_map` (which maps
    /// recorded identities to current actual identities) when given.
    fn absorb_operands(
        &mut self,
        positions: &[usize],
        replacement: ProductOperand<K, Aind>,
        live_map: Option<&mut [OperandId]>,
    ) {
        if let Some(live_map) = live_map {
            for position in positions {
                let absorbed = self.operands[*position].id;
                if absorbed != replacement.id {
                    for mapped in live_map.iter_mut() {
                        if *mapped == absorbed {
                            *mapped = replacement.id;
                        }
                    }
                }
            }
        }
        self.replace_operands(positions, replacement);
    }

    #[allow(clippy::result_large_err)]
    fn contract_scalars_in_place<LT, T, L, Sc, FK, Store>(
        &mut self,
        executor: &mut Store,
        graph: &mut NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        ignored: &mut SuBitGraph,
    ) -> Result<ProductRewriteProgress, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure + Clone + ScalarMul<Sc, Output = T>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
        <T::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
    {
        let mut accumulator = None;
        let mut scalar_positions = Vec::new();
        let mut tensor_positions = Vec::new();

        for (position, operand) in self.operands.iter().enumerate() {
            let is_scalar = match &operand.leaf {
                NetworkLeaf::Scalar(index) => {
                    if let Some(accumulator) = &mut accumulator {
                        *accumulator *= executor.scalar_ref(*index).refer();
                    } else {
                        accumulator = Some(executor.scalar_ref(*index).clone());
                    }
                    true
                }
                NetworkLeaf::LocalTensor(index) => {
                    if !T::PRESERVE_SCALAR_METADATA
                        && let Some(scalar) = executor.tensor(*index).scalar_ref()
                    {
                        if let Some(accumulator) = &mut accumulator {
                            *accumulator *= scalar;
                        } else {
                            accumulator =
                                Some(Sc::from(executor.tensor(*index).clone().scalar().unwrap()));
                        }
                        true
                    } else {
                        false
                    }
                }
                NetworkLeaf::ScaledTensor(term) => {
                    if !T::PRESERVE_SCALAR_METADATA
                        && let Some(tensor_scalar) = executor.tensor(term.tensor).scalar_ref()
                    {
                        if let Some(term_scalar) = term.scale {
                            if let Some(accumulator) = &mut accumulator {
                                *accumulator *= executor.scalar_ref(term_scalar).refer();
                            } else {
                                accumulator = Some(executor.scalar_ref(term_scalar).clone());
                            }
                        }

                        if let Some(accumulator) = &mut accumulator {
                            *accumulator *= tensor_scalar;
                        } else {
                            accumulator = Some(Sc::from(
                                executor.tensor(term.tensor).clone().scalar().unwrap(),
                            ));
                        }
                        true
                    } else {
                        false
                    }
                }
                NetworkLeaf::TensorSum(_)
                | NetworkLeaf::ScaledTensorSum(_)
                | NetworkLeaf::LibraryKey { .. } => false,
            };

            if is_scalar {
                scalar_positions.push(position);
            } else {
                tensor_positions.push(position);
            }
        }

        let collapse_product = |executor: &Store,
                                graph: &mut NetworkGraph<K, FK, Aind>,
                                ignored: &mut SuBitGraph,
                                leaf: NetworkLeaf<K, Aind>|
         -> Result<(), TensorNetworkError<K, FK>> {
            let node = graph
                .identify_subgraph_nodes_without_deleting_self_edges(
                    operation.hedges(),
                    NetworkNode::Leaf(leaf),
                    ignored,
                )
                .ok_or_else(|| {
                    TensorNetworkError::Other(eyre!(
                        "ready operation subgraph did not contain any nodes"
                    ))
                })?;
            graph.set_stored_leaf_order(node, executor, Some(ignored))?;
            graph.finish_deferred_node_identifications();
            Ok(())
        };

        let Some(accumulator) = accumulator else {
            if self.operands.len() == 1 {
                collapse_product(&*executor, graph, ignored, self.operands[0].leaf.clone())?;
                return Ok(ProductRewriteProgress::CollapsedProduct);
            }
            return Ok(ProductRewriteProgress::NoProgress);
        };

        match tensor_positions.len() {
            0 => {
                let leaf = if scalar_positions.len() == 1
                    && matches!(
                        self.operands[scalar_positions[0]].leaf,
                        NetworkLeaf::Scalar(_)
                    ) {
                    self.operands[scalar_positions[0]].leaf.clone()
                } else {
                    NetworkLeaf::Scalar(executor.push_scalar(accumulator).into())
                };
                collapse_product(&*executor, graph, ignored, leaf)?;
                Ok(ProductRewriteProgress::CollapsedProduct)
            }
            1 => {
                let leaf = self.scalar_multiply_operand::<LT, T, L, Sc, FK, Store>(
                    tensor_positions[0],
                    accumulator,
                    executor,
                    graph,
                    lib,
                )?;
                collapse_product(&*executor, graph, ignored, leaf)?;
                Ok(ProductRewriteProgress::CollapsedProduct)
            }
            _ if scalar_positions.len() > 1 => {
                let scalar = executor.push_scalar(accumulator).into();
                let scalar_nodes = scalar_positions
                    .iter()
                    .map(|position| {
                        self.operands[*position].source(graph).ok_or_else(|| {
                            TensorNetworkError::Other(eyre!(
                                "scalar product operand lost source node"
                            ))
                        })
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                graph.identify_nodes_marking_self_edges_and_duplicate_heads(
                    &scalar_nodes,
                    NetworkNode::Leaf(NetworkLeaf::Scalar(scalar)),
                    ignored,
                );
                graph.finish_deferred_node_identifications();
                // Every merged source half-edge now belongs to the merged node.
                let source = self.operands[scalar_positions[0]].source;
                let id = self.smallest_id(&scalar_positions);
                self.replace_operands(
                    &scalar_positions,
                    ProductOperand::replaced(NetworkLeaf::Scalar(scalar), source, id),
                );
                Ok(ProductRewriteProgress::UpdatedProduct)
            }
            _ => Ok(ProductRewriteProgress::NoProgress),
        }
    }

    #[allow(clippy::result_large_err)]
    fn scalar_multiply_operand<LT, T, L, Sc, FK, Store>(
        &self,
        operand: usize,
        scalar: Sc,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure + ScalarMul<Sc, Output = T>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
    {
        let leaf = match &self.operands[operand].leaf {
            NetworkLeaf::LocalTensor(index) => {
                let scalar = executor.push_scalar(scalar);
                return Ok(NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled(
                    *index, scalar,
                )));
            }
            NetworkLeaf::TensorSum(indices) => {
                let scalar = executor.push_scalar(scalar);
                let mut scaled = Vec::with_capacity(indices.len());
                for index in indices {
                    scaled.push(ScaledTensorRef::scaled(*index, scalar));
                }
                return Ok(NetworkLeaf::ScaledTensorSum(scaled));
            }
            NetworkLeaf::ScaledTensor(term) => {
                let term = Self::multiply_scalar_value_with_term(executor, &scalar, term);
                return Ok(NetworkLeaf::ScaledTensor(term));
            }
            NetworkLeaf::ScaledTensorSum(terms) => {
                let scaled = terms
                    .iter()
                    .map(|term| Self::multiply_scalar_value_with_term(executor, &scalar, term))
                    .collect();
                return Ok(NetworkLeaf::ScaledTensorSum(scaled));
            }
            NetworkLeaf::LibraryKey { .. } => {
                let source = self.operands[operand].source(graph).ok_or_else(|| {
                    TensorNetworkError::Other(eyre!("library product operand lost source node"))
                })?;
                let tensor = graph.get_lib_data(lib, source)?;
                tensor
                    .scalar_mul(&scalar)
                    .ok_or(TensorNetworkError::FailedScalarMul)?
            }
            NetworkLeaf::Scalar(_) => return Err(TensorNetworkError::SlotEdgeToScalarNode),
        };

        let index = executor.push_tensor(leaf);
        Ok(NetworkLeaf::LocalTensor(index))
    }

    fn scaled_tensors(&self, operand: usize) -> Option<Vec<ScaledTensorRef>> {
        match &self.operands.get(operand)?.leaf {
            NetworkLeaf::LocalTensor(index) => Some(vec![ScaledTensorRef::tensor(*index)]),
            NetworkLeaf::TensorSum(indices) => Some(
                indices
                    .iter()
                    .copied()
                    .map(ScaledTensorRef::tensor)
                    .collect(),
            ),
            NetworkLeaf::ScaledTensor(term) => Some(vec![term.clone()]),
            NetworkLeaf::ScaledTensorSum(terms) => Some(terms.clone()),
            NetworkLeaf::LibraryKey { .. } | NetworkLeaf::Scalar(_) => None,
        }
    }

    fn tensor_sum_leaf<T, Store>(
        executor: &mut Store,
        terms: Vec<ScaledTensorRef>,
    ) -> NetworkLeaf<K, Aind>
    where
        Store: NetworkStoreAccess<Tensor = T>,
        T: HasStructure + Clone + Ref + FastTensorSum + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
    {
        debug_assert!(!terms.is_empty());

        if terms.len() == 1 {
            let term = terms.into_iter().next().expect("single tensor term");
            return match term.scale {
                Some(_) => NetworkLeaf::ScaledTensor(term),
                None => NetworkLeaf::LocalTensor(term.tensor),
            };
        }

        if terms.iter().all(|term| term.scale.is_none())
            && terms
                .iter()
                .all(|term| executor.tensor(term.tensor).scalar_ref().is_some())
        {
            let mut iter = terms.into_iter();
            let first = iter
                .next()
                .expect("tensor sum with at least one term has first term")
                .tensor;
            let mut materialized = executor.tensor(first).clone();
            for term in iter {
                materialized += executor.tensor(term.tensor).refer();
            }
            NetworkLeaf::LocalTensor(executor.push_tensor(materialized))
        } else if terms.iter().all(|term| term.scale.is_none()) {
            NetworkLeaf::TensorSum(terms.into_iter().map(|term| term.tensor).collect())
        } else {
            NetworkLeaf::ScaledTensorSum(terms)
        }
    }

    fn materialize_scaled_tensors<T, Sc, Store>(
        executor: &mut Store,
        terms: &[ScaledTensorRef],
    ) -> usize
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
    {
        debug_assert!(!terms.is_empty());

        if terms.iter().all(|term| term.scale.is_none()) {
            let indices = terms.iter().map(|term| term.tensor).collect::<Vec<_>>();
            return Self::materialize_tensor_sum(executor, &indices);
        }

        let mut materialized_terms = Vec::with_capacity(terms.len());
        for term in terms {
            let tensor = match term.scale {
                Some(scalar) => executor
                    .tensor(term.tensor)
                    .scalar_mul(executor.scalar_ref(scalar))
                    .expect("scaled tensor term should support scalar multiplication"),
                None => executor.tensor(term.tensor).clone(),
            };
            materialized_terms.push(executor.push_tensor(tensor));
        }

        Self::materialize_tensor_sum(executor, &materialized_terms)
    }

    fn materialize_tensor_sum<T, Store>(executor: &mut Store, indices: &[usize]) -> usize
    where
        Store: NetworkStoreAccess<Tensor = T>,
        T: Clone + Ref + FastTensorSum + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
    {
        debug_assert!(!indices.is_empty());

        if let Some(materialized) = {
            let terms = indices
                .iter()
                .map(|index| executor.tensor(*index))
                .collect::<Vec<_>>();
            T::fast_tensor_sum(&terms, None)
        } {
            return executor.push_tensor(materialized);
        }

        let mut iter = indices.iter();
        let first = *iter
            .next()
            .expect("tensor sum with at least one term has first term");
        let mut materialized = executor.tensor(first).clone();
        for index in iter {
            materialized += executor.tensor(*index).refer();
        }
        executor.push_tensor(materialized)
    }

    fn split_common_tensor_factor<T, Sc, Store>(
        executor: &mut Store,
        term: ScaledTensorRef,
    ) -> ScaledTensorRef
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        T: TensorCommonFactor<Sc>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
    {
        let Some((reduced, factor)) = executor.tensor(term.tensor).split_common_factor() else {
            return term;
        };

        let tensor = executor.push_tensor(reduced);
        let factor = executor.push_scalar(factor);
        let scale = Self::multiply_scalar_indices(executor, term.scale, Some(factor.into()));

        ScaledTensorRef { tensor, scale }
    }

    fn try_fast_tensor_sum_contract<T, Sc, Store, CStrat, FK>(
        executor: &mut Store,
        left_terms: &[ScaledTensorRef],
        right_terms: &[ScaledTensorRef],
    ) -> Result<Option<NetworkLeaf<K, Aind>>, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        T: HasStructure
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
        K: Display,
        FK: Display,
    {
        if left_terms.len() > 1
            && right_terms.len() == 1
            && left_terms.iter().all(|term| term.scale.is_none())
            && right_terms[0].scale.is_none()
        {
            let terms = left_terms
                .iter()
                .map(|term| executor.tensor(term.tensor))
                .collect::<Vec<_>>();
            if let Some(result) = T::fast_tensor_sum_contract::<CStrat>(
                &terms,
                executor.tensor(right_terms[0].tensor),
                true,
            ) {
                return result
                    .map(|result| {
                        Some(Self::fast_tensor_sum_contract_leaf::<T, Sc, Store>(
                            executor, result,
                        ))
                    })
                    .map_err(|error| TensorNetworkError::Other(error.into()));
            }
        }

        if right_terms.len() > 1
            && left_terms.len() == 1
            && right_terms.iter().all(|term| term.scale.is_none())
            && left_terms[0].scale.is_none()
        {
            let terms = right_terms
                .iter()
                .map(|term| executor.tensor(term.tensor))
                .collect::<Vec<_>>();
            if let Some(result) = T::fast_tensor_sum_contract::<CStrat>(
                &terms,
                executor.tensor(left_terms[0].tensor),
                false,
            ) {
                return result
                    .map(|result| {
                        Some(Self::fast_tensor_sum_contract_leaf::<T, Sc, Store>(
                            executor, result,
                        ))
                    })
                    .map_err(|error| TensorNetworkError::Other(error.into()));
            }
        }

        Ok(None)
    }

    fn fast_tensor_sum_contract_leaf<T, Sc, Store>(
        executor: &mut Store,
        result: FastTensorSumContract<T, Sc>,
    ) -> NetworkLeaf<K, Aind>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        T: HasStructure + Clone + Ref + FastTensorSum + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
    {
        match result {
            FastTensorSumContract::Materialized(tensor) => {
                NetworkLeaf::LocalTensor(executor.push_tensor(tensor))
            }
            FastTensorSumContract::Terms(terms) => {
                let terms = terms
                    .into_iter()
                    .map(|tensor| ScaledTensorRef::tensor(executor.push_tensor(tensor)))
                    .collect::<Vec<_>>();
                Self::tensor_sum_leaf(executor, terms)
            }
            FastTensorSumContract::ScaledTerms(terms) => {
                let terms = terms
                    .into_iter()
                    .map(|term| ScaledTensorRef {
                        tensor: executor.push_tensor(term.tensor),
                        scale: term.scale.map(|scale| executor.push_scalar(scale).into()),
                    })
                    .collect::<Vec<_>>();
                Self::tensor_sum_leaf(executor, terms)
            }
        }
    }

    /// Contracts operands `left` and `right` and replaces them with their
    /// result.
    ///
    /// Library operands are materialized first. Direct contraction follows the
    /// free/dummy matching and output-coordinate contract of
    /// [`crate::contraction::Contract`].
    ///
    /// # Errors
    ///
    /// Propagates library resolution, structural, coefficient, and contraction
    /// failures. A scalar operand at either requested position is rejected.
    #[allow(clippy::result_large_err)]
    pub fn contract_pair<LT, T, L, Sc, CStrat, FK, Store>(
        &mut self,
        left: usize,
        right: usize,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
        T::Structure: Display,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.materialize_libraries::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;

        let mut left_terms = self
            .scaled_tensors(left)
            .ok_or(TensorNetworkError::SlotEdgeToScalarNode)?;
        let mut right_terms = self
            .scaled_tensors(right)
            .ok_or(TensorNetworkError::SlotEdgeToScalarNode)?;
        left_terms = left_terms
            .into_iter()
            .map(|term| Self::split_common_tensor_factor::<T, Sc, Store>(executor, term))
            .collect();
        right_terms = right_terms
            .into_iter()
            .map(|term| Self::split_common_tensor_factor::<T, Sc, Store>(executor, term))
            .collect();
        let distributed_terms = left_terms.len() * right_terms.len();

        let max_distributed_terms = max_lazy_tensor_sum_distributed_terms();
        if distributed_terms > max_distributed_terms
            && (left_terms.len() > 1 || right_terms.len() > 1)
        {
            if profile::enabled() {
                eprintln!(
                    "spenso_profile product.lazy_tensor_sum_materialize left_terms={} right_terms={} distributed_terms={} max_distributed_terms={}",
                    left_terms.len(),
                    right_terms.len(),
                    distributed_terms,
                    max_distributed_terms,
                );
            }
            if left_terms.len() > 1 {
                left_terms = vec![ScaledTensorRef::tensor(Self::materialize_scaled_tensors(
                    executor,
                    &left_terms,
                ))];
            }
            if right_terms.len() > 1 {
                right_terms = vec![ScaledTensorRef::tensor(Self::materialize_scaled_tensors(
                    executor,
                    &right_terms,
                ))];
            }
        }

        if profile::enabled() && (left_terms.len() > 1 || right_terms.len() > 1) {
            eprintln!(
                "spenso_profile product.lazy_tensor_sum left_terms={} right_terms={} distributed_terms={} left_structure={} right_structure={}",
                left_terms.len(),
                right_terms.len(),
                left_terms.len() * right_terms.len(),
                self.tensor_structure(executor, left)
                    .map(|structure| structure.to_string())
                    .unwrap_or_else(|| "<none>".to_string()),
                self.tensor_structure(executor, right)
                    .map(|structure| structure.to_string())
                    .unwrap_or_else(|| "<none>".to_string()),
            );
        }

        if let Some(leaf) = Self::try_fast_tensor_sum_contract::<T, Sc, Store, CStrat, FK>(
            executor,
            &left_terms,
            &right_terms,
        )? {
            self.replace_pair(left, right, leaf);
            return Ok(());
        }

        if left_terms.len() == 1
            && right_terms.len() == 1
            && left_terms[0].scale.is_none()
            && right_terms[0].scale.is_none()
        {
            if let Some(result) = T::fast_tensor_sum_contract::<CStrat>(
                &[executor.tensor(left_terms[0].tensor)],
                executor.tensor(right_terms[0].tensor),
                true,
            ) {
                let leaf = result
                    .map(|result| {
                        Self::fast_tensor_sum_contract_leaf::<T, Sc, Store>(executor, result)
                    })
                    .map_err(|error| TensorNetworkError::Other(error.into()))?;
                self.replace_pair(left, right, leaf);
                return Ok(());
            }

            if let Some(result) = T::fast_tensor_sum_contract::<CStrat>(
                &[executor.tensor(right_terms[0].tensor)],
                executor.tensor(left_terms[0].tensor),
                false,
            ) {
                let leaf = result
                    .map(|result| {
                        Self::fast_tensor_sum_contract_leaf::<T, Sc, Store>(executor, result)
                    })
                    .map_err(|error| TensorNetworkError::Other(error.into()))?;
                self.replace_pair(left, right, leaf);
                return Ok(());
            }
        }

        let mut contracted_terms = Vec::with_capacity(left_terms.len() * right_terms.len());
        for left_tensor in left_terms {
            for right_tensor in &right_terms {
                let contracted = executor
                    .tensor(left_tensor.tensor)
                    .contract(executor.tensor(right_tensor.tensor))?;
                let (contracted, extra_scalar) =
                    if let Some((reduced, factor)) = contracted.split_common_factor() {
                        (reduced, Some(executor.push_scalar(factor).into()))
                    } else {
                        (contracted, None)
                    };
                let tensor = executor.push_tensor(contracted);
                let scale =
                    Self::multiply_scalar_indices(executor, left_tensor.scale, right_tensor.scale);
                let scale = Self::multiply_scalar_indices(executor, scale, extra_scalar);
                contracted_terms.push(ScaledTensorRef { tensor, scale });
            }
        }
        let leaf = Self::tensor_sum_leaf(executor, contracted_terms);

        self.replace_pair(left, right, leaf);
        Ok(())
    }

    /// Selects and contracts one minimum-degree pair.
    ///
    /// Returns `false` when fewer than two tensor operands remain. Matched
    /// pairs are preferred and an exterior product is used only when no pair
    /// shares a slot.
    #[allow(clippy::result_large_err)]
    pub fn contract_one_by_degree<LT, T, L, Sc, CStrat, FK, Store>(
        &mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        T::Structure: Display,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.contract_one::<LT, T, L, Sc, CStrat, FK, Store>(
            executor,
            graph,
            lib,
            Self::smallest_degree_pair::<FK, Store>,
            PairEvents::DEGREE,
        )
    }

    /// Returns the minimum-degree pair, preferring pairs that share a slot.
    fn smallest_degree_pair<FK, Store>(
        &self,
        executor: &Store,
        graph: &NetworkGraph<K, FK, Aind>,
    ) -> Option<(usize, usize, u32)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
    {
        self.best_degree_pair_in_graph::<FK, Store, false>(executor, Some(graph))
    }

    /// Contracts the pair that `select` chooses among the current operands.
    ///
    /// Library operands are materialized first, so `select` sees their
    /// structures. Returns `false`, without contracting, when `select` finds
    /// no pair.
    #[allow(clippy::result_large_err)]
    fn contract_one<LT, T, L, Sc, CStrat, FK, Store>(
        &mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
        select: impl FnOnce(&Self, &Store, &NetworkGraph<K, FK, Aind>) -> Option<(usize, usize, u32)>,
        events: PairEvents,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        T::Structure: Display,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.materialize_libraries::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        let Some((left, right, degree)) = select(&*self, &*executor, graph) else {
            return Ok(false);
        };
        self.contract_profiled_pair::<LT, T, L, Sc, CStrat, FK, Store>(
            left, right, degree, events, executor, graph, lib,
        )?;
        Ok(true)
    }

    /// Contracts the pair that `select` chooses, as [`Self::contract_one`]
    /// does, and merges the source nodes of that pair in `graph` into one
    /// node holding the result.
    ///
    /// # Errors
    ///
    /// Besides contraction failures, reports a chosen operand without a
    /// source node, which an in-place rewrite needs.
    #[allow(clippy::result_large_err)]
    fn contract_one_in_place<LT, T, L, Sc, CStrat, FK, Store>(
        &mut self,
        executor: &mut Store,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        ignored: &mut SuBitGraph,
        select: impl FnOnce(&Self, &Store, &NetworkGraph<K, FK, Aind>) -> Option<(usize, usize, u32)>,
        events: PairEvents,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        T::Structure: Display,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
        <T::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
    {
        self.materialize_libraries::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        let Some((left, right, degree)) = select(&*self, &*executor, graph) else {
            return Ok(false);
        };
        let (Some(left_source), Some(right_source)) =
            (self.operands[left].source, self.operands[right].source)
        else {
            return Err(TensorNetworkError::Other(eyre!(
                "tensor product operand lost source node"
            )));
        };
        self.contract_profiled_pair::<LT, T, L, Sc, CStrat, FK, Store>(
            left, right, degree, events, executor, graph, lib,
        )?;
        let position = left.min(right);

        graph.identify_nodes_marking_self_edges_and_duplicate_heads(
            &[left_source, right_source].map(|source| graph.graph.node_id(source)),
            NetworkNode::Leaf(self.operands[position].leaf.clone()),
            ignored,
        );
        // Both source half-edges now belong to the merged node.
        let node = graph.graph.node_id(left_source);
        graph.set_stored_leaf_order(node, &*executor, Some(ignored))?;
        graph.finish_deferred_node_identifications();
        self.operands[position].source = Some(left_source);
        Ok(true)
    }

    /// Counts the graph slot edges connecting the original source nodes merged
    /// into `left` with those merged into `right`, or returns `None` if either
    /// operand has no recorded graph provenance.
    fn graph_slot_edge_count<FK>(
        &self,
        graph: &NetworkGraph<K, FK, Aind>,
        left: usize,
        right: usize,
    ) -> Option<u32> {
        let left_sources = &self.operands[left].graph_sources;
        let right_sources = &self.operands[right].graph_sources;
        if left_sources.is_empty() || right_sources.is_empty() {
            return None;
        }
        let mut left_nodes = BTreeSet::new();
        for hedge in left_sources {
            left_nodes.insert(graph.graph.node_id(*hedge));
        }
        let mut right_nodes = BTreeSet::new();
        for hedge in right_sources {
            right_nodes.insert(graph.graph.node_id(*hedge));
        }
        let mut edges = 0u32;
        for node in left_nodes {
            for hedge in graph.graph.iter_crown(node) {
                if graph.graph[[&hedge]].is_slot()
                    && right_nodes.contains(&graph.graph.node_id(graph.graph.inv(hedge)))
                {
                    edges += 1;
                }
            }
        }
        Some(edges)
    }

    /// Returns canonical slot keys (`slot.min(slot.dual())`) that appear on
    /// more than one distinct remaining slot edge or external port across the
    /// current product's operands.
    fn duplicated_slot_keys<FK>(
        &self,
        graph: &NetworkGraph<K, FK, Aind>,
    ) -> BTreeSet<LibrarySlot<Aind>> {
        let mut owner_of_node = BTreeMap::new();
        for (operand_index, operand) in self.operands.iter().enumerate() {
            for hedge in &operand.graph_sources {
                owner_of_node.insert(graph.graph.node_id(*hedge), operand_index);
            }
        }
        let mut counts: BTreeMap<LibrarySlot<Aind>, usize> = BTreeMap::new();
        for (&node, &owner) in &owner_of_node {
            for hedge in graph.graph.iter_crown(node) {
                let NetworkEdge::Slot(slot) = graph.graph[[&hedge]] else {
                    continue;
                };
                let inv = graph.graph.inv(hedge);
                let key = slot.min(slot.dual());
                if inv == hedge {
                    *counts.entry(key).or_default() += 1;
                } else {
                    let other = graph.graph.node_id(inv);
                    match owner_of_node.get(&other) {
                        Some(&other_owner) if other_owner == owner => {}
                        Some(_) => {
                            if node < other {
                                *counts.entry(key).or_default() += 1;
                            }
                        }
                        None => {
                            *counts.entry(key).or_default() += 1;
                        }
                    }
                }
            }
        }
        counts
            .into_iter()
            .filter_map(|(key, count)| (count >= 2).then_some(key))
            .collect()
    }

    /// Reports whether any graph slot edge between `left` and `right` carries a
    /// duplicated slot key from `duplicated_keys`.
    fn pair_eliminates_duplicated_key<FK>(
        &self,
        graph: &NetworkGraph<K, FK, Aind>,
        left: usize,
        right: usize,
        duplicated_keys: &BTreeSet<LibrarySlot<Aind>>,
    ) -> bool {
        if duplicated_keys.is_empty() {
            return false;
        }
        let left_sources = &self.operands[left].graph_sources;
        let right_sources = &self.operands[right].graph_sources;
        if left_sources.is_empty() || right_sources.is_empty() {
            return false;
        }
        let mut left_nodes = BTreeSet::new();
        for hedge in left_sources {
            left_nodes.insert(graph.graph.node_id(*hedge));
        }
        let mut right_nodes = BTreeSet::new();
        for hedge in right_sources {
            right_nodes.insert(graph.graph.node_id(*hedge));
        }
        for node in left_nodes {
            for hedge in graph.graph.iter_crown(node) {
                let NetworkEdge::Slot(slot) = graph.graph[[&hedge]] else {
                    continue;
                };
                if right_nodes.contains(&graph.graph.node_id(graph.graph.inv(hedge)))
                    && duplicated_keys.contains(&slot.min(slot.dual()))
                {
                    return true;
                }
            }
        }
        false
    }

    /// Reports whether `degree` matched slot labels between `left` and `right`
    /// agree with the slot edges between their graph source nodes.
    fn pair_matches_graph_edges<FK>(
        &self,
        graph: &NetworkGraph<K, FK, Aind>,
        left: usize,
        right: usize,
        degree: u32,
    ) -> bool {
        let Some(edges) = self.graph_slot_edge_count(graph, left, right) else {
            return true;
        };
        edges == degree
    }

    /// Returns the next minimum- or maximum-degree tensor pair without
    /// contracting it.
    ///
    /// A zero-degree exterior-product pair is considered only when no positive
    /// matching degree is available in minimum mode.
    pub fn best_degree_pair<Store, const LARGEST: bool>(
        &self,
        executor: &Store,
    ) -> Option<(usize, usize, u32)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
    {
        self.best_degree_pair_in_graph::<(), Store, LARGEST>(executor, None)
    }

    fn best_degree_pair_in_graph<FK, Store, const LARGEST: bool>(
        &self,
        executor: &Store,
        graph: Option<&NetworkGraph<K, FK, Aind>>,
    ) -> Option<(usize, usize, u32)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
    {
        let tensors = self
            .operands
            .iter()
            .enumerate()
            .filter_map(|(operand, _)| {
                self.tensor_structure(executor, operand)
                    .map(|structure| (operand, structure))
            })
            .collect::<Vec<_>>();
        let duplicated_keys = graph
            .map(|graph| self.duplicated_slot_keys(graph))
            .unwrap_or_default();
        let abstract_graph = graph
            .filter(|_| !duplicated_keys.is_empty())
            .map(|graph| AbstractSlotGraph::from_product(self, executor, graph));

        let mut best: Option<(usize, usize, u32, DuplicatePriority, u32)> = None;
        for (left_position, (left_operand, left)) in tensors.iter().enumerate() {
            for (right_operand, right) in &tensors[left_position + 1..] {
                if structures_merge_unsoundly(*left, *right) {
                    continue;
                }
                let degree = matching_degree(*left, *right);
                if let Some(graph) = graph
                    && !self.pair_matches_graph_edges(graph, *left_operand, *right_operand, degree)
                {
                    continue;
                }
                let proven_valid = if degree > 0
                    && let Some(abstract_graph) = &abstract_graph
                {
                    match abstract_graph.check_completion_after_merge(*left_operand, *right_operand)
                    {
                        LookaheadOutcome::Valid => true,
                        LookaheadOutcome::Unknown => false,
                        LookaheadOutcome::Deadlock => continue,
                    }
                } else {
                    true
                };
                let eliminates_duplicate = graph.is_some_and(|graph| {
                    self.pair_eliminates_duplicated_key(
                        graph,
                        *left_operand,
                        *right_operand,
                        &duplicated_keys,
                    )
                });
                let priority = DuplicatePriority {
                    proven_valid,
                    eliminates_duplicate,
                };
                let candidate_score = if degree == 0 { u32::MAX } else { degree };
                let replace = match &best {
                    None => true,
                    Some((_, _, _, best_priority, best_score)) => {
                        if priority != *best_priority {
                            priority > *best_priority
                        } else if LARGEST {
                            candidate_score > *best_score
                        } else {
                            candidate_score < *best_score
                        }
                    }
                };
                if replace {
                    best = Some((
                        *left_operand,
                        *right_operand,
                        degree,
                        priority,
                        candidate_score,
                    ));
                }
            }
        }
        best.map(|(left, right, degree, _, _)| (left, right, degree))
    }

    fn best_result_rank_pair_by_degree<Sc, FK, Store, P: PairScorePolicy>(
        &self,
        executor: &Store,
        graph: Option<&NetworkGraph<K, FK, Aind>>,
        mut accept_degree: impl FnMut(u32) -> bool,
    ) -> Option<(usize, usize, u32)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure + FastTensorSumContractible<Sc>,
    {
        let sharing = dag_sharing_profile::<Store, P>(executor);
        let tensors = self
            .operands
            .iter()
            .enumerate()
            .filter_map(|(operand, _)| {
                let structure = self.tensor_structure(executor, operand)?;
                let (single_tensor, cost) =
                    self.tensor_operand_cost::<Sc, Store>(executor, operand, sharing)?;
                Some((operand, single_tensor, structure, cost))
            })
            .collect::<Vec<_>>();
        let duplicated_keys = graph
            .map(|graph| self.duplicated_slot_keys(graph))
            .unwrap_or_default();
        let abstract_graph = graph
            .filter(|_| !duplicated_keys.is_empty())
            .map(|graph| AbstractSlotGraph::from_product(self, executor, graph));

        let mut best: Option<(usize, usize, u32, DuplicatePriority, ResultRankPairScore)> = None;
        for (left_position, (left_operand, left_tensor, left_structure, left_cost)) in
            tensors.iter().enumerate()
        {
            for (right_operand, right_tensor, right_structure, right_cost) in
                &tensors[left_position + 1..]
            {
                let left_profile = &left_cost.profile;
                let right_profile = &right_cost.profile;
                if structures_merge_unsoundly(*left_structure, *right_structure) {
                    continue;
                }
                let Some((left_match_permutation, left_matches, right_matches)) =
                    left_structure.match_indices(right_structure)
                else {
                    continue;
                };
                let degree = left_matches.iter().filter(|matched| **matched).count() as u32;
                if !accept_degree(degree) {
                    continue;
                }
                if let Some(graph) = graph
                    && !self.pair_matches_graph_edges(graph, *left_operand, *right_operand, degree)
                {
                    continue;
                }
                let proven_valid = if degree > 0
                    && let Some(abstract_graph) = &abstract_graph
                {
                    match abstract_graph.check_completion_after_merge(*left_operand, *right_operand)
                    {
                        LookaheadOutcome::Valid => true,
                        LookaheadOutcome::Unknown => false,
                        LookaheadOutcome::Deadlock => continue,
                    }
                } else {
                    true
                };
                let eliminates_duplicate = graph.is_some_and(|graph| {
                    self.pair_eliminates_duplicated_key(
                        graph,
                        *left_operand,
                        *right_operand,
                        &duplicated_keys,
                    )
                });
                let priority = DuplicatePriority {
                    proven_valid,
                    eliminates_duplicate,
                };
                if let Some((_, _, _, best_priority, _)) = &best
                    && priority < *best_priority
                {
                    continue;
                }

                let result_rank = left_matches.iter().filter(|matched| !**matched).count()
                    + right_matches.iter().filter(|matched| !**matched).count();
                let output_dense_size = if P::needs_output_dense_size() {
                    output_dense_size(
                        *left_structure,
                        *right_structure,
                        &left_matches,
                        &right_matches,
                    )
                } else {
                    1
                };
                let mut pair_estimate = if P::needs_sparse_estimate() {
                    match (left_tensor, right_tensor) {
                        (Some(left_tensor), Some(right_tensor)) => {
                            executor.tensor(*left_tensor).contraction_pair_estimate(
                                executor.tensor(*right_tensor),
                                &left_match_permutation,
                                &left_matches,
                                &right_matches,
                                *left_profile,
                                *right_profile,
                                output_dense_size,
                                EXACT_JOIN_LIMIT,
                            )
                        }
                        _ => super::TensorContractionPairEstimate::from_profiles(
                            *left_profile,
                            *right_profile,
                            output_dense_size,
                        ),
                    }
                } else {
                    super::TensorContractionPairEstimate::from_profiles(
                        *left_profile,
                        *right_profile,
                        output_dense_size,
                    )
                };
                if P::needs_capped_products() && left_tensor.is_some() && right_tensor.is_some() {
                    // Unique tensor coordinates admit at most one product per
                    // output coordinate and contracted-coordinate tuple. This
                    // cap is exact for dense support and remains conservative
                    // for sparse support, without assuming uniform occupancy.
                    // Lazy sums can contain several terms per coordinate, so
                    // their Cartesian estimate must not receive this cap.
                    let contracted_size = left_structure
                        .external_dims_iter()
                        .enumerate()
                        .filter(|(axis, _)| left_matches[*axis])
                        .map(|(_, dim)| {
                            usize::try_from(dim)
                                .map(|size| size as u128)
                                .unwrap_or(u128::MAX)
                        })
                        .fold(1u128, u128::saturating_mul);
                    pair_estimate.estimated_products = pair_estimate
                        .estimated_products
                        .min(output_dense_size.saturating_mul(contracted_size));
                }
                let estimated_definitions =
                    estimated_definitions_created(sharing, left_cost, right_cost, &pair_estimate);
                let score = ResultRankPairScore::new(
                    result_rank as u32,
                    degree,
                    *left_profile,
                    *right_profile,
                    pair_estimate,
                    estimated_definitions,
                );

                let replace = match &best {
                    None => true,
                    Some((_, _, _, best_priority, best_score)) => {
                        if priority != *best_priority {
                            priority > *best_priority
                        } else {
                            score.less_by(best_score, P::ORDER)
                        }
                    }
                };

                if replace {
                    best = Some((*left_operand, *right_operand, degree, priority, score));
                }
            }
        }

        best.map(|(left, right, degree, _, _)| (left, right, degree))
    }

    fn best_exterior_result_rank_pair_in_graph<Sc, FK, Store, P: PairScorePolicy>(
        &self,
        executor: &Store,
        graph: Option<&NetworkGraph<K, FK, Aind>>,
    ) -> Option<(usize, usize, u32)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure + FastTensorSumContractible<Sc>,
        <Store::Tensor as HasStructure>::Structure: StructureContract,
    {
        let sharing = dag_sharing_profile::<Store, P>(executor);
        let tensors = self
            .operands
            .iter()
            .enumerate()
            .filter_map(|(operand, _)| {
                let structure = self.tensor_structure(executor, operand)?;
                let (_, cost) =
                    self.tensor_operand_cost::<Sc, Store>(executor, operand, sharing)?;
                Some((operand, structure, cost))
            })
            .collect::<Vec<_>>();

        let mut best = None;
        for (left_position, (left_operand, left_structure, left_cost)) in tensors.iter().enumerate()
        {
            for (right_operand, right_structure, right_cost) in &tensors[left_position + 1..] {
                let left_profile = &left_cost.profile;
                let right_profile = &right_cost.profile;
                if structures_merge_unsoundly(*left_structure, *right_structure) {
                    continue;
                }
                let Ok((result_structure, left_matches, _, _)) =
                    left_structure.merge(right_structure)
                else {
                    continue;
                };
                let degree = left_matches.n_included() as u32;
                if degree != 0 {
                    continue;
                }
                if let Some(graph) = graph
                    && !self.pair_matches_graph_edges(graph, *left_operand, *right_operand, 0)
                {
                    continue;
                }

                // With no matched slots this is the saturating product of every
                // slot dimension of both operands; `TensorStructure::size`
                // would overflow `usize` for large sparse dimensions.
                let output_dense_size = if P::needs_output_dense_size() {
                    output_dense_size(*left_structure, *right_structure, &[], &[])
                } else {
                    1
                };
                let pair_estimate = super::TensorContractionPairEstimate::from_profiles(
                    *left_profile,
                    *right_profile,
                    output_dense_size,
                );
                let estimated_definitions =
                    estimated_definitions_created(sharing, left_cost, right_cost, &pair_estimate);
                let score = ResultRankPairScore::new(
                    result_structure.order() as u32,
                    degree,
                    *left_profile,
                    *right_profile,
                    pair_estimate,
                    estimated_definitions,
                );

                let replace = match &best {
                    None => true,
                    Some((_, _, _, best_score)) => score.less_by(best_score, P::ORDER),
                };

                if replace {
                    best = Some((*left_operand, *right_operand, degree, score));
                }
            }
        }

        best.map(|(left, right, degree, _)| (left, right, degree))
    }

    /// Contracts the matched pair that comes first in the score order of `P`.
    ///
    /// Returns `false` when no remaining pair shares a slot.
    #[allow(clippy::result_large_err)]
    pub(super) fn contract_one_by_result_rank<LT, T, L, Sc, CStrat, FK, Store, P: PairScorePolicy>(
        &mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        T::Structure: Display,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.contract_one::<LT, T, L, Sc, CStrat, FK, Store>(
            executor,
            graph,
            lib,
            Self::best_matched_pair_by::<Sc, FK, Store, P>,
            PairEvents::SCORED,
        )
    }

    /// Contracts the exterior-product pair that comes first in the score
    /// order of `P`.
    ///
    /// Returns `false` when fewer than two tensor operands remain.
    #[allow(clippy::result_large_err)]
    pub(super) fn contract_one_exterior_by_result_rank<
        LT,
        T,
        L,
        Sc,
        CStrat,
        FK,
        Store,
        P: PairScorePolicy,
    >(
        &mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        T::Structure: Display + StructureContract,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.contract_one::<LT, T, L, Sc, CStrat, FK, Store>(
            executor,
            graph,
            lib,
            Self::best_exterior_pair_by::<Sc, FK, Store, P>,
            PairEvents::SCORED_EXTERIOR,
        )
    }

    /// Returns the matched pair that comes first in the score order of `P`.
    fn best_matched_pair_by<Sc, FK, Store, P: PairScorePolicy>(
        &self,
        executor: &Store,
        graph: &NetworkGraph<K, FK, Aind>,
    ) -> Option<(usize, usize, u32)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure + FastTensorSumContractible<Sc>,
    {
        self.best_result_rank_pair_by_degree::<Sc, FK, Store, P>(executor, Some(graph), |degree| {
            degree > 0
        })
    }

    /// Returns the exterior-product pair that comes first in the score order
    /// of `P`.
    fn best_exterior_pair_by<Sc, FK, Store, P: PairScorePolicy>(
        &self,
        executor: &Store,
        graph: &NetworkGraph<K, FK, Aind>,
    ) -> Option<(usize, usize, u32)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure + FastTensorSumContractible<Sc>,
        <Store::Tensor as HasStructure>::Structure: StructureContract,
    {
        self.best_exterior_result_rank_pair_in_graph::<Sc, FK, Store, P>(executor, Some(graph))
    }

    /// Contracts `left` with `right`, reporting the pair through `events`
    /// when profiling is enabled.
    #[allow(clippy::result_large_err, clippy::too_many_arguments)]
    fn contract_profiled_pair<LT, T, L, Sc, CStrat, FK, Store>(
        &mut self,
        left: usize,
        right: usize,
        degree: u32,
        events: PairEvents,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        T::Structure: Display,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>> + Clone + Ref,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        let profile_pair = profile::enabled();
        let left_profile = profile_pair
            .then(|| self.tensor_operand_profile::<Sc, Store>(executor, left))
            .flatten()
            .map(|(_, profile)| profile);
        let right_profile = profile_pair
            .then(|| self.tensor_operand_profile::<Sc, Store>(executor, right))
            .flatten()
            .map(|(_, profile)| profile);
        let large_profile_pair = match (left_profile, right_profile) {
            (Some(left_profile), Some(right_profile)) => {
                left_profile.entries.saturating_mul(right_profile.entries) > 100_000
                    || left_profile
                        .total_bytes
                        .saturating_add(right_profile.total_bytes)
                        > 100_000_000
            }
            _ => false,
        };
        let log_pair = (profile_pair && large_profile_pair)
            || (profile::verbose() && (self.operands.len() > 4 || degree > 1));
        let pair_start = if profile_pair {
            if log_pair {
                eprintln!(
                    "spenso_profile product.{} operands={} left_operand={} right_operand={} degree={} left={} right={} left_profile={:?} right_profile={:?}",
                    events.start,
                    self.operands.len(),
                    left,
                    right,
                    degree,
                    self.tensor_structure(executor, left).unwrap(),
                    self.tensor_structure(executor, right).unwrap(),
                    left_profile,
                    right_profile,
                );
            }
            Some(std::time::Instant::now())
        } else {
            None
        };

        self.contract_pair::<LT, T, L, Sc, CStrat, FK, Store>(left, right, executor, graph, lib)?;

        if let Some(pair_start) = pair_start {
            let elapsed = pair_start.elapsed();
            if profile::verbose() || elapsed.as_millis() >= 100 {
                eprintln!(
                    "spenso_profile product.{} elapsed_ms={:.3}",
                    events.slow,
                    elapsed.as_secs_f64() * 1000.0,
                );
            }
        }

        Ok(())
    }

    /// Returns the local tensor pair with the minimum or maximum `score`
    /// without contracting it.
    ///
    /// Pairs whose merge by slot label is unsound, because an operand repeats
    /// a slot, the operands share an unmatched non-self-dual slot, or a matched
    /// slot has two compatible axes on one operand, are never scored or
    /// returned, so [`Self::contract_pair`] is safe on the result.
    pub fn best_tensor_pair_by<Store, Score: Ord, const LARGEST: bool>(
        &self,
        executor: &Store,
        mut score: impl FnMut(usize, usize, u32, &Store::Tensor, &Store::Tensor) -> Score,
    ) -> Option<(usize, usize, u32, Score)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
    {
        let tensors = self
            .operands
            .iter()
            .enumerate()
            .filter_map(|(operand, _)| {
                self.local_tensor_index(operand)
                    .map(|index| (operand, index))
            })
            .collect::<Vec<_>>();

        let mut best = None;
        for (left_position, (left_operand, left_tensor)) in tensors.iter().enumerate() {
            for (right_operand, right_tensor) in &tensors[left_position + 1..] {
                let left = executor.tensor(*left_tensor);
                let right = executor.tensor(*right_tensor);
                if structures_merge_unsoundly(left.structure(), right.structure()) {
                    continue;
                }
                let degree = matching_degree(left.structure(), right.structure());
                let candidate_score = score(*left_operand, *right_operand, degree, left, right);

                let replace = match &best {
                    None => true,
                    Some((_, _, _, best_score)) => {
                        if LARGEST {
                            candidate_score > *best_score
                        } else {
                            candidate_score < *best_score
                        }
                    }
                };

                if replace {
                    best = Some((*left_operand, *right_operand, degree, candidate_score));
                }
            }
        }

        best
    }

    pub fn best_tensor_pair_structure_by<Store, Score: Ord, const LARGEST: bool>(
        &self,
        executor: &Store,
        mut score: impl FnMut(
            usize,
            usize,
            u32,
            &<Store::Tensor as HasStructure>::Structure,
            &<Store::Tensor as HasStructure>::Structure,
        ) -> Score,
    ) -> Option<(usize, usize, u32, Score)>
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
    {
        let tensors = self
            .operands
            .iter()
            .enumerate()
            .filter_map(|(operand, _)| {
                self.tensor_structure(executor, operand)
                    .map(|structure| (operand, structure))
            })
            .collect::<Vec<_>>();

        let mut best = None;
        for (left_position, (left_operand, left)) in tensors.iter().enumerate() {
            for (right_operand, right) in &tensors[left_position + 1..] {
                if structures_merge_unsoundly(*left, *right) {
                    continue;
                }
                let degree = matching_degree(*left, *right);
                let candidate_score = score(*left_operand, *right_operand, degree, left, right);

                let replace = match &best {
                    None => true,
                    Some((_, _, _, best_score)) => {
                        if LARGEST {
                            candidate_score > *best_score
                        } else {
                            candidate_score < *best_score
                        }
                    }
                };

                if replace {
                    best = Some((*left_operand, *right_operand, degree, candidate_score));
                }
            }
        }

        best
    }

    #[allow(clippy::result_large_err)]
    pub fn finish<LT, T, L, Sc, FK, Store>(
        mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure + Clone + ScalarMul<Sc, Output = T>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        while self.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)? {}

        if self.operands.len() == 1 {
            Ok(self.operands.remove(0).leaf)
        } else {
            let operands = self
                .operands
                .iter()
                .enumerate()
                .map(|(position, operand)| {
                    let kind = match &operand.leaf {
                        NetworkLeaf::LocalTensor(_) => "LocalTensor".to_string(),
                        NetworkLeaf::TensorSum(indices) => format!("TensorSum({})", indices.len()),
                        NetworkLeaf::ScaledTensor(term) => {
                            format!("ScaledTensor(scaled={})", term.scale.is_some())
                        }
                        NetworkLeaf::ScaledTensorSum(terms) => {
                            let scaled = terms.iter().filter(|term| term.scale.is_some()).count();
                            format!("ScaledTensorSum(terms={},scaled={scaled})", terms.len())
                        }
                        NetworkLeaf::LibraryKey { .. } => "LibraryKey".to_string(),
                        NetworkLeaf::Scalar(_) => "Scalar".to_string(),
                    };
                    let structure = self
                        .tensor_structure(executor, position)
                        .map(|structure| {
                            format!(
                                "order={},dense_size={}",
                                structure.order(),
                                structure.size().unwrap_or(0)
                            )
                        })
                        .unwrap_or_else(|| "no_tensor_structure".to_string());
                    format!("#{position}:{kind}:{structure}:source={:?}", operand.source)
                })
                .collect::<Vec<_>>();
            let mut matching_pairs = Vec::new();
            for left in 0..self.operands.len() {
                let Some(left_structure) = self.tensor_structure(executor, left) else {
                    continue;
                };
                for right in left + 1..self.operands.len() {
                    let Some(right_structure) = self.tensor_structure(executor, right) else {
                        continue;
                    };
                    let Some((_, left_matches, _)) = left_structure.match_indices(right_structure)
                    else {
                        continue;
                    };
                    let degree = left_matches.iter().filter(|matched| **matched).count();
                    if degree > 0 {
                        matching_pairs.push(format!("#{left}-#{right}:degree={degree}"));
                    }
                }
            }

            Err(TensorNetworkError::Other(eyre!(
                "product contraction did not collapse to one leaf; {} operands remain; operands=[{}]; matching_pairs=[{}]",
                self.operands.len(),
                operands.join(", "),
                matching_pairs.join(", ")
            )))
        }
    }

    /// Contracts the pairs that an earlier execution of this product logged
    /// before any other pair, without rescoring them.
    ///
    /// Call this on a product that has not yet contracted a pair. Scalars are
    /// absorbed before every pair, as the strategies do. A pair whose operands
    /// were already combined by scalar absorption is skipped. If an operand of
    /// a pair is no longer a tensor operand, which differing values can cause,
    /// or if the pair fails the slot-label, graph-edge or reused-dummy checks
    /// of fresh pair selection, which relabelled ports can cause, replay
    /// stops: the caller's strategy then contracts what remains, so a replay
    /// never contracts an invalid pair. The logged pairs of this
    /// product are those that it actually contracted.
    ///
    /// # Errors
    ///
    /// Returns an error if this product already contracted a pair or a pair
    /// refers to an operand that cannot exist at its position in `recorded`,
    /// and propagates the failures of [`Self::contract_pair`].
    #[allow(clippy::result_large_err)]
    pub fn replay<LT, T, L, Sc, CStrat, FK, Store>(
        &mut self,
        recorded: &ProductPairs,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        Aind: AbsInd,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        T::Structure: Display,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        if recorded.0.is_empty() {
            return Ok(());
        }
        let operands = self.next_id;
        if self.pairs.as_ref().is_some_and(|p| !p.0.is_empty()) {
            return Err(TensorNetworkError::Other(eyre!(
                "a product replays its pairs before contracting any other pair"
            )));
        }
        let identities = u32::try_from(recorded.0.len())
            .ok()
            .and_then(|pairs| operands.checked_add(pairs))
            .ok_or_else(|| {
                TensorNetworkError::Other(eyre!("recorded pairs exceed the operand identities"))
            })?;
        // Maps each recorded identity (0..operands for children, operands + k for the k-th
        // recorded pair) to the current dense actual `OperandId` in `self.operands`. Keeping
        // recorded and actual identities separate ensures that any logged fallback pairs remain
        // densely numbered and directly replayable.
        let mut live_map = (0..identities).map(OperandId).collect::<Vec<_>>();
        // Contractions only merge operands, so a product without reused dummy
        // labels never acquires them and needs no deadlock lookahead.
        let reused_dummies = !self.duplicated_slot_keys(graph).is_empty();
        for (rec_result, &[rec_left, rec_right]) in (operands..).zip(&recorded.0) {
            let rec_result = OperandId(rec_result);
            if rec_left >= rec_result || rec_right >= rec_result {
                return Err(TensorNetworkError::Other(eyre!(
                    "recorded pair refers to an operand that does not exist yet"
                )));
            }
            self.absorb_scalars::<LT, T, L, Sc, FK, Store>(
                executor,
                graph,
                lib,
                Some(&mut live_map),
            )?;
            let left = live_map[rec_left.as_index()];
            let right = live_map[rec_right.as_index()];
            if left == right {
                live_map[rec_result.as_index()] = left;
                continue;
            }
            let (Some(left_position), Some(right_position)) =
                (self.tensor_position(left), self.tensor_position(right))
            else {
                break;
            };
            self.materialize_libraries::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
            if !self.replayed_pair_is_admissible(
                &*executor,
                graph,
                left_position,
                right_position,
                reused_dummies,
            ) {
                break;
            }
            let actual_result = OperandId(self.next_id);
            self.contract_pair::<LT, T, L, Sc, CStrat, FK, Store>(
                left_position,
                right_position,
                executor,
                graph,
                lib,
            )?;
            for mapped in &mut live_map {
                if *mapped == left || *mapped == right {
                    *mapped = actual_result;
                }
            }
            live_map[rec_result.as_index()] = actual_result;
        }
        Ok(())
    }

    /// Reports whether the tensor operands at `left` and `right` pass the
    /// checks that fresh pair selection applies before contracting them.
    ///
    /// Neither operand may repeat a slot beyond what [`OrderedStructure::merge`]
    /// accepts, the operands must share no unmatched non-self-dual slot, no
    /// matched slot may have two compatible axes on one operand, and their matched
    /// slot labels must agree with the graph slot edges between their sources,
    /// so a reindexed port that reuses a dummy label is never summed over. With `reused_dummies`, the merge must also be proven to leave the
    /// remaining operands contractible.
    fn replayed_pair_is_admissible<FK, Store>(
        &self,
        executor: &Store,
        graph: &NetworkGraph<K, FK, Aind>,
        left: usize,
        right: usize,
        reused_dummies: bool,
    ) -> bool
    where
        Store: NetworkStoreAccess,
        Store::Tensor: HasStructure,
    {
        let (Some(left_structure), Some(right_structure)) = (
            self.tensor_structure(executor, left),
            self.tensor_structure(executor, right),
        ) else {
            return false;
        };
        if structures_merge_unsoundly(left_structure, right_structure) {
            return false;
        }
        let degree = matching_degree(left_structure, right_structure);
        if !self.pair_matches_graph_edges(graph, left, right, degree) {
            return false;
        }
        degree == 0
            || !reused_dummies
            || AbstractSlotGraph::from_product(self, executor, graph)
                .check_completion_after_merge(left, right)
                == LookaheadOutcome::Valid
    }

    /// The position of the tensor operand with identity `id`, if there is one.
    fn tensor_position(&self, id: OperandId) -> Option<usize> {
        self.operands
            .iter()
            .position(|operand| operand.id == id)
            .filter(|position| !matches!(self.operands[*position].leaf, NetworkLeaf::Scalar(_)))
    }

    /// Replaces the operands at `left` and `right` by their contraction `leaf`
    /// with the next dense pair identity, and logs the pair when logging is
    /// enabled.
    fn replace_pair(&mut self, left: usize, right: usize, leaf: NetworkLeaf<K, Aind>) {
        if let Some(pairs) = &mut self.pairs {
            pairs
                .0
                .push([self.operands[left].id, self.operands[right].id]);
        }
        let id = OperandId(self.next_id);
        self.next_id += 1;
        let mut positions = [left, right];
        positions.sort_unstable();
        self.replace_operands(&positions, ProductOperand::replaced(leaf, None, id));
    }

    fn replace_operands(&mut self, positions: &[usize], mut replacement: ProductOperand<K, Aind>) {
        if replacement.graph_sources.is_empty() {
            let mut merged_sources = Vec::new();
            for position in positions {
                merged_sources.extend_from_slice(&self.operands[*position].graph_sources);
            }
            replacement.graph_sources = merged_sources;
        }
        let insert_at = positions[0];
        for position in positions.iter().rev() {
            self.operands.remove(*position);
        }
        self.operands
            .insert(insert_at.min(self.operands.len()), replacement);
    }

    /// Splits the operands into their connected slot components.
    ///
    /// Library operands are materialized first so that every tensor operand
    /// exposes its structure. Connectivity follows the slot edges of `graph`
    /// between the operands' source nodes; see [`ProductComponents`].
    /// Operands that [`Self::contract_scalars`] folds into the scalar factor,
    /// and operands without a tensor structure, are returned as
    /// [`ProductComponents::scalars`].
    ///
    /// # Errors
    ///
    /// Propagates library-resolution failures.
    pub fn into_components<LT, T, L, Sc, FK, Store>(
        mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<ProductComponents<K, Aind>, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        LT: LibraryTensor + Clone,
        T: HasStructure + From<LT::WithIndices>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.materialize_libraries::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;

        let mut scalar_positions = Vec::new();
        let mut tensors = Vec::new();
        for position in 0..self.operands.len() {
            match self.tensor_structure(executor, position) {
                Some(structure) if !self.is_scalar_operand(executor, position) => {
                    tensors.push(ComponentMember {
                        position,
                        structure,
                        source: self.operands[position].source(graph),
                    });
                }
                _ => scalar_positions.push(position),
            }
        }

        let member_of_source = tensors
            .iter()
            .enumerate()
            .filter_map(|(member, tensor)| Some((tensor.source?, member)))
            .collect::<BTreeMap<_, _>>();
        let mut parents = (0..tensors.len()).collect::<Vec<_>>();
        for (member, tensor) in tensors.iter().enumerate() {
            let Some(source) = tensor.source else {
                for (other, candidate) in tensors.iter().enumerate() {
                    if other != member && matching_degree(tensor.structure, candidate.structure) > 0
                    {
                        join_components(&mut parents, member, other);
                    }
                }
                continue;
            };
            for hedge in graph.graph.iter_crown(source) {
                if graph.graph[[&hedge]].is_slot()
                    && let Some(&other) =
                        member_of_source.get(&graph.graph.node_id(graph.graph.inv(hedge)))
                {
                    join_components(&mut parents, member, other);
                }
            }
        }

        let mut component_of_root = vec![None; tensors.len()];
        let mut component_positions: Vec<Vec<usize>> = Vec::new();
        for (member, tensor) in tensors.iter().enumerate() {
            let root = component_root(&mut parents, member);
            let component = *component_of_root[root].get_or_insert_with(|| {
                component_positions.push(Vec::new());
                component_positions.len() - 1
            });
            component_positions[component].push(tensor.position);
        }

        // Components are contracted on their own and never logged for replay.
        // They keep the operand identities and continue the result identities.
        let next_id = self.next_id;
        let mut operands = self.operands.into_iter().map(Some).collect::<Vec<_>>();
        let mut take = |positions: &[usize]| Self {
            operands: positions
                .iter()
                .map(|position| {
                    operands[*position]
                        .take()
                        .expect("each operand belongs to exactly one component")
                })
                .collect(),
            pairs: None,
            next_id,
        };
        let scalars = (!scalar_positions.is_empty()).then(|| take(&scalar_positions));
        let components = component_positions
            .iter()
            .map(|positions| take(positions))
            .collect();

        Ok(ProductComponents {
            scalars,
            components,
        })
    }

    /// Contracts each connected slot component without exterior products
    /// between components.
    ///
    /// The scalar operands are first folded together in operand order, as
    /// ordinary contraction does before it selects a pair; a product with a
    /// single tensor operand absorbs them into that operand.
    /// `contract_component` then rewrites one component, normally by
    /// contracting its matched pairs. Each component and the scalar operands
    /// are finally finished into single leaves. A connected component never
    /// needs an exterior product, since contracting a matched pair keeps the
    /// remaining operands connected.
    ///
    /// # Errors
    ///
    /// Propagates library-resolution and contraction failures, and reports a
    /// component that did not collapse to one leaf.
    pub fn contract_components<LT, T, L, Sc, FK, Store>(
        mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
        mut contract_component: impl FnMut(
            &mut Self,
            &mut Store,
        ) -> Result<(), TensorNetworkError<K, FK>>,
    ) -> Result<ProductFactors<K, Aind>, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        LT: LibraryTensor + Clone,
        T: HasStructure + Clone + From<LT::WithIndices> + ScalarMul<Sc, Output = T>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        let ProductComponents {
            scalars,
            components,
        } = self.into_components::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;

        let mut factors = Vec::with_capacity(components.len());
        for mut component in components {
            contract_component(&mut component, executor)?;
            factors.push(component.finish::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?);
        }
        let scalar = scalars
            .map(|scalars| scalars.finish::<LT, T, L, Sc, FK, Store>(executor, graph, lib))
            .transpose()?;

        Ok(ProductFactors { factors, scalar })
    }

    /// Contracts matched pairs in the score order of `P` until none remains.
    ///
    /// Scalar operands are folded after each contraction. Disjoint tensor
    /// operands are left in place.
    ///
    /// # Errors
    ///
    /// Propagates library-resolution, coefficient, and contraction failures.
    fn contract_matched_by_result_rank<LT, T, L, Sc, CStrat, FK, Store, P: PairScorePolicy>(
        &mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        T::Structure: Display,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        while self.contract_one_by_result_rank::<LT, T, L, Sc, CStrat, FK, Store, P>(
            executor, graph, lib,
        )? {
            self.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        }
        Ok(())
    }

    /// Contracts minimum-degree pairs until one tensor operand remains.
    ///
    /// Matched pairs are preferred; disjoint operands are combined by exterior
    /// product only once no pair shares a slot. Scalar operands are folded
    /// after each contraction, as in [`SmallestDegree`].
    ///
    /// # Errors
    ///
    /// Propagates library-resolution, coefficient, and contraction failures.
    pub fn contract_by_smallest_degree<LT, T, L, Sc, CStrat, FK, Store>(
        &mut self,
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        T::Structure: Display,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        self.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        while self
            .contract_one_by_degree::<LT, T, L, Sc, CStrat, FK, Store>(executor, graph, lib)?
        {
            self.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        }
        Ok(())
    }

    /// Contracts the product of `operation` with at most `N` calls of
    /// `step`, as [`Incremental`] does, and returns its replacement leaf.
    ///
    /// Pairs in `replay` are contracted first. Scalar operands are folded
    /// before the first step and after each one, and `step` returns `false`
    /// once it finds no pair to contract.
    fn contract_incremental<const N: usize, LT, T, L, Sc, CStrat, FK, Store>(
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        replay: Option<&ProductPairs>,
        record: Option<&mut ProductPairs>,
        mut step: impl FnMut(&mut Self, &mut Store) -> Result<bool, TensorNetworkError<K, FK>>,
    ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        LT: LibraryTensor + Clone,
        T: HasStructure
            + From<LT::WithIndices>
            + Contract<T, CStrat, LCM = T>
            + Clone
            + Ref
            + FastTensorSum
            + FastTensorSumContractible<Sc>
            + TensorCommonFactor<Sc>
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        T::Structure: Display,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        let mut product =
            Self::from_operation(graph, operation)?.with_pair_logging(record.is_some());
        if let Some(replay) = replay {
            product.replay::<LT, T, L, Sc, CStrat, FK, Store>(replay, executor, graph, lib)?;
        }
        product.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        for _ in 0..N {
            if !step(&mut product, executor)? {
                break;
            }
            product.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        }
        product.write_pairs(record);
        product.finish::<LT, T, L, Sc, FK, Store>(executor, graph, lib)
    }

    /// Rewrites the product of `operation` in `graph` with at most `N` calls
    /// of `step`, as [`Incremental`] does, and reports whether it changed.
    ///
    /// Scalar operands are folded before the first step and after each one;
    /// folding that leaves a single operand ends the rewrite. `step` returns
    /// `false` once it finds no pair to contract.
    fn contract_incremental_in_place<const N: usize, LT, T, L, Sc, FK, Store>(
        executor: &mut Store,
        graph: &mut NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        ignored: &mut SuBitGraph,
        mut step: impl FnMut(
            &mut Self,
            &mut Store,
            &mut NetworkGraph<K, FK, Aind>,
            &mut SuBitGraph,
        ) -> Result<bool, TensorNetworkError<K, FK>>,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
        K: Clone + Debug + Display,
        FK: Debug + Display,
        LT: LibraryTensor + Clone,
        T: HasStructure + Clone + ScalarMul<Sc, Output = T>,
        L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
        Sc: for<'a> MulAssign<Sc::Ref<'a>>
            + Clone
            + for<'a> MulAssign<T::ScalarRef<'a>>
            + From<T::Scalar>
            + Ref,
        LT::WithIndices:
            ScalarMul<Sc, Output = T> + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
        <T::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
    {
        let mut product = Self::from_operation(graph, operation)?;
        let mut progress = false;
        let mut steps = 0;
        loop {
            match product.contract_scalars_in_place::<LT, T, L, Sc, FK, Store>(
                executor, graph, operation, lib, ignored,
            )? {
                ProductRewriteProgress::NoProgress => {}
                ProductRewriteProgress::UpdatedProduct => progress = true,
                ProductRewriteProgress::CollapsedProduct => return Ok(true),
            }
            if steps == N || !step(&mut product, executor, graph, ignored)? {
                return Ok(progress);
            }
            steps += 1;
            progress = true;
        }
    }
}

/// A tensor operand considered while splitting a product into components.
struct ComponentMember<'a, S> {
    position: usize,
    structure: &'a S,
    source: Option<NodeIndex>,
}

/// Joins the components of two members, keeping the earlier root so that roots
/// follow operand order.
fn join_components(parents: &mut [usize], left: usize, right: usize) {
    let left_root = component_root(parents, left);
    let right_root = component_root(parents, right);
    parents[left_root.max(right_root)] = left_root.min(right_root);
}

/// Returns the root of `member`'s component, halving the path on the way.
fn component_root(parents: &mut [usize], mut member: usize) -> usize {
    while parents[member] != member {
        parents[member] = parents[parents[member]];
        member = parents[member];
    }
    member
}

fn matching_degree<S>(left: &S, right: &S) -> u32
where
    S: TensorStructure,
{
    left.match_indices(right)
        .map(|(_, matched, _)| matched.into_iter().filter(|matched| *matched).count() as u32)
        .unwrap_or(0)
}

fn output_dense_size<S>(left: &S, right: &S, left_matches: &[bool], right_matches: &[bool]) -> u128
where
    S: TensorStructure,
{
    let left_size = left
        .external_dims_iter()
        .enumerate()
        .filter(|(axis, _)| !left_matches.get(*axis).copied().unwrap_or(false))
        .map(|(_, dim)| usize::try_from(dim).unwrap_or(usize::MAX) as u128)
        .fold(1u128, u128::saturating_mul);
    let right_size = right
        .external_dims_iter()
        .enumerate()
        .filter(|(axis, _)| !right_matches.get(*axis).copied().unwrap_or(false))
        .map(|(_, dim)| usize::try_from(dim).unwrap_or(usize::MAX) as u128)
        .fold(1u128, u128::saturating_mul);
    left_size.saturating_mul(right_size).max(1)
}

impl<
    CStrat,
    LT: LibraryTensor + Clone,
    T: HasStructure
        + TensorStructure
        + Clone
        + Contract<T, CStrat, LCM = T>
        + ScalarMul<Sc, Output = T>
        + Contract<LT::WithIndices, LCM = T>
        + From<LT::WithIndices>
        + Ref
        + FastTensorSum
        + FastTensorSumContractible<Sc>
        + TensorCommonFactor<Sc>
        + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
    L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
    Sc: for<'a> MulAssign<Sc::Ref<'a>>
        + Clone
        + for<'a> MulAssign<T::ScalarRef<'a>>
        + From<T::Scalar>
        + Ref,
    Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
    K: Display + Debug + Clone,
    FK: Display + Debug + Clone,
    Aind: AbsInd,
> ContractionStrategy<Store, L, K, FK, Aind> for ContractScalars<CStrat>
where
    LT::WithIndices: Contract<LT::WithIndices, LCM = T>
        + ScalarMul<Sc, Output = T>
        + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
    <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
    <T::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
{
    const SUPPORTS_PARTIAL_GRAPH_REWRITE: bool = true;

    fn contract(
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        _replay: Option<&ProductPairs>,
        record: Option<&mut ProductPairs>,
    ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        // This strategy never contracts a pair, so it has none to replay.
        if let Some(record) = record {
            *record = ProductPairs::default();
        }
        let mut product = ProductContraction::from_operation(graph, operation)?;
        if let Some(leaf) = product.closed_tensor_product::<T, Sc, CStrat, FK, _>(executor)? {
            return Ok(leaf);
        }
        product.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
        product.finish::<LT, T, L, Sc, FK, Store>(executor, graph, lib)
    }

    fn contract_product_in_place(
        executor: &mut Store,
        graph: &mut NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        ignored: &mut SuBitGraph,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        K: Display + Debug,
        FK: Display + Debug,
        Aind: AbsInd,
    {
        let mut product = ProductContraction::from_operation(graph, operation)?;
        if let Some(leaf) = product.closed_tensor_product::<T, Sc, CStrat, FK, _>(executor)? {
            graph
                .identify_subgraph_nodes_without_deleting_self_edges(
                    operation.hedges(),
                    NetworkNode::Leaf(leaf),
                    ignored,
                )
                .ok_or_else(|| {
                    TensorNetworkError::Other(eyre!("ready scalar product has no nodes"))
                })?;
            graph.finish_deferred_node_identifications();
            return Ok(true);
        }
        product
            .contract_scalars_in_place::<LT, T, L, Sc, FK, Store>(
                executor, graph, operation, lib, ignored,
            )
            .map(|progress| progress.made_progress())
    }
}

impl<
    CStrat,
    LT: LibraryTensor + Clone,
    T: HasStructure
        + TensorStructure
        + Clone
        + Contract<T, CStrat, LCM = T>
        + ScalarMul<Sc, Output = T>
        + Contract<LT::WithIndices, LCM = T>
        + From<LT::WithIndices>
        + Ref
        + FastTensorSum
        + FastTensorSumContractible<Sc>
        + TensorCommonFactor<Sc>
        + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
    L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
    Sc: for<'a> MulAssign<Sc::Ref<'a>>
        + Clone
        + for<'a> MulAssign<T::ScalarRef<'a>>
        + From<T::Scalar>
        + Ref,
    Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
    K: Display + Debug + Clone,
    FK: Display + Debug + Clone,
    Aind: AbsInd,
> ContractionStrategy<Store, L, K, FK, Aind> for SmallestDegree<CStrat>
where
    LT::WithIndices: Contract<LT::WithIndices, LCM = T>
        + ScalarMul<Sc, Output = T>
        + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
    <LT::WithIndices as HasStructure>::Structure: Display,
    T::Structure: Display,
    <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
{
    fn contract(
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        replay: Option<&ProductPairs>,
        record: Option<&mut ProductPairs>,
    ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        let mut product = ProductContraction::from_operation(graph, operation)?
            .with_pair_logging(record.is_some());
        if let Some(replay) = replay {
            product.replay::<LT, T, L, Sc, CStrat, FK, Store>(replay, executor, graph, lib)?;
        }
        product
            .contract_by_smallest_degree::<LT, T, L, Sc, CStrat, FK, Store>(executor, graph, lib)?;
        product.write_pairs(record);
        product.finish::<LT, T, L, Sc, FK, Store>(executor, graph, lib)
    }

    fn contract_factorized(
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
    ) -> Result<Option<ProductFactors<K, Aind>>, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        ProductContraction::from_operation(graph, operation)?
            .contract_components::<LT, T, L, Sc, FK, Store>(
                executor,
                graph,
                lib,
                |component, executor| {
                    component.contract_by_smallest_degree::<LT, T, L, Sc, CStrat, FK, Store>(
                        executor, graph, lib,
                    )
                },
            )
            .map(Some)
    }
}

impl<
    CStrat,
    LT: LibraryTensor + Clone,
    T: HasStructure
        + TensorStructure
        + Clone
        + Contract<T, CStrat, LCM = T>
        + ScalarMul<Sc, Output = T>
        + Contract<LT::WithIndices, LCM = T>
        + From<LT::WithIndices>
        + Ref
        + FastTensorSum
        + FastTensorSumContractible<Sc>
        + TensorCommonFactor<Sc>
        + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
    L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
    Sc: for<'a> MulAssign<Sc::Ref<'a>>
        + Clone
        + for<'a> MulAssign<T::ScalarRef<'a>>
        + From<T::Scalar>
        + Ref,
    Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
    K: Display + Debug + Clone,
    FK: Display + Debug + Clone,
    Aind: AbsInd,
    const N: usize,
> ContractionStrategy<Store, L, K, FK, Aind> for Incremental<SmallestDegree<CStrat>, N>
where
    LT::WithIndices: Contract<LT::WithIndices, LCM = T>
        + ScalarMul<Sc, Output = T>
        + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
    <LT::WithIndices as HasStructure>::Structure: Display,
    T::Structure: Display,
    <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
    <T::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
{
    const SUPPORTS_PARTIAL_GRAPH_REWRITE: bool = true;

    fn contract(
        executor: &mut Store,
        graph: &NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        replay: Option<&ProductPairs>,
        record: Option<&mut ProductPairs>,
    ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        ProductContraction::contract_incremental::<N, LT, T, L, Sc, CStrat, FK, Store>(
            executor,
            graph,
            operation,
            lib,
            replay,
            record,
            |product, executor| {
                product
                    .contract_one_by_degree::<LT, T, L, Sc, CStrat, FK, Store>(executor, graph, lib)
            },
        )
    }

    fn contract_product_in_place(
        executor: &mut Store,
        graph: &mut NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        ignored: &mut SuBitGraph,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        K: Display + Debug,
        FK: Display + Debug,
        Aind: AbsInd,
    {
        ProductContraction::contract_incremental_in_place::<N, LT, T, L, Sc, FK, Store>(
            executor,
            graph,
            operation,
            lib,
            ignored,
            |product, executor, graph, ignored| {
                product.contract_one_in_place::<LT, T, L, Sc, CStrat, FK, Store>(
                    executor,
                    graph,
                    lib,
                    ignored,
                    ProductContraction::smallest_degree_pair::<FK, Store>,
                    PairEvents::DEGREE,
                )
            },
        )
    }
}

/// Implements [`ContractionStrategy`] for the greedy score-order strategies
/// and their [`Incremental`] forms, which share one implementation and differ
/// only in their [`PairScorePolicy::ORDER`].
macro_rules! scored_contraction_strategy {
    ($($strategy:ident),+ $(,)?) => {$(
        impl<
            CStrat,
            LT: LibraryTensor + Clone,
            T: HasStructure
                + TensorStructure
                + Clone
                + Contract<T, CStrat, LCM = T>
                + ScalarMul<Sc, Output = T>
                + Contract<LT::WithIndices, LCM = T>
                + From<LT::WithIndices>
                + Ref
                + FastTensorSum
                + FastTensorSumContractible<Sc>
                + TensorCommonFactor<Sc>
                + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
            L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
            Sc: for<'a> MulAssign<Sc::Ref<'a>>
                + Clone
                + for<'a> MulAssign<T::ScalarRef<'a>>
                + From<T::Scalar>
                + Ref,
            Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
            K: Display + Debug + Clone,
            FK: Display + Debug + Clone,
            Aind: AbsInd,
        > ContractionStrategy<Store, L, K, FK, Aind> for $strategy<CStrat>
        where
            LT::WithIndices: Contract<LT::WithIndices, LCM = T>
                + ScalarMul<Sc, Output = T>
                + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
            <LT::WithIndices as HasStructure>::Structure: Display,
            T::Structure: Display + StructureContract,
            <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
                IsAbstractSlot<Aind = Aind>,
        {
            fn contract(
                executor: &mut Store,
                graph: &NetworkGraph<K, FK, Aind>,
                operation: &NetworkOperation<FK>,
                lib: &L,
                replay: Option<&ProductPairs>,
                record: Option<&mut ProductPairs>,
            ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
            where
                K: Display,
                FK: Display,
            {
                let mut product = ProductContraction::from_operation(graph, operation)?
                    .with_pair_logging(record.is_some());
                if let Some(replay) = replay {
                    product.replay::<LT, T, L, Sc, CStrat, FK, Store>(
                        replay, executor, graph, lib,
                    )?;
                }
                product.contract_matched_by_result_rank::<LT, T, L, Sc, CStrat, FK, Store, Self>(
                    executor, graph, lib,
                )?;
                while product
                    .contract_one_exterior_by_result_rank::<LT, T, L, Sc, CStrat, FK, Store, Self>(
                        executor, graph, lib,
                    )?
                {
                    product.contract_scalars::<LT, T, L, Sc, FK, Store>(executor, graph, lib)?;
                }
                product.write_pairs(record);
                product.finish::<LT, T, L, Sc, FK, Store>(executor, graph, lib)
            }

            fn contract_factorized(
                executor: &mut Store,
                graph: &NetworkGraph<K, FK, Aind>,
                operation: &NetworkOperation<FK>,
                lib: &L,
            ) -> Result<Option<ProductFactors<K, Aind>>, TensorNetworkError<K, FK>>
            where
                K: Display,
                FK: Display,
            {
                ProductContraction::from_operation(graph, operation)?
                    .contract_components::<LT, T, L, Sc, FK, Store>(
                        executor,
                        graph,
                        lib,
                        |component, executor| {
                            component.contract_matched_by_result_rank::<
                                LT,
                                T,
                                L,
                                Sc,
                                CStrat,
                                FK,
                                Store,
                                Self,
                            >(executor, graph, lib)
                        },
                    )
                    .map(Some)
            }
        }

        impl<
            CStrat,
            LT: LibraryTensor + Clone,
            T: HasStructure
                + TensorStructure
                + Clone
                + Contract<T, CStrat, LCM = T>
                + ScalarMul<Sc, Output = T>
                + Contract<LT::WithIndices, LCM = T>
                + From<LT::WithIndices>
                + Ref
                + FastTensorSum
                + FastTensorSumContractible<Sc>
                + TensorCommonFactor<Sc>
                + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
            L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>,
            Sc: for<'a> MulAssign<Sc::Ref<'a>>
                + Clone
                + for<'a> MulAssign<T::ScalarRef<'a>>
                + From<T::Scalar>
                + Ref,
            Store: NetworkStoreAccess<Tensor = T, Scalar = Sc>,
            K: Display + Debug + Clone,
            FK: Display + Debug + Clone,
            Aind: AbsInd,
            const N: usize,
        > ContractionStrategy<Store, L, K, FK, Aind> for Incremental<$strategy<CStrat>, N>
        where
            LT::WithIndices: Contract<LT::WithIndices, LCM = T>
                + ScalarMul<Sc, Output = T>
                + ApplyPendingIndexPermutation<Output = LT::WithIndices>,
            <LT::WithIndices as HasStructure>::Structure: Display,
            T::Structure: Display + StructureContract,
            <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
                IsAbstractSlot<Aind = Aind>,
            <T::Structure as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
        {
            const SUPPORTS_PARTIAL_GRAPH_REWRITE: bool = true;

            fn contract(
                executor: &mut Store,
                graph: &NetworkGraph<K, FK, Aind>,
                operation: &NetworkOperation<FK>,
                lib: &L,
                replay: Option<&ProductPairs>,
                record: Option<&mut ProductPairs>,
            ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
            where
                K: Display,
                FK: Display,
            {
                ProductContraction::contract_incremental::<N, LT, T, L, Sc, CStrat, FK, Store>(
                    executor,
                    graph,
                    operation,
                    lib,
                    replay,
                    record,
                    |product, executor| {
                        Ok(product.contract_one_by_result_rank::<
                            LT,
                            T,
                            L,
                            Sc,
                            CStrat,
                            FK,
                            Store,
                            $strategy<CStrat>,
                        >(executor, graph, lib)?
                            || product.contract_one_exterior_by_result_rank::<
                                LT,
                                T,
                                L,
                                Sc,
                                CStrat,
                                FK,
                                Store,
                                $strategy<CStrat>,
                            >(executor, graph, lib)?)
                    },
                )
            }

            fn contract_product_in_place(
                executor: &mut Store,
                graph: &mut NetworkGraph<K, FK, Aind>,
                operation: &NetworkOperation<FK>,
                lib: &L,
                ignored: &mut SuBitGraph,
            ) -> Result<bool, TensorNetworkError<K, FK>>
            where
                K: Display + Debug,
                FK: Display + Debug,
                Aind: AbsInd,
            {
                ProductContraction::contract_incremental_in_place::<N, LT, T, L, Sc, FK, Store>(
                    executor,
                    graph,
                    operation,
                    lib,
                    ignored,
                    |product, executor, graph, ignored| {
                        Ok(product.contract_one_in_place::<LT, T, L, Sc, CStrat, FK, Store>(
                            executor,
                            graph,
                            lib,
                            ignored,
                            ProductContraction::best_matched_pair_by::<
                                Sc,
                                FK,
                                Store,
                                $strategy<CStrat>,
                            >,
                            PairEvents::SCORED,
                        )? || product.contract_one_in_place::<LT, T, L, Sc, CStrat, FK, Store>(
                            executor,
                            graph,
                            lib,
                            ignored,
                            ProductContraction::best_exterior_pair_by::<
                                Sc,
                                FK,
                                Store,
                                $strategy<CStrat>,
                            >,
                            PairEvents::SCORED_EXTERIOR,
                        )?)
                    },
                )
            }
        }
    )+};
}

scored_contraction_strategy!(MinResultRank, MinIntermediateCost, MinDagWork);

#[cfg(test)]
mod dag_work_tests {
    use super::*;

    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::library::{DummyKey, DummyLibrary};
    use crate::network::store::{NetworkStore, TensorScalarStore};
    use crate::network::{ExecutionResult, Network, Sequential, TensorContractionPairEstimate};
    use crate::structure::OrderedStructure;
    use crate::structure::abstract_index::AbstractIndex;
    #[cfg(target_pointer_width = "64")]
    use crate::structure::concrete_index::FlatIndex;
    use crate::structure::representation::{Euclidean, RepName};
    use crate::tensors::data::DenseTensor;
    #[cfg(target_pointer_width = "64")]
    use crate::tensors::data::SparseTensor;

    const HANDLE_BYTES: usize = 16;

    fn profile(entries: usize, mean_bytes: usize, simple_tensor: bool) -> TensorContractionProfile {
        TensorContractionProfile {
            entries,
            total_terms: entries.saturating_mul(2),
            max_terms: 2,
            total_bytes: entries.saturating_mul(mean_bytes),
            max_bytes: mean_bytes,
            common_factor_count: 0,
            simple_tensor,
        }
    }

    /// Shared-component counts of `symbolic` components of `mean_bytes`
    /// bytes each.
    fn counts(symbolic: usize, mean_bytes: usize) -> SharedComponentCounts {
        SharedComponentCounts {
            symbolic,
            bytes: symbolic.saturating_mul(mean_bytes),
            max_bytes: mean_bytes,
            ..SharedComponentCounts::default()
        }
    }

    /// A single-term operand with the given profile and counts.
    fn operand(profile: TensorContractionProfile, shared: SharedComponentCounts) -> OperandCost {
        OperandCost {
            profile,
            shared,
            terms: 1,
        }
    }

    /// A symbolic operand whose `entries` components have `mean_bytes`
    /// bytes each, `protected` of them mentioning a protected symbol.
    fn symbolic(entries: usize, mean_bytes: usize, protected: usize) -> OperandCost {
        operand(
            profile(entries, mean_bytes, false),
            SharedComponentCounts {
                protected,
                ..counts(entries, mean_bytes)
            },
        )
    }

    /// A symbolic operand whose components are all nonzero numbers.
    fn numeric(entries: usize) -> OperandCost {
        operand(
            profile(entries, 8, true),
            SharedComponentCounts {
                numeric: entries,
                ..counts(entries, 8)
            },
        )
    }

    /// A symbolic operand whose components are all zero.
    fn all_zero(entries: usize) -> OperandCost {
        operand(
            profile(entries, 2, false),
            SharedComponentCounts {
                numeric: entries,
                zero: entries,
                ..counts(entries, 2)
            },
        )
    }

    /// A concrete operand, which stores no symbolic components.
    fn concrete(entries: usize) -> OperandCost {
        operand(profile(entries, 8, false), SharedComponentCounts::default())
    }

    fn pair(products: u128, output_entries: u128) -> TensorContractionPairEstimate {
        TensorContractionPairEstimate {
            estimated_products: products,
            estimated_output_entries: output_entries,
            output_dense_size: output_entries,
            max_output_entry_products: products.div_ceil(output_entries.max(1)).max(1),
            simple_tensor_penalty: 1,
            common_factor_penalty: 1,
        }
    }

    fn sharing(min_bytes: usize) -> Option<SharingCostProfile> {
        Some(SharingCostProfile {
            min_bytes,
            handle_bytes: HANDLE_BYTES,
        })
    }

    fn dag_work(
        sharing: Option<SharingCostProfile>,
        left: &OperandCost,
        right: &OperandCost,
        pair: TensorContractionPairEstimate,
    ) -> u128 {
        let definitions = estimated_definitions_created(sharing, left, right, &pair);
        ResultRankPairScore::new(2, 1, left.profile, right.profile, pair, definitions)
            .component(ScoreKey::DagWork)
    }

    #[test]
    fn dag_work_is_a_first_class_score_component() {
        assert!(MinDagWork::<()>::uses_dag_work());
        for uses_dag_work in [
            MinResultRank::<()>::uses_dag_work(),
            MinIntermediateCost::<()>::uses_dag_work(),
        ] {
            assert!(!uses_dag_work);
        }
        assert!(MinDagWork::<()>::needs_sparse_estimate());
        assert!(MinDagWork::<()>::needs_output_dense_size());
        assert!(MinDagWork::<()>::needs_capped_products());
        assert!(!MinResultRank::<()>::needs_capped_products());
        let only_dag = [ScoreKey::DagWork];
        assert!(order_uses_any(&only_dag, SPARSE_ESTIMATE_KEYS));
        assert!(order_uses_any(&only_dag, CAPPED_PRODUCT_KEYS));
        // The DAG order keeps every tie-breaker of the intermediate-cost order.
        for key in MinIntermediateCost::<()>::ORDER {
            assert!(MinDagWork::<()>::ORDER.contains(key), "{key:?}");
        }

        let left = symbolic(9, 40, 0);
        let right = symbolic(9, 40, 0);
        let estimate = pair(27, 9);
        let score = ResultRankPairScore::new(2, 1, left.profile, right.profile, estimate, 5);
        assert_eq!(score.component(ScoreKey::DagWork), 32);
        // A lower DAG work wins under the DAG-aware order although its result
        // rank is higher, which the result-rank order prefers instead.
        let low_rank = ResultRankPairScore::new(1, 1, left.profile, right.profile, pair(64, 8), 0);
        let low_work = ResultRankPairScore::new(3, 1, left.profile, right.profile, pair(16, 16), 0);
        assert!(low_work.less_by(&low_rank, MinDagWork::<()>::ORDER));
        assert!(low_rank.less_by(&low_work, MinResultRank::<()>::ORDER));
    }

    #[test]
    fn inactive_sharing_and_unshareable_operands_count_only_products() {
        let symbolic_operand = symbolic(9, 400, 0);
        let estimate = pair(27, 9);
        assert_eq!(
            dag_work(None, &symbolic_operand, &symbolic_operand, estimate),
            27
        );
        for (left, right) in [
            (concrete(9), symbolic_operand),
            (symbolic_operand, concrete(9)),
            (numeric(9), numeric(9)),
            (symbolic(9, 400, 9), symbolic_operand),
            (symbolic_operand, symbolic(9, 400, 9)),
        ] {
            assert_eq!(dag_work(sharing(0), &left, &right, estimate), 27);
        }
        assert_eq!(
            dag_work(sharing(0), &symbolic_operand, &symbolic_operand, pair(0, 1)),
            0
        );
    }

    #[test]
    fn thresholds_decide_which_products_and_sums_become_definitions() {
        let operand = symbolic(9, 40, 0);
        let estimate = pair(27, 9);
        // Every product and every three-term sum is shared.
        assert_eq!(
            estimated_definitions_created(sharing(0), &operand, &operand, &estimate),
            27 + 9
        );
        // Shared 80-byte products enter their sums as 16-byte handles, so the
        // 48-byte sums stay inline.
        assert_eq!(
            estimated_definitions_created(sharing(80), &operand, &operand, &estimate),
            27
        );
        // Products of 80 bytes stay inline, but their 240-byte sums are shared.
        assert_eq!(
            estimated_definitions_created(sharing(81), &operand, &operand, &estimate),
            9
        );
        assert_eq!(
            estimated_definitions_created(sharing(241), &operand, &operand, &estimate),
            0
        );
        assert_eq!(
            estimated_definitions_created(sharing(usize::MAX), &operand, &operand, &estimate),
            0
        );
        // Shared products enter their sums as handles.
        assert_eq!(
            estimated_definitions_created(
                sharing(3 * HANDLE_BYTES + 1),
                &symbolic(9, 400, 0),
                &operand,
                &estimate
            ),
            27
        );
        // A single product per output component is no separate sum.
        assert_eq!(
            estimated_definitions_created(sharing(0), &operand, &operand, &pair(9, 9)),
            9
        );
    }

    #[test]
    fn numeric_operands_introduce_only_sum_definitions() {
        let operand = symbolic(9, 100, 0);
        let estimate = pair(27, 9);
        for (left, right) in [(numeric(9), operand), (operand, numeric(9))] {
            assert_eq!(
                estimated_definitions_created(sharing(0), &left, &right, &estimate),
                9
            );
            assert_eq!(
                estimated_definitions_created(sharing(301), &left, &right, &estimate),
                0
            );
            assert_eq!(
                estimated_definitions_created(sharing(0), &left, &right, &pair(9, 9)),
                0
            );
        }
    }

    #[test]
    fn protected_components_scale_down_definitions() {
        let estimate = pair(16, 4);
        let free = symbolic(4, 40, 0);
        assert_eq!(
            estimated_definitions_created(sharing(0), &free, &free, &estimate),
            16 + 4
        );
        assert_eq!(
            estimated_definitions_created(sharing(0), &symbolic(4, 40, 2), &free, &estimate),
            8 + 2
        );
        assert_eq!(
            estimated_definitions_created(
                sharing(0),
                &symbolic(4, 40, 2),
                &symbolic(4, 40, 2),
                &estimate
            ),
            4 + 1
        );
    }

    #[test]
    fn definition_estimate_is_monotone_and_saturating() {
        let operand = symbolic(16, 48, 3);
        let mut previous = 0;
        for products in [0, 1, 4, 16, 64, 256, 1 << 40, u128::MAX] {
            let estimate = estimated_definitions_created(
                sharing(128),
                &operand,
                &operand,
                &pair(products, 16),
            );
            assert!(estimate >= previous, "{products}: {estimate} < {previous}");
            previous = estimate;
        }
        let mut previous = u128::MAX;
        for min_bytes in [0, 1, 64, 96, 97, 1024, usize::MAX] {
            let estimate = estimated_definitions_created(
                sharing(min_bytes),
                &operand,
                &operand,
                &pair(64, 16),
            );
            assert!(estimate <= previous, "{min_bytes}: {estimate} > {previous}");
            previous = estimate;
        }
        let huge = symbolic(usize::MAX, usize::MAX, 1);
        let estimate = pair(u128::MAX, u128::MAX);
        assert_eq!(
            dag_work(sharing(0), &huge, &huge, estimate),
            u128::MAX,
            "saturates instead of overflowing"
        );
        assert_eq!(scale_by_fraction(u128::MAX, 1, 3), u128::MAX / 3);
        assert_eq!(scale_by_fraction(u128::MAX, 3, 3), u128::MAX);
        assert_eq!(scale_by_fraction(10, 0, 3), 0);
        assert_eq!(scale_by_fraction(10, 0, 0), 10);
    }

    #[test]
    fn fraction_scaling_is_exact_and_monotone_where_products_overflow() {
        // `value * 4` overflows `u128` from `2^126` on. Since `2^128 - 1` is a
        // multiple of 5, `floor(4 * 2^126 / 5) = (2^128 - 1) / 5`.
        let boundary = 1u128 << 126;
        assert_eq!(scale_by_fraction(boundary, 4, 5), u128::MAX / 5);
        assert_eq!(scale_by_fraction(boundary - 1, 4, 5), u128::MAX / 5 - 1);
        assert_eq!(scale_by_fraction(u128::MAX, 4, 5), u128::MAX / 5 * 4);
        for (start, end) in [(boundary - 64, boundary + 64), (u128::MAX - 64, u128::MAX)] {
            let mut previous = scale_by_fraction(start, 4, 5);
            for value in start + 1..=end {
                let scaled = scale_by_fraction(value, 4, 5);
                assert!(scaled >= previous, "{value}: {scaled} < {previous}");
                assert_eq!(scaled, value / 5 * 4 + value % 5 * 4 / 5, "{value}");
                previous = scaled;
            }
        }
        // Exact for the widest fractions as well.
        let denominator = usize::MAX;
        let mut previous = 0;
        for numerator in [0, 1, denominator / 2, denominator - 2, denominator - 1] {
            let scaled = scale_by_fraction(u128::MAX, numerator, denominator);
            assert!(scaled >= previous, "{numerator}: {scaled} < {previous}");
            previous = scaled;
        }
        assert_eq!(
            scale_by_fraction(u128::MAX, denominator - 1, denominator),
            u128::MAX - u128::MAX / denominator as u128,
        );
    }

    #[test]
    fn numeric_and_zero_operands_are_recognized_from_their_counts() {
        let estimate = pair(8, 4);
        let operand_2x2 = symbolic(4, 100, 0);
        // Products of two all-zero 2x2 matrices, or with one, vanish.
        for (left, right) in [
            (all_zero(4), all_zero(4)),
            (all_zero(4), operand_2x2),
            (operand_2x2, all_zero(4)),
        ] {
            assert_eq!(
                estimated_definitions_created(sharing(0), &left, &right, &estimate),
                0
            );
        }
        // A numeric tensor whose profile is not simple, as after scaling by a
        // number, still introduces only sum definitions.
        let scaled_numeric = operand(profile(4, 8, false), numeric(4).shared);
        assert!(!scaled_numeric.profile.simple_tensor);
        assert_eq!(
            estimated_definitions_created(sharing(0), &scaled_numeric, &operand_2x2, &estimate),
            4
        );
        assert_eq!(
            estimated_definitions_created(sharing(0), &scaled_numeric, &numeric(4), &estimate),
            0
        );
        // Zero components form no products: half of them halve the products,
        // leaving one product per output component.
        let half_zero = operand(
            profile(4, 100, false),
            SharedComponentCounts {
                numeric: 2,
                zero: 2,
                ..counts(4, 100)
            },
        );
        assert_eq!(
            estimated_definitions_created(sharing(0), &operand_2x2, &operand_2x2, &estimate),
            8 + 4
        );
        assert_eq!(
            estimated_definitions_created(sharing(0), &half_zero, &operand_2x2, &estimate),
            4
        );
    }

    #[test]
    fn lazy_sum_terms_keep_their_output_components_apart() {
        // An exterior product of a two-term lazy sum of 3-vectors with a
        // 3-vector has 18 products over 9 dense components, but every term
        // pair keeps its own 9 components, so no output sums two products.
        let vector = symbolic(3, 40, 0);
        let lazy = OperandCost {
            terms: 2,
            ..symbolic(6, 40, 0)
        };
        let exterior =
            TensorContractionPairEstimate::from_profiles(lazy.profile, vector.profile, 9);
        assert_eq!(exterior.estimated_products, 18);
        assert_eq!(
            estimated_definitions_created(sharing(0), &lazy, &vector, &exterior),
            18
        );
        assert_eq!(
            estimated_definitions_created(sharing(0), &vector, &lazy, &exterior),
            18
        );
        // Summed into one tensor, the same entries would form 9 two-term sums.
        let summed = OperandCost { terms: 1, ..lazy };
        assert_eq!(
            estimated_definitions_created(sharing(0), &summed, &vector, &exterior),
            18 + 9
        );
        // Beyond the distribution limit, execution first sums the lazy sum
        // into one 3-vector, whose components become definitions, and then
        // forms one product per output component.
        let limit = max_lazy_tensor_sum_distributed_terms();
        let wide = OperandCost {
            terms: limit + 1,
            ..symbolic(3 * (limit + 1), 40, 0)
        };
        let exterior =
            TensorContractionPairEstimate::from_profiles(wide.profile, vector.profile, 9);
        assert_eq!(
            estimated_definitions_created(sharing(0), &wide, &vector, &exterior),
            9 + 3
        );
        assert_eq!(
            estimated_definitions_created(sharing(usize::MAX), &wide, &vector, &exterior),
            0
        );
    }

    fn structure(slots: &[(usize, usize)]) -> Structure {
        let rep = Euclidean {};
        OrderedStructure::new(
            slots
                .iter()
                .map(|&(dim, id)| rep.new_slot(dim, id))
                .collect(),
        )
        .into_canonical()
    }

    /// A product of the stored tensors at `indices`, in that operand order.
    fn product_of(indices: &[usize]) -> ProductContraction<DummyKey, AbstractIndex> {
        let operands = (0..)
            .zip(indices)
            .map(|(id, &index)| {
                ProductOperand::replaced(NetworkLeaf::LocalTensor(index), None, OperandId(id))
            })
            .collect::<Vec<_>>();
        ProductContraction {
            next_id: u32::try_from(operands.len()).expect("test products have few operands"),
            operands,
            pairs: None,
        }
    }

    /// The matched pair `P` selects in `product`, ignoring exterior pairs.
    fn best_matched_pair<P: PairScorePolicy>(
        product: &ProductContraction<DummyKey, AbstractIndex>,
        store: &NetworkStore<Numeric, f64>,
    ) -> Option<(usize, usize, u32)> {
        product.best_result_rank_pair_by_degree::<f64, (), _, P>(store, None, |degree| degree > 0)
    }

    #[test]
    #[cfg(target_pointer_width = "64")]
    fn exterior_output_volume_saturates_instead_of_overflowing() {
        const HUGE: usize = 1 << 40;
        // `2^80` exceeds `usize::MAX`, and `2^160` exceeds `u128::MAX`.
        assert_eq!(
            output_dense_size(&structure(&[(HUGE, 0)]), &structure(&[(HUGE, 1)]), &[], &[]),
            1 << 80
        );
        assert_eq!(
            output_dense_size(
                &structure(&[(HUGE, 0), (HUGE, 1)]),
                &structure(&[(HUGE, 2), (HUGE, 3)]),
                &[],
                &[]
            ),
            u128::MAX
        );

        // Scoring the exterior pairs of such sparse tensors neither panics
        // nor wraps around.
        let mut store = NetworkStore::<SparseTensor<f64, Structure>, f64>::default();
        let mut sparse = |slots: &[(usize, usize)]| {
            let mut tensor = SparseTensor::empty(structure(slots), 0.0);
            tensor.elements.insert(FlatIndex::from(1), 2.0);
            store.add_tensor(tensor)
        };
        let tensors = [
            sparse(&[(HUGE, 0), (HUGE, 1)]),
            sparse(&[(HUGE, 2), (HUGE, 3)]),
            sparse(&[(2, 4)]),
        ];
        let product = product_of(&tensors);
        let best =
            product.best_exterior_result_rank_pair_in_graph::<f64, (), _, MinDagWork>(&store, None);
        // The pairs with the small vector have the smaller, unsaturated volume.
        assert_eq!(best, Some((0, 2, 0)));
    }

    fn numeric_payload(slots: &[(usize, usize)], seed: f64) -> Numeric {
        let structure = structure(slots);
        let size = structure.size().unwrap();
        let data = (0..size).map(|index| seed + index as f64 / 8.0).collect();
        Numeric::from_storage_data(data, structure).unwrap()
    }

    #[test]
    fn concrete_pair_selection_is_deterministic() {
        let mut store = NetworkStore::<Numeric, f64>::default();
        let chain = [
            store.add_tensor(numeric_payload(&[(6, 0), (6, 1)], 0.5)),
            store.add_tensor(numeric_payload(&[(6, 1), (6, 2)], 1.0)),
            store.add_tensor(numeric_payload(&[(6, 2), (2, 3), (2, 4)], -0.25)),
        ];
        let vectors = [
            store.add_tensor(numeric_payload(&[(3, 5)], 1.0)),
            store.add_tensor(numeric_payload(&[(3, 5)], 2.0)),
            store.add_tensor(numeric_payload(&[(3, 6)], 3.0)),
            store.add_tensor(numeric_payload(&[(3, 6)], 4.0)),
        ];
        let best = |product: &ProductContraction<DummyKey, AbstractIndex>| {
            best_matched_pair::<MinDagWork>(product, &store)
        };
        // Concrete tensors report unit profiles and no shareable components,
        // so every pair has the same DAG work and size estimates, and the
        // lower result rank of `A B` decides, as for the result-rank order.
        let product = product_of(&chain);
        assert_eq!(best(&product), Some((0, 1, 1)));
        assert_eq!(
            best_matched_pair::<MinResultRank>(&product, &store),
            best(&product)
        );

        // Fully tied pairs keep the first pair in operand order on every call.
        for order in [[0, 1, 2, 3], [2, 3, 0, 1], [1, 0, 3, 2]] {
            let product = product_of(&order.map(|position| vectors[position]));
            for _ in 0..3 {
                assert_eq!(best(&product), Some((0, 1, 1)), "{order:?}");
            }
        }
    }

    type Structure = OrderedStructure<Euclidean>;
    type Numeric = DenseTensor<f64, Structure>;
    type NumericNet = Network<NetworkStore<Numeric, f64>, DummyKey, DummyKey>;

    fn numeric_tensor(slots: &[(usize, usize)], seed: f64) -> NumericNet {
        NumericNet::from_tensor(numeric_payload(slots, seed))
    }

    fn scalar_result<C>(mut network: NumericNet) -> f64
    where
        C: ContractionStrategy<
                NetworkStore<Numeric, f64>,
                DummyLibrary<Numeric, DummyKey>,
                DummyKey,
                DummyKey,
                AbstractIndex,
            >,
    {
        let lib = DummyLibrary::new();
        network
            .execute::<Sequential, C, _, _, _>(&lib, &ErroringLibrary::new())
            .unwrap();
        let ExecutionResult::Val(result) = network.result_tensor(&lib).unwrap() else {
            panic!("a nonempty product has a value");
        };
        assert_eq!(result.structure.order(), 0);
        result.data[0]
    }

    #[test]
    fn concrete_networks_use_the_product_count_fallback() {
        let build = || {
            numeric_tensor(&[(5, 0)], 0.5)
                * numeric_tensor(&[(5, 0), (5, 1)], 1.0)
                * numeric_tensor(&[(5, 1), (2, 2), (2, 3)], -0.25)
                * numeric_tensor(&[(2, 2)], 2.0)
                * numeric_tensor(&[(2, 3)], 1.5)
        };
        let expected = scalar_result::<MinResultRank>(build());
        let by_dag = scalar_result::<MinDagWork>(build());
        for actual in [by_dag, scalar_result::<MinIntermediateCost>(build())] {
            assert!(
                (actual - expected).abs() <= 1e-9 * expected.abs().max(1.0),
                "{actual} != {expected}"
            );
        }
        // Repeated executions contract in the same order, so even the
        // floating-point rounding agrees.
        for _ in 0..3 {
            assert_eq!(
                scalar_result::<MinDagWork>(build()).to_bits(),
                by_dag.to_bits()
            );
        }
    }
}
