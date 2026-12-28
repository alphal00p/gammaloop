//! Tensor-expression graphs and their in-place execution.
//!
//! A [`Network`] owns an expression [`NetworkGraph`] and the tensor/scalar
//! values referenced by that graph. Building a network records algebraic
//! operations; [`Network::execute`] resolves library leaves, chooses contraction
//! pairs, and rewrites the graph until the selected execution strategy stops.
//! The public API stores the rewritten graph and values, not a separately
//! reusable contraction plan.

use graph::{
    NAdd, NMul, NetworkEdge, NetworkGraph, NetworkLeaf, NetworkNode, NetworkOp, NetworkOperation,
    ScaledTensorRef,
};
use linnet::half_edge::NodeIndex;
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetLike};
use linnet::permutation::Permutation;
use profile::{Counter, Timer};
use rayon::prelude::IntoParallelIterator;
#[cfg(feature = "symbolica")]
use rayon::prelude::IntoParallelRefIterator;
use rayon::prelude::ParallelIterator;
use serde::{Deserialize, Serialize};

use library::{Library, LibraryError};

use crate::algebra::ScalarMul;
use crate::algebra::algebraic_traits::RefOne;
use crate::algebra::complex::Complex;
use crate::contraction::{Contract, Trace};
#[cfg(feature = "symbolica")]
use crate::iterators::IteratableTensor;
use crate::network::library::{
    DummyKey, FunctionLibrary, FunctionLibraryError, LibraryTensor, TensorLibraryData,
};
use crate::structure::abstract_index::AbstractIndex;
#[cfg(feature = "symbolica")]
use crate::structure::concrete_index::{ConcreteIndex, FlatIndex};
use crate::structure::permuted::ApplyPendingIndexPermutation;
// use crate::shadowing::Concretize;
#[cfg(feature = "symbolica")]
use crate::structure::StructureContract;
use crate::structure::representation::LibrarySlot;
use crate::structure::slot::{AbsInd, IsAbstractSlot};
use crate::structure::{Canonicalized, HasName, StructureError, TensorShell};
use std::borrow::Cow;
#[cfg(feature = "symbolica")]
use std::collections::HashMap;
use std::fmt::Display;
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};
use store::{
    NetworkStore, NetworkStoreAccess, NetworkStoreOverlay, TensorScalarStore,
    TensorScalarStoreMapping,
};
use thiserror::Error;
// use log::trace;

#[cfg(feature = "symbolica")]
use crate::algebra::complex::RealOrComplexRef;
use crate::contraction::ContractionError;
use crate::contraction::trace::checked_internal_contract;
use crate::structure::{CastStructure, HasStructure, ScalarTensor, TensorStructure};
use crate::tensors::complex::RealOrComplexTensor;
use crate::tensors::data::{DataTensor, DenseTensor, SparseTensor};
#[cfg(feature = "symbolica")]
use crate::tensors::parametric::{
    AtomViewOrConcrete, ConcreteOrParam, ParamOrConcrete, ParamTensor,
};
use eyre::eyre;

#[cfg(feature = "symbolica")]
use symbolica::atom::{Atom, AtomCore, AtomView};
#[cfg(feature = "symbolica")]
use symbolica::id::AliasedAtom;

#[cfg(feature = "symbolica")]
pub mod tags;
#[cfg(feature = "symbolica")]
use tags::{SPENSO_TAG, scalar_store_alias, scalar_store_alias_index};
// use eyre::Result;

use std::convert::Infallible;
use std::fmt::Debug;
use std::sync::OnceLock;

const LARGE_SUM_PROFILE_THRESHOLD: usize = 32;
const MIN_LAZY_TENSOR_SUM_TERMS: usize = 2;
#[cfg(feature = "symbolica")]
pub const MAX_EAGER_TENSOR_SUM_BYTES: usize = 16 * 1024 * 1024;
#[cfg(feature = "symbolica")]
const MIN_LAZY_FUSED_NUMERIC_CONTRACT_TERMS: usize = 8;

pub struct FastTensorSumContractTerm<T, Sc> {
    pub tensor: T,
    pub scale: Option<Sc>,
}

pub enum FastTensorSumContract<T, Sc> {
    Materialized(T),
    Terms(Vec<T>),
    ScaledTerms(Vec<FastTensorSumContractTerm<T, Sc>>),
}

impl<T, Sc> FastTensorSumContract<T, Sc> {
    #[cfg(feature = "symbolica")]
    fn map<U>(self, mut f: impl FnMut(T) -> U) -> FastTensorSumContract<U, Sc> {
        match self {
            FastTensorSumContract::Materialized(tensor) => {
                FastTensorSumContract::Materialized(f(tensor))
            }
            FastTensorSumContract::Terms(terms) => {
                FastTensorSumContract::Terms(terms.into_iter().map(f).collect())
            }
            FastTensorSumContract::ScaledTerms(terms) => FastTensorSumContract::ScaledTerms(
                terms
                    .into_iter()
                    .map(|term| FastTensorSumContractTerm {
                        tensor: f(term.tensor),
                        scale: term.scale,
                    })
                    .collect(),
            ),
        }
    }
}

pub trait FastTensorSum: Sized {
    fn fast_tensor_sum(_terms: &[&Self], _sum_start: Option<std::time::Instant>) -> Option<Self> {
        None
    }

    /// Reports whether every stored component belongs to an exact distributive
    /// domain where adding lazy-sum terms before an exterior product preserves
    /// exceptional arithmetic (`0 * ∞`, finite fields, non-finite floats).
    fn is_exact_distributive(&self) -> bool {
        false
    }

    /// Reports whether this tensor uses sparse storage with implicit zeros.
    fn is_sparse_storage(&self) -> bool {
        false
    }

    /// Reports whether this tensor's entries are proven to be exact-distributive
    /// and safe to reassociate across disconnected exterior products alongside
    /// sparse factors without differing from eager execution.
    fn is_factorizable_without_eager_fallback(&self) -> bool {
        false
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct TensorContractionProfile {
    pub entries: usize,
    pub total_terms: usize,
    pub max_terms: usize,
    pub total_bytes: usize,
    pub max_bytes: usize,
    pub common_factor_count: usize,
    pub simple_tensor: bool,
}

impl Default for TensorContractionProfile {
    fn default() -> Self {
        Self::unit()
    }
}

impl TensorContractionProfile {
    pub fn unit() -> Self {
        Self {
            entries: 1,
            total_terms: 1,
            max_terms: 1,
            total_bytes: 1,
            max_bytes: 1,
            common_factor_count: 0,
            simple_tensor: false,
        }
    }

    #[cfg(feature = "symbolica")]
    fn from_param_tensor<S>(tensor: &ParamTensor<S>) -> Self
    where
        S: TensorStructure + Clone,
    {
        let mut profile = Self {
            entries: tensor.tensor.actual_size().max(1),
            total_terms: 0,
            max_terms: 0,
            total_bytes: 0,
            max_bytes: 0,
            common_factor_count: 0,
            simple_tensor: false,
        };
        let mut nonzero_entries = 0usize;
        let mut numeric_entries = 0usize;

        let mut observe = |profile: &mut Self, atom: AtomView<'_>| {
            if !atom.is_zero() {
                nonzero_entries += 1;
                if matches!(atom, AtomView::Num(_)) {
                    numeric_entries += 1;
                }
            }
            let terms = atom.nterms();
            let bytes = atom.get_byte_size();
            profile.total_terms += terms;
            profile.max_terms = profile.max_terms.max(terms);
            profile.total_bytes += bytes;
            profile.max_bytes = profile.max_bytes.max(bytes);
        };

        match &tensor.tensor {
            DataTensor::Dense(dense) => {
                for atom in &dense.data {
                    observe(&mut profile, atom.as_view());
                }
            }
            DataTensor::Sparse(sparse) => {
                for atom in sparse.elements.values() {
                    observe(&mut profile, atom.as_view());
                }
                profile.common_factor_count = common_sparse_atom_factors(sparse).len();
            }
        }

        profile.total_terms = profile.total_terms.max(1);
        profile.max_terms = profile.max_terms.max(1);
        profile.total_bytes = profile.total_bytes.max(1);
        profile.max_bytes = profile.max_bytes.max(1);
        profile.simple_tensor = nonzero_entries > 0 && nonzero_entries == numeric_entries;
        profile
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct TensorContractionPairEstimate {
    /// Nonzero entry products sharing their contracted coordinates, before
    /// symbolic cancellation. The profile fallback is a conservative Cartesian
    /// estimate; sparse support can supply its exact join cardinality.
    pub estimated_products: u128,
    pub estimated_output_entries: u128,
    pub output_dense_size: u128,
    pub max_output_entry_products: u128,
    pub simple_tensor_penalty: u128,
    pub common_factor_penalty: u128,
}

impl TensorContractionPairEstimate {
    pub fn from_profiles(
        left: TensorContractionProfile,
        right: TensorContractionProfile,
        output_dense_size: u128,
    ) -> Self {
        let entry_work = (left.entries.max(1) as u128).saturating_mul(right.entries.max(1) as u128);
        let output_dense_size = output_dense_size.max(1);
        let estimated_output_entries = output_dense_size.min(entry_work).max(1);
        Self {
            estimated_products: entry_work,
            estimated_output_entries,
            output_dense_size,
            max_output_entry_products: div_ceil_u128(entry_work, estimated_output_entries).max(1),
            simple_tensor_penalty: u128::from(!(left.simple_tensor || right.simple_tensor)),
            common_factor_penalty: u128::from(
                left.common_factor_count == 0 && right.common_factor_count == 0,
            ),
        }
    }
}

fn div_ceil_u128(numerator: u128, denominator: u128) -> u128 {
    if denominator == 0 {
        return numerator;
    }
    numerator.div_ceil(denominator)
}

pub trait FastTensorSumContractible<Sc>: Sized {
    fn fast_tensor_sum_contract<CStrat>(
        _terms: &[&Self],
        _other: &Self,
        _terms_on_left: bool,
    ) -> Option<Result<FastTensorSumContract<Self, Sc>, ContractionError>> {
        None
    }

    fn contraction_profile(&self) -> TensorContractionProfile {
        TensorContractionProfile::unit()
    }

    /// Reports whether multiplying by `scalar` is proven to be exact-distributive
    /// and safe to keep factored across disconnected exterior products alongside
    /// sparse factors.
    fn scalar_is_factorizable(_scalar: &Sc) -> bool {
        false
    }

    #[allow(clippy::too_many_arguments)]
    fn contraction_pair_estimate(
        &self,
        _other: &Self,
        _right_to_left_match_permutation: &Permutation,
        _left_matches: &[bool],
        _right_matches: &[bool],
        left_profile: TensorContractionProfile,
        right_profile: TensorContractionProfile,
        output_dense_size: u128,
        _exact_join_limit: usize,
    ) -> TensorContractionPairEstimate {
        TensorContractionPairEstimate::from_profiles(left_profile, right_profile, output_dense_size)
    }
}

pub trait TensorCommonFactor<Sc>: Sized {
    fn split_common_factor(&self) -> Option<(Self, Sc)> {
        None
    }
}

impl<T, S> FastTensorSum for DenseTensor<T, S> {}
impl<T, S, Sc> FastTensorSumContractible<Sc> for DenseTensor<T, S> {}
impl<T, S, Sc> TensorCommonFactor<Sc> for DenseTensor<T, S> {}
impl<T, S> FastTensorSum for SparseTensor<T, S> {
    fn is_sparse_storage(&self) -> bool {
        true
    }
}
impl<T, S, Sc> FastTensorSumContractible<Sc> for SparseTensor<T, S> {}
impl<T, S, Sc> TensorCommonFactor<Sc> for SparseTensor<T, S> {}
impl<T, S> FastTensorSum for DataTensor<T, S> {
    fn is_sparse_storage(&self) -> bool {
        matches!(self, DataTensor::Sparse(_))
    }
}
impl<T, S, Sc> FastTensorSumContractible<Sc> for DataTensor<T, S> {}
impl<T, S, Sc> TensorCommonFactor<Sc> for DataTensor<T, S> {}
impl<T, S: TensorStructure> FastTensorSum for RealOrComplexTensor<T, S> {
    fn is_sparse_storage(&self) -> bool {
        matches!(
            self,
            RealOrComplexTensor::Real(DataTensor::Sparse(_))
                | RealOrComplexTensor::Complex(DataTensor::Sparse(_))
        )
    }
}
impl<T, S: TensorStructure, Sc> FastTensorSumContractible<Sc> for RealOrComplexTensor<T, S> {}
impl<T, S: TensorStructure, Sc> TensorCommonFactor<Sc> for RealOrComplexTensor<T, S> {}
impl<S> FastTensorSum for TensorShell<S> {}
impl<S, Sc> FastTensorSumContractible<Sc> for TensorShell<S> {}
impl<S, Sc> TensorCommonFactor<Sc> for TensorShell<S> {}

#[cfg(feature = "symbolica")]
impl<S> FastTensorSum for ParamTensor<S>
where
    S: TensorStructure + Clone + Sync,
{
    fn is_exact_distributive(&self) -> bool {
        ParamTensor::is_exact_distributive(self)
    }

    fn is_sparse_storage(&self) -> bool {
        matches!(self.tensor, DataTensor::Sparse(_))
    }

    fn is_factorizable_without_eager_fallback(&self) -> bool {
        ParamTensor::is_exact_distributive(self)
    }

    fn fast_tensor_sum(terms: &[&Self], sum_start: Option<std::time::Instant>) -> Option<Self> {
        if terms.len() < 2 {
            return None;
        }

        let first = *terms.first()?;
        let structure = first.tensor.structure().clone();
        let log_fast_sum = profile::verbose() || sum_start.is_some();
        let collect_workload =
            log_fast_sum || crate::symbolic_parallelism::SymbolicParallelism::adapts_to_workload();
        let mut entries = HashMap::<FlatIndex, Vec<AtomView<'_>>>::new();
        let mut input_entries = 0usize;

        for term in terms {
            let DataTensor::Sparse(sparse) = &term.tensor else {
                return None;
            };
            if !sparse.zero.as_view().is_zero() {
                return None;
            }

            input_entries += sparse.elements.len();
            for (index, atom) in &sparse.elements {
                if !atom.as_view().is_zero() {
                    entries.entry(*index).or_default().push(atom.as_view());
                }
            }
        }

        // Forced modes keep the original grouping hot path. Licensed Auto and
        // explicit profiling pay for the workload scan used by the selector.
        let workload = collect_workload.then(|| FastTensorSumWorkload::from_entries(&entries));

        let fast_start = log_fast_sum.then(std::time::Instant::now);
        if log_fast_sum && let Some(sum_start) = sum_start {
            let workload = workload
                .as_ref()
                .expect("profiling enables fast-sum workload collection");
            eprintln!(
                "spenso_profile execute.fast_tensor_sum_start terms={} input_entries={} grouped_entries={} atom_entries={} symbolic_terms={} symbolic_bytes={} max_group_terms={} max_group_bytes={} elapsed_ms={:.3}",
                terms.len(),
                input_entries,
                entries.len(),
                workload.shape.entries,
                workload.shape.total_terms,
                workload.shape.total_bytes,
                workload.max_group_terms,
                workload.max_group_bytes,
                sum_start.elapsed().as_secs_f64() * 1000.0,
            );
        }

        let entries = entries.into_iter().collect::<Vec<_>>();
        let merge_entry = |(index, atoms): (FlatIndex, Vec<AtomView<'_>>)| {
            let atom = match atoms.len() {
                0 => Atom::Zero,
                1 => atoms
                    .into_iter()
                    .next()
                    .expect("single atom exists")
                    .to_owned(),
                _ => Atom::sum(&atoms),
            };
            (!atom.as_view().is_zero()).then_some((index, atom))
        };
        let use_rayon = crate::symbolic_parallelism::SymbolicParallelism::rayon_enabled_for(|| {
            workload.as_ref().is_some_and(|workload| {
                workload.meets_parallel_shape_floor()
                    && workload.parallel_is_profitable_for(rayon::current_num_threads())
            })
        });
        let merged = if use_rayon {
            entries
                .into_par_iter()
                .filter_map(merge_entry)
                .collect::<Vec<_>>()
        } else {
            entries
                .into_iter()
                .filter_map(merge_entry)
                .collect::<Vec<_>>()
        };

        let mut elements = HashMap::with_capacity(merged.len());
        for (index, atom) in merged {
            elements.insert(index, atom);
        }

        if let Some(start) = fast_start {
            let workload = workload
                .as_ref()
                .expect("profiling enables fast-sum workload collection");
            eprintln!(
                "spenso_profile execute.fast_tensor_sum_done terms={} input_entries={} output_entries={} atom_entries={} symbolic_terms={} symbolic_bytes={} max_group_terms={} max_group_bytes={} rayon={} elapsed_ms={:.3}",
                terms.len(),
                input_entries,
                elements.len(),
                workload.shape.entries,
                workload.shape.total_terms,
                workload.shape.total_bytes,
                workload.max_group_terms,
                workload.max_group_bytes,
                use_rayon,
                start.elapsed().as_secs_f64() * 1000.0,
            );
        }

        Some(ParamTensor::composite(DataTensor::Sparse(SparseTensor {
            elements,
            zero: Atom::Zero,
            structure,
        })))
    }
}

#[cfg(feature = "symbolica")]
#[derive(Default)]
struct FastTensorSumWorkload {
    shape: AtomSumShapeStats,
    max_group_terms: usize,
    max_group_bytes: usize,
}

#[cfg(feature = "symbolica")]
impl FastTensorSumWorkload {
    // These conservative floors select only shapes that showed a clear win in
    // the fast sparse-sum benchmark. In particular, a large number of trivial
    // atoms is not enough to pay Rayon's scheduling cost.
    const MIN_TOTAL_TERMS: usize = 256;
    const MIN_TOTAL_BYTES: usize = 16 * 1024;
    const MIN_GROUPS: usize = 4;
    const MIN_ATOMS_PER_GROUP: usize = 2;
    const MIN_TERMS_PER_GROUP: usize = 96;
    const MIN_BYTES_PER_GROUP: usize = 4 * 1024;
    const MIN_TERMS_PER_LANE: usize = 64;
    const MIN_BYTES_PER_LANE: usize = 2 * 1024;

    fn from_entries(entries: &HashMap<FlatIndex, Vec<AtomView<'_>>>) -> Self {
        let mut workload = Self::default();
        workload.shape.logical_entries = entries.len();
        for atoms in entries.values() {
            let mut group_terms = 0usize;
            let mut group_bytes = 0usize;
            for atom in atoms {
                let (terms, bytes) = workload.shape.observe_atom(*atom, true);
                group_terms += terms;
                group_bytes += bytes;
            }
            workload.max_group_terms = workload.max_group_terms.max(group_terms);
            workload.max_group_bytes = workload.max_group_bytes.max(group_bytes);
        }
        workload
    }

    fn meets_parallel_shape_floor(&self) -> bool {
        let groups = self.shape.logical_entries;
        self.shape.total_terms >= Self::MIN_TOTAL_TERMS
            && self.shape.total_bytes >= Self::MIN_TOTAL_BYTES
            && groups >= Self::MIN_GROUPS
            && self.shape.entries >= groups.saturating_mul(Self::MIN_ATOMS_PER_GROUP)
            && self.shape.total_terms >= groups.saturating_mul(Self::MIN_TERMS_PER_GROUP)
            && self.shape.total_bytes >= groups.saturating_mul(Self::MIN_BYTES_PER_GROUP)
            && self.max_group_terms.saturating_mul(groups)
                <= self.shape.total_terms.saturating_mul(2)
            && self.max_group_bytes.saturating_mul(groups)
                <= self.shape.total_bytes.saturating_mul(2)
    }

    fn parallel_is_profitable_for(&self, lanes: usize) -> bool {
        let lanes = lanes.max(1);
        lanes >= 2
            && self.shape.total_terms >= lanes.saturating_mul(Self::MIN_TERMS_PER_LANE)
            && self.shape.total_bytes >= lanes.saturating_mul(Self::MIN_BYTES_PER_LANE)
    }
}

#[cfg(feature = "symbolica")]
impl<S> FastTensorSumContractible<Atom> for ParamTensor<S>
where
    S: TensorStructure + Clone + Send + Sync + StructureContract,
    S::Slot: Send + Sync,
{
    fn contraction_profile(&self) -> TensorContractionProfile {
        TensorContractionProfile::from_param_tensor(self)
    }

    fn scalar_is_factorizable(scalar: &Atom) -> bool {
        ParamTensor::<S>::is_exact_distributive_atom(scalar)
    }

    fn contraction_pair_estimate(
        &self,
        other: &Self,
        right_to_left_match_permutation: &Permutation,
        left_matches: &[bool],
        right_matches: &[bool],
        left_profile: TensorContractionProfile,
        right_profile: TensorContractionProfile,
        output_dense_size: u128,
        exact_join_limit: usize,
    ) -> TensorContractionPairEstimate {
        sparse_atom_pair_estimate(
            self,
            other,
            right_to_left_match_permutation,
            left_matches,
            right_matches,
            left_profile,
            right_profile,
            output_dense_size,
            exact_join_limit,
        )
    }

    fn fast_tensor_sum_contract<CStrat>(
        terms: &[&Self],
        other: &Self,
        terms_on_left: bool,
    ) -> Option<Result<FastTensorSumContract<Self, Atom>, ContractionError>> {
        fused_numeric_tensor_sum_contract(terms, other, terms_on_left)
    }
}

#[cfg(feature = "symbolica")]
impl<S> TensorCommonFactor<Atom> for ParamTensor<S>
where
    S: TensorStructure + Clone,
{
    fn split_common_factor(&self) -> Option<(Self, Atom)> {
        let DataTensor::Sparse(sparse) = &self.tensor else {
            return None;
        };
        if !sparse.zero.as_view().is_zero() {
            return None;
        }

        let common_factors = common_sparse_atom_factors(sparse);
        if common_factors.is_empty() {
            return None;
        }

        let factor = atom_product(common_factors.iter().cloned());
        if factor == Atom::num(1) {
            return None;
        }

        let elements = sparse
            .elements
            .iter()
            .filter_map(|(index, atom)| {
                let reduced = atom_without_factors(atom.as_view(), &common_factors);
                (!reduced.as_view().is_zero()).then_some((*index, reduced))
            })
            .collect::<HashMap<_, _>>();

        Some((
            ParamTensor::composite(DataTensor::Sparse(SparseTensor {
                elements,
                zero: Atom::Zero,
                structure: sparse.structure.clone(),
            })),
            factor,
        ))
    }
}

#[cfg(feature = "symbolica")]
#[allow(clippy::too_many_arguments)]
fn sparse_atom_pair_estimate<S>(
    left: &ParamTensor<S>,
    right: &ParamTensor<S>,
    right_to_left_match_permutation: &Permutation,
    left_matches: &[bool],
    right_matches: &[bool],
    left_profile: TensorContractionProfile,
    right_profile: TensorContractionProfile,
    output_dense_size: u128,
    exact_join_limit: usize,
) -> TensorContractionPairEstimate
where
    S: TensorStructure + Clone,
{
    let fallback = TensorContractionPairEstimate::from_profiles(
        left_profile,
        right_profile,
        output_dense_size,
    );

    let DataTensor::Sparse(left_sparse) = &left.tensor else {
        return fallback;
    };
    let DataTensor::Sparse(right_sparse) = &right.tensor else {
        return fallback;
    };
    if !left_sparse.zero.as_view().is_zero() || !right_sparse.zero.as_view().is_zero() {
        return fallback;
    }

    // match_indices sorts the right matched coordinates into the left order.
    let left_groups = sparse_free_keys_by_match(left_sparse, left_matches, None);
    let right_groups = sparse_free_keys_by_match(
        right_sparse,
        right_matches,
        Some(right_to_left_match_permutation),
    );
    if left_groups.is_empty() || right_groups.is_empty() {
        return TensorContractionPairEstimate {
            estimated_products: 0,
            estimated_output_entries: 1,
            output_dense_size: output_dense_size.max(1),
            max_output_entry_products: 1,
            simple_tensor_penalty: u128::from(
                !(left_profile.simple_tensor || right_profile.simple_tensor),
            ),
            common_factor_penalty: u128::from(
                left_profile.common_factor_count == 0 && right_profile.common_factor_count == 0,
            ),
        };
    }

    let mut join_cardinality = 0u128;
    let mut max_key_products = 0u128;
    let mut exact_combinations = 0usize;
    for (key, left_free_keys) in &left_groups {
        let Some(right_free_keys) = right_groups.get(key) else {
            continue;
        };
        let key_products =
            (left_free_keys.len() as u128).saturating_mul(right_free_keys.len() as u128);
        join_cardinality = join_cardinality.saturating_add(key_products);
        max_key_products = max_key_products.max(key_products);
        exact_combinations = exact_combinations
            .saturating_add(left_free_keys.len().saturating_mul(right_free_keys.len()));
    }

    if join_cardinality == 0 {
        return TensorContractionPairEstimate {
            estimated_products: 0,
            estimated_output_entries: 1,
            output_dense_size: output_dense_size.max(1),
            max_output_entry_products: 1,
            simple_tensor_penalty: u128::from(
                !(left_profile.simple_tensor || right_profile.simple_tensor),
            ),
            common_factor_penalty: u128::from(
                left_profile.common_factor_count == 0 && right_profile.common_factor_count == 0,
            ),
        };
    }

    let output_dense_size = output_dense_size.max(1);
    let (estimated_output_entries, max_output_entry_products) = if exact_combinations
        <= exact_join_limit
    {
        // Both groups stay immutable, so count coordinate contents without copying their vectors.
        let mut output_counts = HashMap::<(&[ConcreteIndex], &[ConcreteIndex]), u128>::new();
        for (key, left_free_keys) in &left_groups {
            let Some(right_free_keys) = right_groups.get(key) else {
                continue;
            };
            for left_key in left_free_keys {
                for right_key in right_free_keys {
                    *output_counts
                        .entry((left_key.as_slice(), right_key.as_slice()))
                        .or_default() += 1;
                }
            }
        }
        let estimated_output_entries = (output_counts.len() as u128).clamp(1, output_dense_size);
        let max_output_entry_products = output_counts.values().copied().max().unwrap_or(1);
        (estimated_output_entries, max_output_entry_products)
    } else {
        let estimated_output_entries = output_dense_size.min(join_cardinality).max(1);
        let max_output_entry_products = max_key_products
            .max(div_ceil_u128(join_cardinality, estimated_output_entries))
            .max(1);
        (estimated_output_entries, max_output_entry_products)
    };

    TensorContractionPairEstimate {
        estimated_products: join_cardinality,
        estimated_output_entries,
        output_dense_size,
        max_output_entry_products,
        simple_tensor_penalty: u128::from(
            !(left_profile.simple_tensor || right_profile.simple_tensor),
        ),
        common_factor_penalty: u128::from(
            left_profile.common_factor_count == 0 && right_profile.common_factor_count == 0,
        ),
    }
}

#[cfg(feature = "symbolica")]
fn sparse_free_keys_by_match<S>(
    sparse: &SparseTensor<Atom, S>,
    matches: &[bool],
    matched_key_permutation: Option<&Permutation>,
) -> HashMap<Vec<ConcreteIndex>, Vec<Vec<ConcreteIndex>>>
where
    S: TensorStructure,
{
    let mut groups = HashMap::<Vec<ConcreteIndex>, Vec<Vec<ConcreteIndex>>>::new();
    for (expanded, atom) in sparse.iter_expanded() {
        if atom.as_view().is_zero() {
            continue;
        }
        let mut matched_key = Vec::new();
        let mut free_key = Vec::new();
        for (axis, index) in expanded.indices.iter().copied().enumerate() {
            if matches.get(axis).copied().unwrap_or(false) {
                matched_key.push(index);
            } else {
                free_key.push(index);
            }
        }
        let matched_key = matched_key_permutation
            .map(|permutation| permutation.apply_slice(&matched_key))
            .unwrap_or(matched_key);
        groups.entry(matched_key).or_default().push(free_key);
    }
    groups
}

#[cfg(feature = "symbolica")]
impl<C, S> FastTensorSum for ParamOrConcrete<C, S>
where
    S: TensorStructure + Clone + Sync,
{
    fn is_exact_distributive(&self) -> bool {
        match self {
            ParamOrConcrete::Param(param) => param.is_exact_distributive(),
            ParamOrConcrete::Concrete(_) => false,
        }
    }

    fn is_sparse_storage(&self) -> bool {
        match self {
            ParamOrConcrete::Param(param) => param.is_sparse_storage(),
            ParamOrConcrete::Concrete(_) => true,
        }
    }

    fn is_factorizable_without_eager_fallback(&self) -> bool {
        match self {
            ParamOrConcrete::Param(param) => param.is_exact_distributive(),
            ParamOrConcrete::Concrete(_) => false,
        }
    }

    fn fast_tensor_sum(terms: &[&Self], sum_start: Option<std::time::Instant>) -> Option<Self> {
        let param_terms = terms
            .iter()
            .map(|term| match term {
                ParamOrConcrete::Param(param) => Some(param),
                ParamOrConcrete::Concrete(_) => None,
            })
            .collect::<Option<Vec<_>>>()?;

        <ParamTensor<S> as FastTensorSum>::fast_tensor_sum(&param_terms, sum_start)
            .map(ParamOrConcrete::Param)
    }
}

#[cfg(feature = "symbolica")]
impl<C, S> FastTensorSumContractible<Atom> for ParamOrConcrete<C, S>
where
    S: TensorStructure + Clone + Send + Sync + StructureContract,
    S::Slot: Send + Sync,
{
    fn contraction_profile(&self) -> TensorContractionProfile {
        match self {
            ParamOrConcrete::Param(param) => TensorContractionProfile::from_param_tensor(param),
            ParamOrConcrete::Concrete(_) => TensorContractionProfile::unit(),
        }
    }

    fn scalar_is_factorizable(scalar: &Atom) -> bool {
        ParamTensor::<S>::is_exact_distributive_atom(scalar)
    }

    fn contraction_pair_estimate(
        &self,
        other: &Self,
        right_to_left_match_permutation: &Permutation,
        left_matches: &[bool],
        right_matches: &[bool],
        left_profile: TensorContractionProfile,
        right_profile: TensorContractionProfile,
        output_dense_size: u128,
        exact_join_limit: usize,
    ) -> TensorContractionPairEstimate {
        match (self, other) {
            (ParamOrConcrete::Param(left), ParamOrConcrete::Param(right)) => {
                sparse_atom_pair_estimate(
                    left,
                    right,
                    right_to_left_match_permutation,
                    left_matches,
                    right_matches,
                    left_profile,
                    right_profile,
                    output_dense_size,
                    exact_join_limit,
                )
            }
            _ => TensorContractionPairEstimate::from_profiles(
                left_profile,
                right_profile,
                output_dense_size,
            ),
        }
    }

    fn fast_tensor_sum_contract<CStrat>(
        terms: &[&Self],
        other: &Self,
        terms_on_left: bool,
    ) -> Option<Result<FastTensorSumContract<Self, Atom>, ContractionError>> {
        let param_terms = terms
            .iter()
            .map(|term| match term {
                ParamOrConcrete::Param(param) => Some(param),
                ParamOrConcrete::Concrete(_) => None,
            })
            .collect::<Option<Vec<_>>>()?;
        let ParamOrConcrete::Param(other) = other else {
            return None;
        };

        <ParamTensor<S> as FastTensorSumContractible<Atom>>::fast_tensor_sum_contract::<CStrat>(
            &param_terms,
            other,
            terms_on_left,
        )
        .map(|result| result.map(|contract| contract.map(ParamOrConcrete::Param)))
    }
}

#[cfg(feature = "symbolica")]
impl<C, S, CSc> FastTensorSumContractible<ConcreteOrParam<CSc>> for ParamOrConcrete<C, S>
where
    S: TensorStructure + Clone + Send + Sync + StructureContract,
    S::Slot: Send + Sync,
{
    fn contraction_profile(&self) -> TensorContractionProfile {
        match self {
            ParamOrConcrete::Param(param) => TensorContractionProfile::from_param_tensor(param),
            ParamOrConcrete::Concrete(_) => TensorContractionProfile::unit(),
        }
    }

    fn scalar_is_factorizable(scalar: &ConcreteOrParam<CSc>) -> bool {
        match scalar {
            ConcreteOrParam::Param(atom) => ParamTensor::<S>::is_exact_distributive_atom(atom),
            ConcreteOrParam::Concrete(_) => false,
        }
    }

    fn fast_tensor_sum_contract<CStrat>(
        terms: &[&Self],
        other: &Self,
        terms_on_left: bool,
    ) -> Option<Result<FastTensorSumContract<Self, ConcreteOrParam<CSc>>, ContractionError>> {
        let param_terms = terms
            .iter()
            .map(|term| match term {
                ParamOrConcrete::Param(param) => Some(param),
                ParamOrConcrete::Concrete(_) => None,
            })
            .collect::<Option<Vec<_>>>()?;
        let ParamOrConcrete::Param(other) = other else {
            return None;
        };

        <ParamTensor<S> as FastTensorSumContractible<Atom>>::fast_tensor_sum_contract::<CStrat>(
            &param_terms,
            other,
            terms_on_left,
        )
        .map(|result| {
            result.map(|contract| match contract {
                FastTensorSumContract::Materialized(tensor) => {
                    FastTensorSumContract::Materialized(ParamOrConcrete::Param(tensor))
                }
                FastTensorSumContract::Terms(terms) => FastTensorSumContract::Terms(
                    terms.into_iter().map(ParamOrConcrete::Param).collect(),
                ),
                FastTensorSumContract::ScaledTerms(terms) => FastTensorSumContract::ScaledTerms(
                    terms
                        .into_iter()
                        .map(|term| FastTensorSumContractTerm {
                            tensor: ParamOrConcrete::Param(term.tensor),
                            scale: term.scale.map(ConcreteOrParam::Param),
                        })
                        .collect(),
                ),
            })
        })
    }
}

#[cfg(feature = "symbolica")]
impl<C, S> TensorCommonFactor<Atom> for ParamOrConcrete<C, S>
where
    S: TensorStructure + Clone,
{
    fn split_common_factor(&self) -> Option<(Self, Atom)> {
        match self {
            ParamOrConcrete::Param(param) => param
                .split_common_factor()
                .map(|(tensor, factor)| (ParamOrConcrete::Param(tensor), factor)),
            ParamOrConcrete::Concrete(_) => None,
        }
    }
}

#[cfg(feature = "symbolica")]
impl<C, S, CSc> TensorCommonFactor<ConcreteOrParam<CSc>> for ParamOrConcrete<C, S>
where
    S: TensorStructure + Clone,
{
    fn split_common_factor(&self) -> Option<(Self, ConcreteOrParam<CSc>)> {
        match self {
            ParamOrConcrete::Param(param) => param.split_common_factor().map(|(tensor, factor)| {
                (
                    ParamOrConcrete::Param(tensor),
                    ConcreteOrParam::Param(factor),
                )
            }),
            ParamOrConcrete::Concrete(_) => None,
        }
    }
}

#[cfg(feature = "symbolica")]
struct NumericContractEntry {
    index: Vec<ConcreteIndex>,
    coefficient: Atom,
    coefficient_class: usize,
    left_metric_negative: bool,
}

#[cfg(feature = "symbolica")]
struct FusedNumericContractPlan<S>
where
    S: TensorStructure,
{
    terms_on_left: bool,
    result_structure: S,
    sum_structure: S,
    numeric_entries: Vec<NumericContractEntry>,
    coefficient_classes: Vec<Atom>,
    numeric_by_key: HashMap<Vec<ConcreteIndex>, Vec<usize>>,
    sum_match_axes: Vec<usize>,
    left_slots: Vec<S::Slot>,
    right_slots: Vec<S::Slot>,
    left_match_flags: Vec<bool>,
    right_match_flags: Vec<bool>,
}

#[cfg(feature = "symbolica")]
fn fused_numeric_tensor_sum_contract<S>(
    terms: &[&ParamTensor<S>],
    numeric: &ParamTensor<S>,
    terms_on_left: bool,
) -> Option<Result<FastTensorSumContract<ParamTensor<S>, Atom>, ContractionError>>
where
    S: TensorStructure + Clone + Send + Sync + StructureContract,
    S::Slot: Send + Sync,
{
    if terms.is_empty() {
        return None;
    }

    let first = *terms.first()?;
    let DataTensor::Sparse(first_sparse) = &first.tensor else {
        return None;
    };
    if !first_sparse.zero.as_view().is_zero() {
        return None;
    }
    let DataTensor::Sparse(numeric_sparse) = &numeric.tensor else {
        return None;
    };
    if !numeric_sparse.zero.as_view().is_zero()
        || !numeric_sparse
            .elements
            .values()
            .all(|atom| matches!(atom.as_view(), AtomView::Num(_)))
    {
        return None;
    }

    let sum_structure = first_sparse.structure.clone();
    let sum_slots = sum_structure.external_structure();
    if terms
        .iter()
        .any(|term| term.tensor.structure().external_structure() != sum_slots)
    {
        return None;
    }

    let numeric_structure = numeric_sparse.structure.clone();
    let (left_structure, right_structure) = if terms_on_left {
        (&sum_structure, &numeric_structure)
    } else {
        (&numeric_structure, &sum_structure)
    };
    if let Ok((_, left_matches, _, _)) = left_structure.merge(right_structure)
        && left_matches.n_included() == 0
    {
        return None;
    }

    Some((|| {
        let plan = FusedNumericContractPlan::new(
            first_sparse.structure.clone(),
            numeric_sparse,
            terms_on_left,
        )?;

        if terms.len() == 1 {
            plan.contract_term(terms[0])
                .map(|term| FastTensorSumContract::ScaledTerms(vec![term]))
        } else if terms.len() >= MIN_LAZY_FUSED_NUMERIC_CONTRACT_TERMS {
            let start = profile::enabled().then(std::time::Instant::now);
            let contract_term = |term: &&ParamTensor<_>| plan.contract_term(term);
            let contracted_terms = if crate::symbolic_parallelism::symbolica_rayon_enabled() {
                terms
                    .par_iter()
                    .map(contract_term)
                    .collect::<Result<Vec<_>, _>>()?
            } else {
                terms
                    .iter()
                    .map(contract_term)
                    .collect::<Result<Vec<_>, _>>()?
            };
            if let Some(start) = start {
                let output_entries = contracted_terms
                    .iter()
                    .map(|term| term.tensor.tensor.actual_size())
                    .sum::<usize>();
                let scaled_terms = contracted_terms
                    .iter()
                    .filter(|term| term.scale.is_some())
                    .count();
                eprintln!(
                    "spenso_profile product.fused_numeric_tensor_sum_lazy_contract terms={} numeric_entries={} output_terms={} scaled_terms={} output_entries={} elapsed_ms={:.3}",
                    terms.len(),
                    plan.numeric_entries.len(),
                    contracted_terms.len(),
                    scaled_terms,
                    output_entries,
                    start.elapsed().as_secs_f64() * 1000.0,
                );
            }
            Ok(FastTensorSumContract::ScaledTerms(contracted_terms))
        } else {
            fused_numeric_tensor_sum_contract_impl(terms, plan)
                .map(FastTensorSumContract::Materialized)
        }
    })())
}

#[cfg(feature = "symbolica")]
fn fused_numeric_tensor_sum_contract_impl<S>(
    terms: &[&ParamTensor<S>],
    plan: FusedNumericContractPlan<S>,
) -> Result<ParamTensor<S>, ContractionError>
where
    S: TensorStructure + Clone + Send + Sync + StructureContract,
    S::Slot: Send + Sync,
{
    let mut groups = HashMap::<(FlatIndex, usize, bool), Vec<AtomView<'_>>>::new();

    for term in terms {
        let DataTensor::Sparse(sum_sparse) = &term.tensor else {
            return Err(eyre!("fused tensor sum term is not sparse").into());
        };
        plan.collect_borrowed_groups(sum_sparse, &mut groups)?;
    }

    if profile::enabled() {
        eprintln!(
            "spenso_profile product.fused_numeric_tensor_sum_contract terms={} numeric_entries={} coefficient_classes={} groups={}",
            terms.len(),
            plan.numeric_entries.len(),
            plan.coefficient_classes.len(),
            groups.len(),
        );
    }

    plan.finish_groups(groups)
}

#[cfg(feature = "symbolica")]
impl<S> FusedNumericContractPlan<S>
where
    S: TensorStructure + Clone + Send + Sync + StructureContract,
    S::Slot: Send + Sync,
{
    fn new(
        sum_structure: S,
        numeric: &SparseTensor<Atom, S>,
        terms_on_left: bool,
    ) -> Result<Self, ContractionError> {
        let numeric_structure = numeric.structure.clone();
        let (left_structure, right_structure) = if terms_on_left {
            (&sum_structure, &numeric_structure)
        } else {
            (&numeric_structure, &sum_structure)
        };
        let (result_structure, left_matches, right_matches, _) =
            left_structure.merge(right_structure)?;
        if left_matches.n_included() == 0 {
            return Err(
                eyre!("fused tensor sum contract requires at least one shared slot").into(),
            );
        }

        let left_match_axes = left_matches
            .included_iter()
            .map(|axis| axis.0)
            .collect::<Vec<_>>();
        let right_match_axes = right_matches
            .included_iter()
            .map(|axis| axis.0)
            .collect::<Vec<_>>();
        // Storage order groups base and dual slots separately, so matched
        // coordinates need not occupy corresponding positions in both tensors.
        // Align the right-hand keys with the left-hand matched-slot order.
        let (permutation, _, _) = left_structure
            .match_indices(right_structure)
            .expect("merged structures contain matching slots");
        let right_match_axes = permutation.apply_slice(&right_match_axes);
        let (sum_match_axes, numeric_match_axes) = if terms_on_left {
            (left_match_axes.clone(), right_match_axes.clone())
        } else {
            (right_match_axes.clone(), left_match_axes.clone())
        };

        let mut numeric_entries = collect_numeric_contract_entries(
            numeric,
            &numeric_match_axes,
            if terms_on_left {
                None
            } else {
                Some(&left_match_axes)
            },
        )?;
        let mut numeric_by_key = HashMap::<Vec<ConcreteIndex>, Vec<usize>>::new();
        for (entry_index, entry) in numeric_entries.iter().enumerate() {
            numeric_by_key
                .entry(component_key(&entry.index, &numeric_match_axes))
                .or_default()
                .push(entry_index);
        }
        let mut coefficient_classes = Vec::<Atom>::new();
        for entry in &mut numeric_entries {
            let coefficient_class = coefficient_classes
                .iter()
                .position(|coefficient| coefficient == &entry.coefficient)
                .unwrap_or_else(|| {
                    coefficient_classes.push(entry.coefficient.clone());
                    coefficient_classes.len() - 1
                });
            entry.coefficient_class = coefficient_class;
        }

        let left_slots = left_structure.external_structure();
        let right_slots = right_structure.external_structure();
        let left_match_flags = match_flags(left_structure.order(), &left_match_axes);
        let right_match_flags = match_flags(right_structure.order(), &right_match_axes);

        Ok(Self {
            terms_on_left,
            result_structure,
            sum_structure,
            numeric_entries,
            coefficient_classes,
            numeric_by_key,
            sum_match_axes,
            left_slots,
            right_slots,
            left_match_flags,
            right_match_flags,
        })
    }

    fn contract_term(
        &self,
        term: &ParamTensor<S>,
    ) -> Result<FastTensorSumContractTerm<ParamTensor<S>, Atom>, ContractionError> {
        let DataTensor::Sparse(sum_sparse) = &term.tensor else {
            return Err(eyre!("fused tensor sum term is not sparse").into());
        };

        let common_factors = common_sparse_atom_factors(sum_sparse);
        if !common_factors.is_empty() {
            return self.contract_factored_term(sum_sparse, common_factors);
        }

        let mut groups = HashMap::<(FlatIndex, usize, bool), Vec<AtomView<'_>>>::new();
        self.collect_borrowed_groups(sum_sparse, &mut groups)?;

        Ok(FastTensorSumContractTerm {
            tensor: self.finish_groups(groups)?,
            scale: None,
        })
    }

    fn collect_borrowed_groups<'a>(
        &self,
        sum_sparse: &'a SparseTensor<Atom, S>,
        groups: &mut HashMap<(FlatIndex, usize, bool), Vec<AtomView<'a>>>,
    ) -> Result<(), ContractionError> {
        for (sum_index, atom) in sum_sparse.iter_expanded() {
            if atom.as_view().is_zero() {
                continue;
            }
            let key = component_key(&sum_index.indices, &self.sum_match_axes);
            let Some(matching_numeric_entries) = self.numeric_by_key.get(&key) else {
                continue;
            };
            let sum_left_metric_negative = if self.terms_on_left {
                metric_negative(
                    &self.sum_structure,
                    &self.sum_match_axes,
                    &sum_index.indices,
                )?
            } else {
                false
            };

            for numeric_entry_index in matching_numeric_entries {
                let numeric_entry = &self.numeric_entries[*numeric_entry_index];
                let (left_index, right_index, left_negative) = if self.terms_on_left {
                    (
                        sum_index.indices.as_slice(),
                        numeric_entry.index.as_slice(),
                        sum_left_metric_negative,
                    )
                } else {
                    (
                        numeric_entry.index.as_slice(),
                        sum_index.indices.as_slice(),
                        numeric_entry.left_metric_negative,
                    )
                };
                let flat_index = self.contract_flat_index(left_index, right_index)?;
                groups
                    .entry((flat_index, numeric_entry.coefficient_class, left_negative))
                    .or_default()
                    .push(atom.as_view());
            }
        }

        Ok(())
    }

    fn contract_factored_term(
        &self,
        sum_sparse: &SparseTensor<Atom, S>,
        common_factors: Vec<Atom>,
    ) -> Result<FastTensorSumContractTerm<ParamTensor<S>, Atom>, ContractionError> {
        let factor = atom_product(common_factors.iter().cloned());
        let mut groups = HashMap::<(FlatIndex, usize, bool), Vec<Atom>>::new();
        for (sum_index, atom) in sum_sparse.iter_expanded() {
            if atom.as_view().is_zero() {
                continue;
            }
            let key = component_key(&sum_index.indices, &self.sum_match_axes);
            let Some(matching_numeric_entries) = self.numeric_by_key.get(&key) else {
                continue;
            };
            let reduced_atom = atom_without_factors(atom.as_view(), &common_factors);
            let sum_left_metric_negative = if self.terms_on_left {
                metric_negative(
                    &self.sum_structure,
                    &self.sum_match_axes,
                    &sum_index.indices,
                )?
            } else {
                false
            };

            for numeric_entry_index in matching_numeric_entries {
                let numeric_entry = &self.numeric_entries[*numeric_entry_index];
                let (left_index, right_index, left_negative) = if self.terms_on_left {
                    (
                        sum_index.indices.as_slice(),
                        numeric_entry.index.as_slice(),
                        sum_left_metric_negative,
                    )
                } else {
                    (
                        numeric_entry.index.as_slice(),
                        sum_index.indices.as_slice(),
                        numeric_entry.left_metric_negative,
                    )
                };
                let flat_index = self.contract_flat_index(left_index, right_index)?;
                groups
                    .entry((flat_index, numeric_entry.coefficient_class, left_negative))
                    .or_default()
                    .push(reduced_atom.clone());
            }
        }

        Ok(FastTensorSumContractTerm {
            tensor: self.finish_owned_groups(groups)?,
            scale: (factor != Atom::num(1)).then_some(factor),
        })
    }

    fn contract_flat_index(
        &self,
        left_index: &[ConcreteIndex],
        right_index: &[ConcreteIndex],
    ) -> Result<FlatIndex, ContractionError> {
        let result_index = contract_result_index(
            &self.result_structure,
            &self.left_slots,
            &self.right_slots,
            &self.left_match_flags,
            &self.right_match_flags,
            left_index,
            right_index,
        )?;
        Ok(self.result_structure.flat_index(&result_index)?)
    }

    fn finish_groups(
        &self,
        groups: HashMap<(FlatIndex, usize, bool), Vec<AtomView<'_>>>,
    ) -> Result<ParamTensor<S>, ContractionError> {
        let groups = groups.into_iter().collect::<Vec<_>>();
        let finish_group = |((flat_index, coefficient_class, left_negative), atoms): (
            (FlatIndex, usize, bool),
            Vec<AtomView<'_>>,
        )| {
            let mut contribution = match atoms.len() {
                0 => Atom::Zero,
                1 => atoms
                    .into_iter()
                    .next()
                    .expect("single grouped atom exists")
                    .to_owned(),
                _ => Atom::sum(&atoms),
            };
            if left_negative {
                contribution = -contribution;
            }
            contribution = multiply_atom_by_numeric_coefficient(
                contribution,
                &self.coefficient_classes[coefficient_class],
            );
            (!contribution.as_view().is_zero()).then_some((flat_index, contribution))
        };
        let contributions = if crate::symbolic_parallelism::symbolica_rayon_enabled() {
            groups
                .into_par_iter()
                .filter_map(finish_group)
                .collect::<Vec<_>>()
        } else {
            groups
                .into_iter()
                .filter_map(finish_group)
                .collect::<Vec<_>>()
        };

        Ok(ParamTensor::composite(DataTensor::Sparse(SparseTensor {
            elements: self.collect_output_groups(contributions),
            zero: Atom::Zero,
            structure: self.result_structure.clone(),
        })))
    }

    fn finish_owned_groups(
        &self,
        groups: HashMap<(FlatIndex, usize, bool), Vec<Atom>>,
    ) -> Result<ParamTensor<S>, ContractionError> {
        let groups = groups.into_iter().collect::<Vec<_>>();
        let finish_group = |((flat_index, coefficient_class, left_negative), atoms): (
            (FlatIndex, usize, bool),
            Vec<Atom>,
        )| {
            let mut contribution = match atoms.len() {
                0 => Atom::Zero,
                1 => atoms
                    .into_iter()
                    .next()
                    .expect("single grouped atom exists"),
                _ => Atom::sum(&atoms),
            };
            if left_negative {
                contribution = -contribution;
            }
            contribution = multiply_atom_by_numeric_coefficient(
                contribution,
                &self.coefficient_classes[coefficient_class],
            );
            (!contribution.as_view().is_zero()).then_some((flat_index, contribution))
        };
        let contributions = if crate::symbolic_parallelism::symbolica_rayon_enabled() {
            groups
                .into_par_iter()
                .filter_map(finish_group)
                .collect::<Vec<_>>()
        } else {
            groups
                .into_iter()
                .filter_map(finish_group)
                .collect::<Vec<_>>()
        };

        Ok(ParamTensor::composite(DataTensor::Sparse(SparseTensor {
            elements: self.collect_output_groups(contributions),
            zero: Atom::Zero,
            structure: self.result_structure.clone(),
        })))
    }

    fn collect_output_groups(
        &self,
        contributions: Vec<(FlatIndex, Atom)>,
    ) -> HashMap<FlatIndex, Atom> {
        let mut output_groups = HashMap::<FlatIndex, Vec<Atom>>::new();
        for (flat_index, contribution) in contributions {
            output_groups
                .entry(flat_index)
                .or_default()
                .push(contribution);
        }

        let output_groups = output_groups.into_iter().collect::<Vec<_>>();
        let finish_group = |(flat_index, atoms): (FlatIndex, Vec<Atom>)| {
            let atom = match atoms.len() {
                0 => Atom::Zero,
                1 => atoms.into_iter().next().expect("single output atom exists"),
                _ => Atom::sum(&atoms),
            };
            (!atom.as_view().is_zero()).then_some((flat_index, atom))
        };
        if crate::symbolic_parallelism::symbolica_rayon_enabled() {
            output_groups
                .into_par_iter()
                .filter_map(finish_group)
                .collect::<HashMap<_, _>>()
        } else {
            output_groups
                .into_iter()
                .filter_map(finish_group)
                .collect::<HashMap<_, _>>()
        }
    }
}

#[cfg(feature = "symbolica")]
fn common_sparse_atom_factors<S>(sum_sparse: &SparseTensor<Atom, S>) -> Vec<Atom>
where
    S: TensorStructure,
{
    let mut entries = sum_sparse
        .iter_expanded()
        .filter(|(_, atom)| !atom.as_view().is_zero());
    let Some((_, first)) = entries.next() else {
        return Vec::new();
    };

    let mut common = atom_factors(first.as_view())
        .into_iter()
        .filter(|factor| !matches!(factor.as_view(), AtomView::Num(_)) && factor != &Atom::num(1))
        .collect::<Vec<_>>();

    for (_, atom) in entries {
        common.retain(|factor| atom_contains_factor(atom.as_view(), factor));
        if common.is_empty() {
            break;
        }
    }

    common
}

#[cfg(feature = "symbolica")]
fn atom_factors(atom: AtomView<'_>) -> Vec<Atom> {
    match atom {
        AtomView::Mul(mul) => mul
            .iter()
            .map(|factor| factor.as_atom_view().to_owned())
            .collect(),
        _ => vec![atom.to_owned()],
    }
}

#[cfg(feature = "symbolica")]
fn atom_contains_factor(atom: AtomView<'_>, factor: &Atom) -> bool {
    match atom {
        AtomView::Mul(mul) => mul
            .iter()
            .any(|candidate| candidate.as_atom_view() == factor.as_view()),
        _ => atom == factor.as_view(),
    }
}

#[cfg(feature = "symbolica")]
fn atom_without_factors(atom: AtomView<'_>, factors: &[Atom]) -> Atom {
    match atom {
        AtomView::Mul(mul) => {
            let mut used = vec![false; factors.len()];
            let kept = mul
                .iter()
                .filter_map(|candidate| {
                    let candidate = candidate.as_atom_view();
                    if let Some((position, _)) =
                        factors.iter().enumerate().find(|(position, factor)| {
                            !used[*position] && candidate == factor.as_view()
                        })
                    {
                        used[position] = true;
                        None
                    } else {
                        Some(candidate.to_owned())
                    }
                })
                .collect::<Vec<_>>();
            atom_product(kept)
        }
        _ if factors.len() == 1 && atom == factors[0].as_view() => Atom::num(1),
        _ => atom.to_owned(),
    }
}

#[cfg(feature = "symbolica")]
fn atom_product(factors: impl IntoIterator<Item = Atom>) -> Atom {
    factors
        .into_iter()
        .fold(Atom::num(1), |product, factor| product * factor)
}

#[cfg(feature = "symbolica")]
fn collect_numeric_contract_entries<S>(
    numeric: &SparseTensor<Atom, S>,
    numeric_match_axes: &[usize],
    left_match_axes: Option<&[usize]>,
) -> Result<Vec<NumericContractEntry>, ContractionError>
where
    S: TensorStructure,
{
    let mut entries = Vec::with_capacity(numeric.elements.len());
    for (index, coefficient) in numeric.iter_expanded() {
        if coefficient.as_view().is_zero() {
            continue;
        }
        let left_metric_negative = if let Some(left_match_axes) = left_match_axes {
            metric_negative(&numeric.structure, left_match_axes, &index.indices)?
        } else {
            false
        };
        if !numeric_match_axes
            .iter()
            .all(|axis| index.indices.get(*axis).is_some())
        {
            return Err(eyre!("numeric contraction axis out of bounds").into());
        }
        entries.push(NumericContractEntry {
            index: index.indices,
            coefficient: coefficient.clone(),
            coefficient_class: 0,
            left_metric_negative,
        });
    }
    Ok(entries)
}

#[cfg(feature = "symbolica")]
fn component_key(index: &[ConcreteIndex], axes: &[usize]) -> Vec<ConcreteIndex> {
    axes.iter().map(|axis| index[*axis]).collect()
}

#[cfg(feature = "symbolica")]
fn match_flags(order: usize, axes: &[usize]) -> Vec<bool> {
    let mut flags = vec![false; order];
    for axis in axes {
        flags[*axis] = true;
    }
    flags
}

#[cfg(feature = "symbolica")]
fn metric_negative<S>(
    structure: &S,
    matched_axes: &[usize],
    index: &[ConcreteIndex],
) -> Result<bool, ContractionError>
where
    S: TensorStructure,
{
    let slots = structure.external_structure();
    let mut negative = false;
    for axis in matched_axes {
        let slot = slots
            .get(*axis)
            .ok_or_else(|| eyre!("matched axis out of bounds"))?;
        let component = *index
            .get(*axis)
            .ok_or_else(|| eyre!("matched component out of bounds"))?;
        negative ^= *slot
            .rep()
            .negative()?
            .get(component)
            .ok_or_else(|| eyre!("matched component out of representation bounds"))?;
    }
    Ok(negative)
}

#[cfg(feature = "symbolica")]
fn contract_result_index<S>(
    result_structure: &S,
    left_slots: &[S::Slot],
    right_slots: &[S::Slot],
    left_match_flags: &[bool],
    right_match_flags: &[bool],
    left_index: &[ConcreteIndex],
    right_index: &[ConcreteIndex],
) -> Result<Vec<ConcreteIndex>, ContractionError>
where
    S: TensorStructure,
{
    result_structure
        .external_structure_iter()
        .map(|slot| {
            if let Some((position, _)) = left_slots
                .iter()
                .enumerate()
                .find(|(position, left_slot)| !left_match_flags[*position] && **left_slot == slot)
            {
                return left_index
                    .get(position)
                    .copied()
                    .ok_or_else(|| eyre!("left result component out of bounds"));
            }
            if let Some((position, _)) =
                right_slots
                    .iter()
                    .enumerate()
                    .find(|(position, right_slot)| {
                        !right_match_flags[*position] && **right_slot == slot
                    })
            {
                return right_index
                    .get(position)
                    .copied()
                    .ok_or_else(|| eyre!("right result component out of bounds"));
            }
            Err(eyre!(
                "result slot does not map to either contraction operand"
            ))
        })
        .collect::<Result<Vec<_>, _>>()
        .map_err(ContractionError::from)
}

#[cfg(feature = "symbolica")]
fn multiply_atom_by_numeric_coefficient(atom: Atom, coefficient: &Atom) -> Atom {
    if coefficient == &Atom::num(1) {
        atom
    } else if coefficient == &Atom::num(-1) {
        -atom
    } else {
        atom * coefficient.clone()
    }
}

#[derive(
    Debug,
    Clone,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
    PartialEq,
    Eq,
)]
#[cfg_attr(
    feature = "symbolica",
    trait_decode(trait = symbolica::state::HasStateMap),
)]
/// An owned tensor-expression graph together with the values referenced by it.
///
/// Algebraic operators compose networks without evaluating them. Execution is
/// in place: [`Self::execute`] merges adjacent operations, traces self-loops,
/// asks an [`ExecutionStrategy`] which ready graph operations to run, and asks
/// a [`ContractionStrategy`] which tensor pair to contract inside each product.
/// These strategy types are zero-sized policies evaluated against the current
/// graph and store. They do not produce or persist a reusable plan.
///
/// On success, the result remains in this network. Use [`Self::result_tensor`]
/// for a tensor-valued calculation or [`Self::result_scalar`] for a scalar.
/// [`Self::result`] exposes the lower-level distinction between local values and
/// unresolved library keys. A bounded strategy such as [`Steps`] may return
/// successfully before the graph has one result node; the result accessors then
/// report the incomplete graph through [`TensorNetworkError`].
///
/// # Three-tensor contraction
///
/// This computes `A[i,j] B[j,k] c[k]`. [`MinResultRank`] compares pairs while
/// executing the product. Here `B c` has one free slot while `A B` has two, so
/// the strategy selects `B c` first. The network stores no plan after making
/// that decision. Component vectors are row-major in each structure's external
/// slot order.
///
/// ```rust
/// use spenso::{
///     network::{
///         ExecutionResult, MinResultRank, Network, Sequential,
///         library::{DummyKey, DummyLibrary, DummyLibraryTensor, panicing::ErroringLibrary},
///         store::NetworkStore,
///     },
///     structure::{
///         OrderedStructure, TensorStructure,
///         abstract_index::AbstractIndex,
///         representation::{Euclidean, RepName},
///     },
///     tensors::data::DenseTensor,
/// };
///
/// type Structure = OrderedStructure<Euclidean>;
/// type Tensor = DenseTensor<f64, Structure>;
/// type Store = NetworkStore<Tensor, f64>;
/// type Net = Network<Store, DummyKey, DummyKey>;
/// type LibraryTensor = DummyLibraryTensor<Tensor>;
///
/// let rep = Euclidean {};
/// let a_structure = OrderedStructure::new(vec![
///     rep.new_slot(2, 0),
///     rep.new_slot(2, 1),
/// ]).into_canonical();
/// let b_structure = OrderedStructure::new(vec![
///     rep.new_slot(2, 1),
///     rep.new_slot(2, 2),
/// ]).into_canonical();
/// let c_structure = OrderedStructure::new(vec![rep.new_slot(2, 2)]).into_canonical();
///
/// let a = DenseTensor::from_storage_data(vec![1.0, 2.0, 3.0, 4.0], a_structure).unwrap();
/// let b = DenseTensor::from_storage_data(vec![5.0, 6.0, 7.0, 8.0], b_structure).unwrap();
/// let c = DenseTensor::from_storage_data(vec![2.0, 3.0], c_structure).unwrap();
/// let tensors = DummyLibrary::new();
/// let functions = ErroringLibrary::new();
///
/// let mut network = Net::from_tensor(a) * Net::from_tensor(b) * Net::from_tensor(c);
/// network
///     .execute::<Sequential, MinResultRank, LibraryTensor, _, _>(&tensors, &functions)
///     .unwrap();
///
/// let ExecutionResult::Val(result) =
///     network.result_tensor::<LibraryTensor, _>(&tensors).unwrap()
/// else {
///     panic!("a nonempty product must produce a concrete value");
/// };
/// assert_eq!(result.data, vec![104.0, 236.0]);
/// assert_eq!(result.structure.order(), 1);
/// assert_eq!(
///     result.structure.external_indices(),
///     vec![AbstractIndex::Normal(0)],
/// );
/// ```
pub struct Network<S, LibKey, FunKey, Aind = AbstractIndex> {
    /// Expression and contraction topology whose leaves reference stored values.
    pub graph: NetworkGraph<LibKey, FunKey, Aind>,
    /// Backing tensor and scalar storage referenced by graph leaves.
    pub store: S,
    /// Classification of the network result as scalar or tensor, including self-duality.
    pub state: NetworkState,
}

/// Scalar-store entries whose `spenso::scalar(index)` handles stand for their
/// stored definitions.
///
/// Caller aliases come from [`Network::alias_scalar_refs`]. Component-sharing
/// execution adds the shared subexpressions it keeps; the statistics other
/// than [`Self::shared_aliases`] describe caller aliases only. The default
/// value registers no alias.
#[cfg(feature = "symbolica")]
#[derive(Debug, Clone, Default)]
pub struct ScalarAliases {
    origins: Vec<Option<AliasOrigin>>,
    aliases_created: usize,
    aliased_terms: usize,
    aliased_bytes: usize,
    max_aliased_bytes: usize,
    shared_aliases: usize,
}

/// Who registered a scalar alias.
#[cfg(feature = "symbolica")]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum AliasOrigin {
    /// A caller alias from [`Network::alias_scalar_refs`].
    Caller,
    /// A shared definition kept by component-sharing execution.
    Shared(DefinitionKind),
}

#[cfg(feature = "symbolica")]
impl ScalarAliases {
    fn new(scalars: usize) -> Self {
        Self {
            origins: vec![None; scalars],
            ..Self::default()
        }
    }

    fn register(&mut self, index: usize, origin: AliasOrigin) {
        if self.origins.len() <= index {
            self.origins.resize(index + 1, None);
        }
        debug_assert!(
            self.origins[index].is_none(),
            "a scalar alias is registered once"
        );
        self.origins[index] = Some(origin);
    }

    /// Registers a shared definition kept by component-sharing execution.
    fn observe_shared_alias(&mut self, index: usize, kind: DefinitionKind) {
        self.register(index, AliasOrigin::Shared(kind));
        self.shared_aliases += 1;
    }

    /// Every registered alias with its origin.
    fn origins(&self) -> impl Iterator<Item = (usize, AliasOrigin)> + '_ {
        self.origins
            .iter()
            .enumerate()
            .filter_map(|(index, origin)| origin.map(|origin| (index, origin)))
    }

    /// Number of shared definitions registered by component-sharing execution.
    pub fn shared_aliases(&self) -> usize {
        self.shared_aliases
    }

    fn observe_alias(&mut self, index: usize, scalar: &Atom) {
        let view = scalar.as_view();
        let bytes = view.get_byte_size();
        self.register(index, AliasOrigin::Caller);
        self.aliases_created += 1;
        self.aliased_terms += scalar.nterms();
        self.aliased_bytes += bytes;
        self.max_aliased_bytes = self.max_aliased_bytes.max(bytes);
    }

    pub fn aliases_created(&self) -> usize {
        self.aliases_created
    }

    pub fn aliased_terms(&self) -> usize {
        self.aliased_terms
    }

    pub fn aliased_bytes(&self) -> usize {
        self.aliased_bytes
    }

    pub fn max_aliased_bytes(&self) -> usize {
        self.max_aliased_bytes
    }

    pub fn is_empty(&self) -> bool {
        self.aliases_created == 0 && self.shared_aliases == 0
    }

    pub fn is_aliased(&self, index: usize) -> bool {
        self.origins.get(index).is_some_and(Option::is_some)
    }

    pub fn aliased_indices(&self) -> impl Iterator<Item = usize> + '_ {
        self.origins().map(|(index, _)| index)
    }

    pub fn to_aliased_atom<T>(&self, store: &NetworkStore<T, Atom>, root: Atom) -> AliasedAtom {
        let mut aliased = AliasedAtom::from(root);
        for index in self.aliased_indices() {
            let original = store
                .scalar
                .get(index)
                .expect("scalar alias references an existing scalar")
                .clone();
            // Scalar references already became handles before network execution.
            // Register their definitions without recompressing the entire result.
            aliased.register_alias(scalar_store_alias(index), original);
        }
        aliased
    }

    pub fn resolve_atom<T>(&self, store: &NetworkStore<T, Atom>, mut root: Atom) -> Atom {
        if self.is_empty() {
            return root;
        }

        // Store aliases are indexed handles: hashing arbitrary subtrees would
        // repeatedly scan large scalar bodies that cannot be alias keys. Borrow
        // definitions directly, and avoid copying an already alias-free result.
        while root.contains_symbol(SPENSO_TAG.scalar) {
            let resolved = root.replace_map(|view, _, out| {
                if let Some(index) = scalar_store_alias_index(view)
                    && self.is_aliased(index)
                {
                    let original = store
                        .scalar
                        .get(index)
                        .expect("scalar alias references an existing scalar");
                    out.set_from_view(&original.as_view());
                }
            });
            // Definitions can contain other aliases, and normalization can
            // expose a new handle. Preserve the exact substitution fixed point.
            if resolved == root {
                break;
            }
            root = resolved;
        }
        root
    }
}

#[cfg(feature = "symbolica")]
impl<T, K: Debug, FK: Debug, Aind: AbsInd> Network<NetworkStore<T, Atom>, K, FK, Aind> {
    pub fn alias_scalar_refs(
        &mut self,
        mut should_alias: impl FnMut(usize, &Atom) -> bool,
    ) -> ScalarAliases {
        let mut aliases = ScalarAliases::new(self.store.scalar.len());
        self.store
            .scalar_aliases
            .resize_with(self.store.scalar.len(), || None);

        for (index, scalar) in self.store.scalar.iter().enumerate() {
            if should_alias(index, scalar) {
                aliases.observe_alias(index, scalar);
                self.store.scalar_aliases[index] = Some(scalar_store_alias(index));
            } else {
                self.store.scalar_aliases[index] = None;
            }
        }

        self.graph
            .map_scalar_refs(|scalar| scalar.with_alias_state(|index| aliases.is_aliased(index)));

        aliases
    }

    pub fn resolve_scalar_aliases(&self, aliases: &ScalarAliases, root: Atom) -> Atom {
        aliases.resolve_atom(&self.store, root)
    }

    pub fn aliased_atom(&self, aliases: &ScalarAliases, root: Atom) -> AliasedAtom {
        aliases.to_aliased_atom(&self.store, root)
    }
}

#[derive(
    Debug,
    Clone,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
    PartialEq,
    Eq,
    Copy,
)]
/// Coarse classification of a network's external tensor structure.
///
/// This distinguishes a scalar introduced without tensor structure from a
/// scalar obtained by tensor operations and distinguishes self-dual from
/// oriented external slots.
/// It does not certify that execution has collapsed the graph to one node; use
/// a result accessor for that check.
pub enum NetworkState {
    /// A scalar introduced directly, with no tensor structure involved.
    PureScalar,
    /// A tensor with at least one non-self-dual external representation.
    Tensor,
    /// A tensor whose external representations are all self-dual.
    SelfDualTensor,
    /// A graph with no external slots after tensor operations or contraction.
    Scalar,
}

impl NetworkState {
    /// Reports whether the network has no external tensor slots.
    pub fn is_scalar(&self) -> bool {
        matches!(self, NetworkState::Scalar | NetworkState::PureScalar)
    }

    /// Reports whether the network has one or more external tensor slots.
    pub fn is_tensor(&self) -> bool {
        matches!(self, NetworkState::Tensor | NetworkState::SelfDualTensor)
    }

    /// Classifies an integer power of this result kind.
    ///
    /// Even powers of a self-dual tensor are scalar; odd powers retain the
    /// self-dual tensor classification.
    ///
    /// # Panics
    ///
    /// Panics for [`Self::Tensor`], because integer powers of a tensor with
    /// oriented external slots are not defined by this state operation.
    pub fn pow(self, pow: i8) -> Self {
        match self {
            NetworkState::PureScalar => NetworkState::PureScalar,
            NetworkState::Scalar => NetworkState::Scalar,
            NetworkState::SelfDualTensor => {
                if pow % 2 == 0 {
                    NetworkState::Scalar
                } else {
                    NetworkState::SelfDualTensor
                }
            }
            NetworkState::Tensor => panic!("Cannot have integer power of non-self dual tensor"),
        }
    }

    /// Reports whether two states may be added without changing their external
    /// tensor kind.
    pub fn is_compatible(&self, other: &Self) -> bool {
        matches!(
            (self, other),
            (NetworkState::Tensor, NetworkState::Tensor)
                | (NetworkState::SelfDualTensor, NetworkState::SelfDualTensor)
                | (NetworkState::Scalar, NetworkState::Scalar)
                | (NetworkState::PureScalar, NetworkState::Scalar)
                | (NetworkState::Scalar, NetworkState::PureScalar)
                | (NetworkState::PureScalar, NetworkState::PureScalar)
        )
    }
}
impl MulAssign for NetworkState {
    fn mul_assign(&mut self, rhs: Self) {
        // println!("{self:?} *={rhs:?}");
        *self = match (*self, rhs) {
            (NetworkState::PureScalar, NetworkState::PureScalar) => NetworkState::PureScalar,
            (NetworkState::PureScalar, NetworkState::Scalar) => NetworkState::Scalar,
            (NetworkState::Tensor, _) => NetworkState::Tensor,
            (NetworkState::Scalar, NetworkState::PureScalar) => NetworkState::Scalar,
            (_, NetworkState::Tensor) => NetworkState::Tensor,
            (NetworkState::SelfDualTensor, _) => NetworkState::SelfDualTensor,
            (_, NetworkState::SelfDualTensor) => NetworkState::SelfDualTensor,
            (NetworkState::Scalar, NetworkState::Scalar) => NetworkState::Scalar,
        }
    }
}

impl AddAssign for NetworkState {
    fn add_assign(&mut self, rhs: Self) {
        // println!("{self:?} *={rhs:?}");
        *self = match (*self, rhs) {
            (NetworkState::PureScalar, NetworkState::PureScalar) => NetworkState::PureScalar,
            (NetworkState::PureScalar, NetworkState::Scalar)
            | (NetworkState::Scalar, NetworkState::PureScalar) => NetworkState::Scalar,
            (a, b) => {
                assert_eq!(a, b, "Cannot add incompatible network states:{a:?} + {b:?}");
                a
            }
        }
    }
}

// pub type TensorNetwork<T, S, Str: TensorScalarStore<Tensor = T, Scalar = S>, K> = Network<Str, K>;

// pub struct TensorNetwork<
//     T,
//     S,
//     K,
//     Str: TensorScalarStore<Tensor = T, Scalar = S> = NetworkStore<T, S>,
// > {
//     net: Network<Str, K>,
// }

pub mod graph;
pub mod library;
#[doc(hidden)]
pub mod profile;
pub mod set;
#[cfg(feature = "symbolica")]
mod sharing;
pub mod store;

#[cfg(feature = "symbolica")]
use sharing::DefinitionKind;
#[cfg(feature = "symbolica")]
#[doc(hidden)]
pub use sharing::SharingStore;
#[cfg(feature = "symbolica")]
pub use sharing::{ComponentSharingPolicy, ComponentSharingStats, SymbolicComponents};

impl<S: TensorScalarStoreMapping, K: Clone, FK: Clone, Aind: AbsInd> TensorScalarStoreMapping
    for Network<S, K, FK, Aind>
{
    type Store<U, V> = Network<S::Store<U, V>, K, FK, Aind>;
    type Scalar = S::Scalar;
    type Tensor = S::Tensor;

    fn iter_scalars(&self) -> impl Iterator<Item = &Self::Scalar> {
        self.store.iter_scalars()
    }

    fn iter_tensors(&self) -> impl Iterator<Item = &Self::Tensor> {
        self.store.iter_tensors()
    }

    fn iter_scalars_mut(&mut self) -> impl Iterator<Item = &mut Self::Scalar> {
        self.store.iter_scalars_mut()
    }
    fn iter_tensors_mut(&mut self) -> impl Iterator<Item = &mut Self::Tensor> {
        self.store.iter_tensors_mut()
    }

    fn map<U, V>(
        self,
        scalar_map: impl FnMut(Self::Scalar) -> U,
        tensor_map: impl FnMut(Self::Tensor) -> V,
    ) -> Self::Store<V, U> {
        Network {
            store: self.store.map(scalar_map, tensor_map),
            graph: self.graph,
            state: self.state,
        }
    }

    fn map_result<U, V, Er>(
        self,
        scalar_map: impl FnMut(Self::Scalar) -> Result<U, Er>,
        tensor_map: impl FnMut(Self::Tensor) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er> {
        Ok(Network {
            store: self.store.map_result(scalar_map, tensor_map)?,
            graph: self.graph,
            state: self.state,
        })
    }

    fn map_ref<'a, U, V>(
        &'a self,
        scalar_map: impl FnMut(&'a Self::Scalar) -> U,
        tensor_map: impl FnMut(&'a Self::Tensor) -> V,
    ) -> Self::Store<V, U> {
        Network {
            store: self.store.map_ref(scalar_map, tensor_map),
            graph: self.graph.clone(),
            state: self.state,
        }
    }

    fn map_ref_result<U, V, Er>(
        &self,
        scalar_map: impl FnMut(&Self::Scalar) -> Result<U, Er>,
        tensor_map: impl FnMut(&Self::Tensor) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er> {
        Ok(Network {
            store: self.store.map_ref_result(scalar_map, tensor_map)?,
            graph: self.graph.clone(),
            state: self.state,
        })
    }

    fn map_ref_enumerate<U, V>(
        &self,
        scalar_map: impl FnMut((usize, &Self::Scalar)) -> U,
        tensor_map: impl FnMut((usize, &Self::Tensor)) -> V,
    ) -> Self::Store<V, U> {
        Network {
            store: self.store.map_ref_enumerate(scalar_map, tensor_map),
            graph: self.graph.clone(),
            state: self.state,
        }
    }

    fn map_ref_result_enumerate<U, V, Er>(
        &self,
        scalar_map: impl FnMut((usize, &Self::Scalar)) -> Result<U, Er>,
        tensor_map: impl FnMut((usize, &Self::Tensor)) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er> {
        Ok(Network {
            store: self
                .store
                .map_ref_result_enumerate(scalar_map, tensor_map)?,
            graph: self.graph.clone(),
            state: self.state,
        })
    }

    fn map_ref_mut<U, V>(
        &mut self,
        scalar_map: impl FnMut(&mut Self::Scalar) -> U,
        tensor_map: impl FnMut(&mut Self::Tensor) -> V,
    ) -> Self::Store<V, U> {
        Network {
            store: self.store.map_ref_mut(scalar_map, tensor_map),
            graph: self.graph.clone(),
            state: self.state,
        }
    }

    fn map_ref_mut_result<U, V, Er>(
        &mut self,
        scalar_map: impl FnMut(&mut Self::Scalar) -> Result<U, Er>,
        tensor_map: impl FnMut(&mut Self::Tensor) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er> {
        Ok(Network {
            store: self.store.map_ref_mut_result(scalar_map, tensor_map)?,
            graph: self.graph.clone(),
            state: self.state,
        })
    }

    fn map_ref_mut_enumerate<U, V>(
        &mut self,
        scalar_map: impl FnMut((usize, &mut Self::Scalar)) -> U,
        tensor_map: impl FnMut((usize, &mut Self::Tensor)) -> V,
    ) -> Self::Store<V, U> {
        Network {
            store: self.store.map_ref_mut_enumerate(scalar_map, tensor_map),
            graph: self.graph.clone(),
            state: self.state,
        }
    }

    fn map_ref_mut_result_enumerate<U, V, Er>(
        &mut self,
        scalar_map: impl FnMut((usize, &mut Self::Scalar)) -> Result<U, Er>,
        tensor_map: impl FnMut((usize, &mut Self::Tensor)) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er> {
        Ok(Network {
            store: self
                .store
                .map_ref_mut_result_enumerate(scalar_map, tensor_map)?,
            graph: self.graph.clone(),
            state: self.state,
        })
    }
}

impl<T, Sc, K: Clone + Display + Debug, FK: Clone + Display + Debug, Aind: AbsInd>
    Network<NetworkStore<T, Sc>, K, FK, Aind>
{
    /// Map stored occurrences against the graph's current storage ports.
    /// Untouched aliases reuse one mapped value. A mapper may canonicalize axes;
    /// its exact surviving slot multiset is checked and the graph records that
    /// storage permutation without changing its logical-position witness.
    /// The final callback argument lists source storage positions in logical
    /// order, or is unavailable after generic component execution.
    #[allow(clippy::type_complexity, clippy::result_large_err)]
    pub fn map_occurrences<U, V>(
        &self,
        scalar_map: impl FnMut(&Sc) -> Result<U, TensorNetworkError<K, FK>>,
        tensor_map: impl FnMut(
            &T,
            &[(usize, LibrarySlot<Aind>, Option<&Sc>)],
            Option<&[usize]>,
        ) -> Result<V, TensorNetworkError<K, FK>>,
    ) -> Result<Network<NetworkStore<V, U>, K, FK, Aind>, TensorNetworkError<K, FK>>
    where
        T: HasStructure<Structure: TensorStructure<Slot = LibrarySlot<Aind>>>,
        V: HasStructure<Structure: TensorStructure<Slot = LibrarySlot<Aind>>>,
    {
        self.map_occurrences_with_structure(HasStructure::structure, scalar_map, tensor_map)
    }

    /// Map occurrences from a store of read-only planning descriptors.
    /// The supplied structure describes the axes of the original occurrence.
    #[allow(clippy::type_complexity, clippy::result_large_err)]
    pub fn map_occurrences_with_structure<S, U, V>(
        &self,
        source_structure: impl Fn(&T) -> &S,
        scalar_map: impl FnMut(&Sc) -> Result<U, TensorNetworkError<K, FK>>,
        mut tensor_map: impl FnMut(
            &T,
            &[(usize, LibrarySlot<Aind>, Option<&Sc>)],
            Option<&[usize]>,
        ) -> Result<V, TensorNetworkError<K, FK>>,
    ) -> Result<Network<NetworkStore<V, U>, K, FK, Aind>, TensorNetworkError<K, FK>>
    where
        S: TensorStructure<Slot = LibrarySlot<Aind>>,
        V: HasStructure<Structure: TensorStructure<Slot = LibrarySlot<Aind>>>,
    {
        let mut nodes = Vec::new();
        for (node, mut crown, data) in self.graph.graph.iter_nodes() {
            if !matches!(data, NetworkNode::Leaf(NetworkLeaf::LocalTensor(_)))
                && crown.any(|hedge| {
                    matches!(self.graph.graph[[&hedge]], NetworkEdge::BoundPort { .. })
                })
            {
                return Err(TensorNetworkError::Other(eyre!(
                    "bound ports require a local tensor occurrence before materialization"
                )));
            }
            if matches!(data, NetworkNode::Leaf(_)) {
                nodes.push(node);
            }
        }
        let mut mapped = self.map_ref(|scalar| scalar, |tensor| tensor);
        let mut tensors: Vec<V> = Vec::new();
        let mut untouched: Vec<Option<(Option<Vec<usize>>, usize)>> =
            vec![None; self.store.tensors.len()];
        let mut map_tensor = |index: usize,
                              ports: &[(usize, LibrarySlot<Aind>, Option<&Sc>)],
                              logical: Option<&[usize]>| {
            let source = &self.store.tensors[index];
            let source_slots = source_structure(source).external_structure();
            // Storage ordinals retain endpoint representation even when sewing
            // has merged a dual pair into one shared edge payload.
            let ports = ports
                .iter()
                .map(|(position, slot, bound)| {
                    let original = source_slots.get(*position).ok_or_else(|| {
                        TensorNetworkError::Other(eyre!(
                            "occurrence port is outside its stored tensor"
                        ))
                    })?;
                    if original.rep() != slot.rep() && !original.rep().matches(&slot.rep()) {
                        return Err(TensorNetworkError::Other(eyre!(
                            "occurrence changed a port representation"
                        )));
                    }
                    Ok((*position, original.rep().slot(slot.aind()), *bound))
                })
                .collect::<Result<Vec<_>, TensorNetworkError<K, FK>>>()?;
            let expected = ports
                .iter()
                .filter_map(|(_, slot, bound)| bound.is_none().then_some(*slot))
                .collect::<Vec<_>>();
            let reusable = ports.iter().all(|(_, _, value)| value.is_none())
                && source_structure(source)
                    .external_structure_iter()
                    .eq(ports.iter().map(|(_, slot, _)| *slot));
            if reusable
                && let Some((previous, mapped)) = &untouched[index]
                && previous.as_deref() == logical
            {
                return Ok((
                    *mapped,
                    tensors[*mapped].structure().external_structure(),
                    expected,
                ));
            }
            let value = tensor_map(source, &ports, logical)?;
            let slots = value.structure().external_structure();
            let mut sorted_expected = expected.clone();
            let mut actual = slots.clone();
            actual.sort();
            sorted_expected.sort();
            if actual != sorted_expected {
                return Err(TensorNetworkError::Other(eyre!(
                    "occurrence materialization changed the surviving ports"
                )));
            }
            let mapped = tensors.len();
            tensors.push(value);
            if reusable {
                untouched[index] = Some((logical.map(<[usize]>::to_vec), mapped));
            }
            Ok::<_, TensorNetworkError<K, FK>>((mapped, slots, expected))
        };
        for node in nodes {
            let NetworkNode::Leaf(mut leaf) = self.graph.graph[node].clone() else {
                unreachable!()
            };
            let ports = self
                .graph
                .port_bindings(node)
                .into_iter()
                .map(|(port, slot, value)| {
                    (
                        port,
                        slot,
                        value.map(|value| self.store.get_scalar_ref(value)),
                    )
                })
                .collect::<Vec<_>>();
            let logical = self.graph.logical_port_order(node).ok();
            let mut references = Vec::new();
            leaf.map_tensor_refs(|index| {
                references.push(index);
                index
            });
            let mut remapped = Vec::with_capacity(references.len());
            let mut storage_order = None;
            let mut source_order = None;
            for index in references {
                let (index, slots, source) = map_tensor(index, &ports, logical.as_deref())?;
                if let Some(expected) = &storage_order
                    && expected != &slots
                {
                    return Err(TensorNetworkError::Other(eyre!(
                        "sum occurrences produced different storage orders"
                    )));
                }
                if let Some(expected) = &source_order
                    && expected != &source
                {
                    return Err(TensorNetworkError::Other(eyre!(
                        "sum occurrences have different source storage orders"
                    )));
                }
                source_order = Some(source);
                storage_order = Some(slots);
                remapped.push(index);
            }
            let mut remapped = remapped.into_iter();
            leaf.map_tensor_refs(|_| remapped.next().unwrap());
            if let Some(slots) = storage_order {
                mapped
                    .graph
                    .set_tensor_slot_order(node, &source_order.unwrap(), &slots)?;
            }
            mapped.graph.graph[node] = NetworkNode::Leaf(leaf);
        }
        if mapped.graph.has_bound_ports() {
            mapped.graph.clear_bound_ports();
        }
        let store = mapped.store.map_result(scalar_map, Ok)?;
        Ok(Network {
            state: mapped.graph.state(),
            graph: mapped.graph,
            store: NetworkStore {
                tensors,
                scalar: store.scalar,
                scalar_aliases: store.scalar_aliases,
            },
        })
    }

    /// Apply one simultaneous external-port assignment to graph incidence and
    /// stored component axes. Repeated references to a changed tensor are mapped
    /// by occurrence; unrelated contractions with equal labels remain untouched.
    #[allow(clippy::result_large_err)]
    pub fn reindex_ports(
        mut self,
        replacements: &[(LibrarySlot<Aind>, LibrarySlot<Aind>)],
    ) -> Result<Self, TensorNetworkError<K, FK>>
    where
        Sc: Clone,
        T: Clone
            + HasStructure<Structure: TensorStructure<Slot = LibrarySlot<Aind>>>
            + TensorStructure<Slot = LibrarySlot<Aind>, Indexed = T>
            + ApplyPendingIndexPermutation<Output = T>,
    {
        if replacements.iter().all(|(from, to)| from == to) {
            return Ok(self);
        }
        self.graph.relabel_dangling_slots(replacements)?;
        self.map_occurrences(
            |scalar| Ok(scalar.clone()),
            |tensor, ports, _logical| {
                if ports.iter().any(|(_, _, bound)| bound.is_some()) {
                    return Err(TensorNetworkError::Other(eyre!(
                        "materialize bound component ports before reindexing"
                    )));
                }
                if tensor
                    .external_structure_iter()
                    .eq(ports.iter().map(|(_, slot, _)| *slot))
                {
                    return Ok(tensor.clone());
                }
                let indices = ports
                    .iter()
                    .map(|(_, slot, _)| slot.aind())
                    .collect::<Vec<_>>();
                Ok(tensor.clone().reindex_storage(&indices)?.apply())
            },
        )
    }
}

impl<S: TensorScalarStore, FK: Debug, K: Debug, Aind: AbsInd> Default for Network<S, K, FK, Aind> {
    fn default() -> Self {
        Self::one()
    }
}

impl<S: TensorScalarStore, FK: Debug, K: Debug, Aind: AbsInd> NMul for Network<S, K, FK, Aind> {
    type Output = Self;
    fn n_mul<I: IntoIterator<Item = Self>>(self, iter: I) -> Self::Output {
        let _span = profile::span(Timer::NetworkNMul);
        profile::bump(Counter::NetworkNMul, 1);
        let mut store = self.store;
        let mut state = self.state;

        let items = iter.into_iter().map(|mut a| {
            let _span = profile::span(Timer::NetworkNMulStorePrep);
            a.graph.shift_scalars(store.n_scalars());
            a.graph.shift_tensors(store.n_tensors());
            store.extend(a.store);

            state *= a.state;
            a.graph
        });

        let graph = {
            let _span = profile::span(Timer::NetworkNMulGraph);
            self.graph.n_mul(items)
        };

        if state.is_tensor() {
            let _span = profile::span(Timer::NetworkNMulDangling);
            state = graph.state();
        }

        Network {
            graph,
            store,
            state,
        }
    }
}

impl<S: TensorScalarStore, FK: Debug, K: Debug, Aind: AbsInd> Mul for Network<S, K, FK, Aind> {
    type Output = Self;
    fn mul(mut self, mut other: Self) -> Self::Output {
        let mut store = self.store;

        other.graph.shift_scalars(store.n_scalars());
        other.graph.shift_tensors(store.n_tensors());
        store.extend(other.store);
        self.state *= other.state;
        let graph = self.graph * other.graph;
        if self.state.is_tensor() {
            self.state = graph.state();
        }

        Network {
            graph,
            store,
            state: self.state,
        }
    }
}

impl<S: TensorScalarStore, FK: Debug, K: Debug, Aind: AbsInd> MulAssign
    for Network<S, K, FK, Aind>
{
    fn mul_assign(&mut self, mut rhs: Self) {
        rhs.graph.shift_scalars(self.store.n_scalars());
        rhs.graph.shift_tensors(self.store.n_tensors());
        self.store.extend(rhs.store);
        self.state *= rhs.state;
        self.graph *= rhs.graph;
        if self.state.is_tensor() {
            self.state = self.graph.state();
        }
    }
}

impl<T: TensorStructure, S, FK: Debug, K: Debug, Aind: AbsInd> MulAssign<T>
    for Network<NetworkStore<T, S>, K, FK, Aind>
where
    T::Slot: IsAbstractSlot<Aind = Aind>,
{
    fn mul_assign(&mut self, rhs: T) {
        *self *= Network::from_tensor(rhs);
    }
}

impl<T: TensorStructure, S, FK: Debug, K: Debug, Aind: AbsInd> Mul<T>
    for Network<NetworkStore<T, S>, K, FK, Aind>
where
    T::Slot: IsAbstractSlot<Aind = Aind>,
{
    type Output = Self;
    fn mul(self, other: T) -> Self::Output {
        self * Network::from_tensor(other)
    }
}

impl<S: TensorScalarStore, FK: Debug, K: Debug, Aind: AbsInd> Add for Network<S, K, FK, Aind> {
    type Output = Self;
    fn add(self, mut other: Self) -> Self::Output {
        let mut state = self.state;
        state += other.state;
        let mut store = self.store;

        other.graph.shift_scalars(store.n_scalars());
        other.graph.shift_tensors(store.n_tensors());
        store.extend(other.store);

        Network {
            graph: self.graph + other.graph,
            store,
            state,
        }
    }
}

impl<S: TensorScalarStore, FK: Debug, K: Debug, Aind: AbsInd> AddAssign
    for Network<S, K, FK, Aind>
{
    fn add_assign(&mut self, mut rhs: Self) {
        self.state += rhs.state;
        rhs.graph.shift_scalars(self.store.n_scalars());
        rhs.graph.shift_tensors(self.store.n_tensors());
        self.store.extend(rhs.store);

        self.graph += rhs.graph;
    }
}

impl<T: TensorStructure, S, FK: Debug, K: Debug, Aind: AbsInd> AddAssign<T>
    for Network<NetworkStore<T, S>, K, FK, Aind>
where
    T::Slot: IsAbstractSlot<Aind = Aind>,
{
    fn add_assign(&mut self, rhs: T) {
        *self += Network::from_tensor(rhs);
    }
}

impl<T: TensorStructure, S, FK: Debug, K: Debug, Aind: AbsInd> Add<T>
    for Network<NetworkStore<T, S>, K, FK, Aind>
where
    T::Slot: IsAbstractSlot<Aind = Aind>,
{
    type Output = Self;
    fn add(mut self, other: T) -> Self::Output {
        self += other;
        self
    }
}

impl<T: TensorStructure, FK: Debug, K: Debug, Aind: AbsInd> Add<i8>
    for Network<NetworkStore<T, i8>, K, FK, Aind>
where
    T::Slot: IsAbstractSlot<Aind = Aind>,
{
    type Output = Self;
    fn add(mut self, other: i8) -> Self::Output {
        let mut other = Network::from_scalar(other);
        other.graph.shift_tensors(self.store.n_tensors());
        other.graph.shift_tensors(self.store.n_tensors());

        self.store.extend(other.store);
        Network {
            graph: self.graph + other.graph,
            store: self.store,
            state: self.state,
        }
    }
}

impl<S: TensorScalarStore, FK: Debug, K: Debug, Aind: AbsInd> NAdd for Network<S, K, FK, Aind> {
    type Output = Self;
    fn n_add<I: IntoIterator<Item = Self>>(self, iter: I) -> Self::Output {
        let _span = profile::span(Timer::NetworkNAdd);
        profile::bump(Counter::NetworkNAdd, 1);
        let mut store = self.store;

        let mut state = self.state;

        let items = iter.into_iter().map(|mut a| {
            let _span = profile::span(Timer::NetworkNAddStorePrep);
            a.graph.shift_scalars(store.n_scalars());
            a.graph.shift_tensors(store.n_tensors());
            store.extend(a.store);

            state += a.state;
            a.graph
        });

        Network {
            graph: {
                let _span = profile::span(Timer::NetworkNAddGraph);
                self.graph.n_add(items)
            },
            store,
            state,
        }
    }
}

impl<S: TensorScalarStore, K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Neg
    for Network<S, K, FK, Aind>
{
    type Output = Self;
    fn neg(self) -> Self::Output {
        Self {
            store: self.store,
            graph: self.graph.neg(),
            state: self.state,
        }
    }
}

impl<S: TensorScalarStore, K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Sub
    for Network<S, K, FK, Aind>
{
    type Output = Self;
    fn sub(mut self, rhs: Self) -> Self::Output {
        self -= rhs;
        self
    }
}

impl<S: TensorScalarStore, K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> SubAssign
    for Network<S, K, FK, Aind>
{
    fn sub_assign(&mut self, mut rhs: Self) {
        self.state += rhs.state;
        rhs.graph.shift_scalars(self.store.n_scalars());
        rhs.graph.shift_tensors(self.store.n_tensors());
        self.store.extend(rhs.store);

        self.graph -= rhs.graph
    }
}

impl<T: TensorStructure, S, K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> SubAssign<T>
    for Network<NetworkStore<T, S>, K, FK, Aind>
where
    T::Slot: IsAbstractSlot<Aind = Aind>,
{
    fn sub_assign(&mut self, rhs: T) {
        *self -= Network::from_tensor(rhs)
    }
}

impl<T: TensorStructure, S, K: Clone + Debug, FK: Clone + Debug, Aind: AbsInd> Sub<T>
    for Network<NetworkStore<T, S>, K, FK, Aind>
where
    T::Slot: IsAbstractSlot<Aind = Aind>,
{
    type Output = Self;
    fn sub(mut self, other: T) -> Self::Output {
        self -= other;
        self
    }
}

impl<S: TensorScalarStore, FK: Debug, K: Debug, Aind: AbsInd> Network<S, K, FK, Aind> {
    pub fn pow(self, pow: i8) -> Self {
        Self {
            store: self.store,
            graph: self.graph.pow(pow),
            state: self.state.pow(pow),
        }
    }
    pub fn fun(self, key: FK) -> Self {
        let graph = self.graph.function(key);
        Self {
            store: self.store,
            state: graph.state(),
            graph,
        }
    }

    pub fn from_scalar(scalar: S::Scalar) -> Self {
        let _span = profile::span(Timer::FromScalar);
        profile::bump(Counter::FromScalar, 1);
        let mut store = S::default();
        let id = store.add_scalar(scalar);
        Network {
            graph: NetworkGraph::scalar(id),
            store,

            state: NetworkState::PureScalar,
        }
    }

    pub fn merge_ops(&mut self)
    where
        K: Clone,
    {
        self.graph.merge_ops();
    }

    pub fn from_tensor(tensor: S::Tensor) -> Self
    where
        S::Tensor: TensorStructure,
        <S::Tensor as TensorStructure>::Slot: IsAbstractSlot<Aind = Aind>,
    {
        let _span = profile::span(Timer::FromTensor);
        profile::bump(Counter::FromTensor, 1);
        let mut store = S::default();

        let id = store.add_tensor(tensor);
        let graph = NetworkGraph::tensor(store.get_tensor(id), NetworkLeaf::LocalTensor(id));
        let state = graph.state();

        Network {
            graph,
            store,
            state,
        }
    }

    pub fn library_tensor<T>(tensor: &T, key: Canonicalized<K>) -> Self
    where
        T: TensorStructure,
        T::Slot: IsAbstractSlot<Aind = Aind>,
    {
        let _span = profile::span(Timer::LibraryTensor);
        profile::bump(Counter::LibraryTensor, 1);
        let graph = NetworkGraph::tensor(tensor, NetworkLeaf::library_key(key));
        let state = graph.state();
        Network {
            graph,
            store: S::default(),
            state,
        }
    }

    pub fn one() -> Self {
        Network {
            graph: NetworkGraph::one(),
            store: S::default(),
            state: NetworkState::PureScalar,
        }
    }

    pub fn zero() -> Self {
        Network {
            graph: NetworkGraph::zero(),
            store: S::default(),
            state: NetworkState::PureScalar,
        }
    }
}

/// Error raised while resolving, executing, or extracting a tensor network.
///
/// The variants fall into three practical groups:
///
/// - [`Self::LibErr`] and [`Self::FunLibErr`] mean a graph leaf or function
///   could not be resolved by the supplied libraries;
/// - [`Self::ContractionError`], [`Self::StructErr`], and related variants mean
///   the requested tensor operation is structurally or numerically invalid;
/// - [`Self::NoNodes`], [`Self::MoreThanOneNode`],
///   [`Self::InternalEdgePresent`], and result-kind errors mean extraction was
///   attempted before the graph represented one compatible final value.
///
/// Network execution is in place and is not transactional. An error can be
/// returned after independent earlier operations have already rewritten the
/// graph or appended values to its store.
#[derive(Error, Debug)]
pub enum TensorNetworkError<K: Display, FK: Display> {
    /// A tensor-slot edge terminated at a product operation.
    #[error("Slot edge to prod node")]
    SlotEdgeToProdNode,
    /// A tensor-slot edge terminated at a scalar node.
    #[error("Slot edge to scalar node")]
    SlotEdgeToScalarNode,
    /// A negation operation did not have exactly one child.
    #[error("More than one neg")]
    MoreThanOneNeg,
    /// A unary operation had no executable leaf child.
    #[error("Childless neg")]
    ChildlessNeg,
    /// Tensor contraction failed with the attached contraction error.
    #[error("Contraction Error:{0}")]
    ContractionError(#[from] ContractionError),
    /// A scalar leaf was connected through a tensor-slot edge.
    #[error("Scalar connected by a slot edge")]
    ScalarSlotEdge,
    /// Tensor-structure validation or manipulation failed.
    #[error("Structure Error:{0}")]
    StructErr(#[from] StructureError),
    /// Resolving a tensor through the tensor library failed.
    #[error("LibraryError:{0}")]
    LibErr(#[from] LibraryError<K>),
    /// A library tensor graph did not match the requested number of indices.
    #[error("library tensor graph has {actual} indices, expected {expected}")]
    LibraryIndexRankMismatch { expected: usize, actual: usize },
    /// A chain expression had invalid nesting.
    #[cfg(feature = "symbolica")]
    #[error(transparent)]
    ChainNesting(#[from] parsing::ChainNestingError),
    /// Applying a registered tensor function failed.
    #[error("FunctionLibraryError:{0}")]
    FunLibErr(#[from] FunctionLibraryError<FK>),
    /// A tensor-only graph operation encountered another node kind.
    #[error("Non tensor node still present")]
    NonTensorNodePresent,
    /// A negative exponent was applied to a non-scalar result.
    #[error("Negative non-even power on non-scalar node:{0}")]
    NegativeExponentNonScalar(String),
    /// A function received an unsupported number of tensor arguments.
    #[error("Too many arguments for function:{0}")]
    TooManyArgsFunction(String),
    /// A `dot` expression did not have exactly two arguments.
    #[error("Invalid dot function: {0}")]
    InvalidDotFunction(String),
    /// A replayed [`ExecutionPlan`] did not match the structure or connectivity
    /// of the target network.
    #[error("execution plan does not match the network")]
    ExecutionPlanMismatch,
    /// Recording or replaying an [`ExecutionPlan`] was attempted with a
    /// contraction strategy that performs partial in-place graph rewrites.
    #[error("execution plans require a contraction strategy without partial graph rewrites")]
    UnsupportedPlanStrategy,
    /// An integer power was applied to a non-self-dual tensor.
    #[error("Non self-dual tensor power: {0}")]
    NonSelfDualTensorPower(String),
    /// Execution produced a node that cannot represent a final result.
    #[error("invalid resulting node{0}")]
    InvalidResultNode(NetworkNode<DummyKey, FK>),
    /// A final graph still contained an internal edge requiring contraction.
    #[error("internal edge still present, contract it first")]
    InternalEdgePresent,
    /// A scalar factor remained uncontracted in the final graph.
    #[error("uncontracted scalar")]
    UncontractedScalar,
    /// No contraction rule exists for the two endpoint node kinds.
    #[error("Cannot contract edge between {0} and {1}")]
    CannotContractEdgeBetween(String, String),
    /// [`ExecutionMode::Parallel`] was requested from an entry point that is
    /// generic over the store; use [`Network::execute_parallel_with_order`].
    #[error("parallel execution requires `Network::execute_parallel_with_order`")]
    ParallelModeUnsupported,
    /// A result was requested from an empty graph.
    #[error("no nodes in the graph")]
    NoNodes,
    /// A scalar result was requested but no scalar value was available.
    #[error("no scalar present")]
    NoScalar,
    /// A single result was requested from a graph with multiple nodes.
    #[error("more than one node in the graph")]
    MoreThanOneNode,
    /// A scalar result was requested from a non-scalar network.
    #[error("is not scalar output")]
    NotScalarOutput,
    /// Multiplying scalar values failed to produce a result.
    #[error("failed scalar multiplication")]
    FailedScalarMul,
    /// Scalar storage was unexpectedly empty.
    #[error("scalar field is empty")]
    ScalarFieldEmpty,
    /// A scalar-only operation encountered one or more tensor values.
    #[error("not all scalars: {0}")]
    NotAllScalars(String),
    /// A sum attempted to combine a scalar with a library tensor.
    #[error("try to sum scalar with library tensor: {0}")]
    ScalarLibSum(String),
    /// A sum attempted to combine a scalar with a materialized tensor.
    #[error("try to sum scalar with a tensor: {0}")]
    SumScalarTensor(String),
    /// Summands had incompatible tensor structures or result states.
    #[error("Incompatible summands: {0}")]
    IncompatibleSummand(String),
    /// A contraction operation failed.
    #[error("failed to contract")]
    FailedContract(ContractionError),
    /// The requested negative exponent is not supported.
    #[error("negative exponent not yet supported")]
    NegativeExponent,
    /// A contraction operation failed with additional context.
    #[error("failed to contract: {0}")]
    FailedContractMsg(String),
    /// An uncategorized network operation failed.
    #[error(transparent)]
    Other(#[from] eyre::Error),
    /// Reading or writing network data failed.
    #[error("Io error")]
    InOut(#[from] std::io::Error),
    /// Marks the impossible conversion from an infallible error.
    #[error("Infallible")]
    Infallible,
}

impl<K: Display, FK: Display> From<Infallible> for TensorNetworkError<K, FK> {
    fn from(_: Infallible) -> Self {
        TensorNetworkError::Infallible
    }
}

/// Low-level value returned by [`Network::result`].
///
/// Prefer [`Network::result_tensor`] or [`Network::result_scalar`] when the
/// expected result kind is known. Those accessors materialize lazy tensor terms
/// and apply the supplied tensor library where possible.
pub enum TensorOrScalarOrKey<T, S, K, Aind> {
    /// A tensor already held in the network store.
    Tensor {
        /// Stored tensor value.
        tensor: T,
        /// External slots in the graph-facing order of the result node.
        graph_slots: Vec<LibrarySlot<Aind>>,
    },
    /// A scalar already held in the network store.
    Scalar(S),
    /// A library tensor that has not been materialized into the local store.
    Key {
        /// Permuted library lookup key.
        key: K,
        /// Result node needed to recover its graph-side indices.
        nodeid: NodeIndex,
    },
}

/// A final value or the formal identity of an empty operation.
///
/// `One` and `Zero` are not stored scalar components. They represent an empty
/// product and empty sum respectively, allowing callers to map them into the
/// coefficient domain they use.
pub enum ExecutionResult<T> {
    /// Multiplicative identity produced by an empty product.
    One,
    /// Additive identity produced by an empty sum.
    Zero,
    /// Concrete scalar, tensor, or library-key result.
    Val(T),
}

impl<T: TensorLibraryData + Clone> From<ExecutionResult<Cow<'_, Complex<T>>>> for Complex<T> {
    fn from(value: ExecutionResult<Cow<'_, Complex<T>>>) -> Self {
        match value {
            ExecutionResult::One => TensorLibraryData::one(),
            ExecutionResult::Zero => TensorLibraryData::zero(),
            ExecutionResult::Val(value) => value.into_owned(),
        }
    }
}

impl<T: Display> Display for ExecutionResult<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ExecutionResult::One => write!(f, "One"),
            ExecutionResult::Zero => write!(f, "Zero"),
            ExecutionResult::Val(val) => write!(f, "{}", val),
        }
    }
}

impl<K, Aind> NetworkLeaf<K, Aind> {
    /// Scalar-valued lazy leaves retain their scales and do not require tensor
    /// materialization. A leaf with open indices has no scalar interpretation.
    fn result_scalar<'a, T, S>(
        &self,
        get_tensor: impl Fn(usize) -> &'a T,
        get_scalar: impl Fn(graph::ScalarRef) -> &'a S,
    ) -> Option<ExecutionResult<Cow<'a, S>>>
    where
        T: Clone + HasStructure + 'a,
        T::Scalar: Into<S>,
        S: Clone
            + Ref
            + for<'b> AddAssign<<S as Ref>::Ref<'b>>
            + for<'b> MulAssign<<S as Ref>::Ref<'b>>
            + 'a,
    {
        let tensor_scalar = |tensor: usize| -> Option<S> {
            let tensor = get_tensor(tensor);
            tensor.scalar_ref()?;
            tensor.clone().scalar().map(Into::into)
        };

        let scaled_tensor_scalar = |term: &ScaledTensorRef| -> Option<S> {
            let mut scalar: S = tensor_scalar(term.tensor)?;
            if let Some(factor) = term.scale {
                scalar *= get_scalar(factor).refer();
            }
            Some(scalar)
        };

        let tensor_sum_scalar = |indices: &[usize]| -> Option<ExecutionResult<Cow<'a, S>>> {
            let mut iter = indices.iter();
            let Some(first) = iter.next() else {
                return Some(ExecutionResult::Zero);
            };
            let mut accumulator = tensor_scalar(*first)?;
            for tensor in iter {
                let term_scalar = tensor_scalar(*tensor)?;
                accumulator += term_scalar.refer();
            }
            Some(ExecutionResult::Val(Cow::Owned(accumulator)))
        };

        let scaled_tensor_sum_scalar =
            |terms: &[ScaledTensorRef]| -> Option<ExecutionResult<Cow<'a, S>>> {
                let mut iter = terms.iter();
                let Some(first) = iter.next() else {
                    return Some(ExecutionResult::Zero);
                };
                let mut accumulator = scaled_tensor_scalar(first)?;
                for term in iter {
                    let term_scalar = scaled_tensor_scalar(term)?;
                    accumulator += term_scalar.refer();
                }
                Some(ExecutionResult::Val(Cow::Owned(accumulator)))
            };

        match self {
            NetworkLeaf::Scalar(index) => {
                Some(ExecutionResult::Val(Cow::Borrowed(get_scalar(*index))))
            }
            NetworkLeaf::LocalTensor(index) => {
                Some(ExecutionResult::Val(Cow::Owned(tensor_scalar(*index)?)))
            }
            NetworkLeaf::TensorSum(indices) => tensor_sum_scalar(indices),
            NetworkLeaf::ScaledTensor(term) => Some(ExecutionResult::Val(Cow::Owned(
                scaled_tensor_scalar(term)?,
            ))),
            NetworkLeaf::ScaledTensorSum(terms) => scaled_tensor_sum_scalar(terms),
            NetworkLeaf::LibraryKey { .. } => None,
        }
    }
}

impl<
    T: TensorStructure,
    S,
    K: Display + Debug,
    FK: Display + Debug,
    Str: TensorScalarStore<Tensor = T, Scalar = S>,
    Aind: AbsInd,
> Network<Str, K, FK, Aind>
where
    T::Slot: IsAbstractSlot<Aind = Aind>,
{
    pub fn validate(&self)
    where
        K: TensorStructure,
    {
        for (n, _neigh, v) in self.graph.graph.iter_nodes() {
            match v {
                NetworkNode::Leaf(NetworkLeaf::LibraryKey { key, .. }) => {
                    let reps = self
                        .graph
                        .slots(n)
                        .into_iter()
                        .map(|s| s.rep())
                        .collect::<Vec<_>>();
                    // let p = Permutation::sort(&reps);

                    let n_reps = key
                        .canonical()
                        .external_reps_iter()
                        .map(|r| r.to_lib())
                        .collect::<Vec<_>>();
                    // let q = Permutation::sort(&n_reps);
                    // println!("p{p}q{q}");
                    assert_eq!(n_reps, reps);
                }
                NetworkNode::Leaf(NetworkLeaf::LocalTensor(k)) => {
                    let reps = self
                        .graph
                        .slots(n)
                        .into_iter()
                        .map(|s| s.rep())
                        .collect::<Vec<_>>();
                    let n_reps = self
                        .store
                        .get_tensor(*k)
                        .external_reps_iter()
                        .map(|r| r.to_lib())
                        .collect::<Vec<_>>();
                    assert_eq!(n_reps, reps);
                }
                _ => {}
            }
        }
    }

    #[allow(clippy::result_large_err, clippy::type_complexity)]
    /// Inspects the single final graph node without materializing library keys
    /// or lazy tensor sums.
    ///
    /// Local tensors include their graph-facing slot order. Library leaves are
    /// returned as [`TensorOrScalarOrKey::Key`], while unmaterialized tensor
    /// sums and scaled tensors are rejected; use [`Self::result_tensor`] to
    /// materialize those forms.
    ///
    /// # Errors
    ///
    /// Returns a graph-completeness error when no unique final node exists, an
    /// internal contraction edge remains, or the final node is not a supported
    /// value. Calling this after a bounded [`Steps`] execution commonly returns
    /// such an error.
    pub fn result(
        &self,
    ) -> Result<
        ExecutionResult<TensorOrScalarOrKey<&T, &S, &Canonicalized<K>, Aind>>,
        TensorNetworkError<K, FK>,
    >
    where
        FK: Clone,
    {
        let (node, nid, graph_slots) = self.graph.result()?;

        match node {
            NetworkNode::Leaf(l) => match l {
                NetworkLeaf::LibraryKey { key, .. } => {
                    Ok(ExecutionResult::Val(TensorOrScalarOrKey::Key {
                        key,
                        nodeid: nid,
                    }))
                }
                NetworkLeaf::LocalTensor(t) => {
                    Ok(ExecutionResult::Val(TensorOrScalarOrKey::Tensor {
                        tensor: self.store.get_tensor(*t),
                        graph_slots,
                    }))
                }
                NetworkLeaf::TensorSum(_) => Err(TensorNetworkError::Other(eyre!(
                    "result is an unmaterialized tensor sum"
                ))),
                NetworkLeaf::ScaledTensor(_) => Err(TensorNetworkError::Other(eyre!(
                    "result is an unmaterialized scaled tensor"
                ))),
                NetworkLeaf::ScaledTensorSum(_) => Err(TensorNetworkError::Other(eyre!(
                    "result is an unmaterialized scaled tensor sum"
                ))),
                NetworkLeaf::Scalar(t) => Ok(ExecutionResult::Val(TensorOrScalarOrKey::Scalar(
                    self.store.get_scalar_ref(*t),
                ))),
            },
            NetworkNode::Op(o) => match o {
                NetworkOp::Product => Ok(ExecutionResult::One),
                NetworkOp::Sum => Ok(ExecutionResult::Zero),
                o => Err(TensorNetworkError::InvalidResultNode(NetworkNode::Op(
                    o.clone(),
                ))),
            },
        }
    }

    #[allow(clippy::result_large_err)]
    /// Extracts the final value as a tensor, materializing it when necessary.
    ///
    /// A local tensor is borrowed. Library keys, lazy/scaled tensor terms, and
    /// scalar promotion produce an owned value inside the returned [`Cow`]. The
    /// tensor's own structure defines component coordinate order; the last
    /// coordinate varies fastest for the default row-major structures.
    ///
    /// # Errors
    ///
    /// Propagates graph-completeness and library-resolution failures. It also
    /// reports scalar multiplication or summation failures encountered while
    /// materializing lazy terms.
    pub fn result_tensor<'a, LT, L: Library<T::Structure, Key = K, Value = Canonicalized<LT>>>(
        &'a self,
        lib: &L,
    ) -> Result<ExecutionResult<Cow<'a, T>>, TensorNetworkError<K, FK>>
    where
        S: 'a,
        T: Clone
            + ScalarTensor
            + HasStructure
            + Ref
            + FastTensorSum
            + ScalarMul<S, Output = T>
            + for<'b> AddAssign<<T as Ref>::Ref<'b>>,
        S: Clone + Into<T::Scalar>,
        K: Display + Debug,
        FK: Display + Debug + Clone,
        LT: Clone + LibraryTensor<WithIndices = T>,
        T: ApplyPendingIndexPermutation<Output = T>,
        <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
            IsAbstractSlot<Aind = Aind>,
    {
        let scaled_tensor_owned = |term: &ScaledTensorRef| -> Result<T, TensorNetworkError<K, FK>> {
            let tensor = self.store.get_tensor(term.tensor);
            match term.scale {
                Some(scalar) => tensor
                    .scalar_mul(self.store.get_scalar_ref(scalar))
                    .ok_or(TensorNetworkError::FailedScalarMul),
                None => Ok(tensor.clone()),
            }
        };

        let scaled_tensors_owned =
            |terms: &[ScaledTensorRef]| -> Result<T, TensorNetworkError<K, FK>> {
                let materialized = terms
                    .iter()
                    .map(scaled_tensor_owned)
                    .collect::<Result<Vec<_>, _>>()?;
                if let Some(result) = {
                    let refs = materialized.iter().collect::<Vec<_>>();
                    T::fast_tensor_sum(&refs, None)
                } {
                    return Ok(result);
                }
                Ok(balanced_ref_sum(materialized, None))
            };

        let (node, nodeid, _) = self.graph.result()?;
        if let NetworkNode::Leaf(leaf) = node {
            match leaf {
                NetworkLeaf::TensorSum(indices) => {
                    let terms = indices
                        .iter()
                        .copied()
                        .map(ScaledTensorRef::tensor)
                        .collect::<Vec<_>>();
                    return Ok(ExecutionResult::Val(Cow::Owned(scaled_tensors_owned(
                        &terms,
                    )?)));
                }
                NetworkLeaf::ScaledTensor(term) => {
                    return Ok(ExecutionResult::Val(Cow::Owned(scaled_tensor_owned(term)?)));
                }
                NetworkLeaf::ScaledTensorSum(terms) => {
                    return Ok(ExecutionResult::Val(Cow::Owned(scaled_tensors_owned(
                        terms,
                    )?)));
                }
                NetworkLeaf::LibraryKey { .. } => {
                    let less = self.graph.get_lib_data(lib, nodeid)?;
                    return Ok(ExecutionResult::Val(Cow::Owned(less)));
                }
                NetworkLeaf::LocalTensor(_) | NetworkLeaf::Scalar(_) => {}
            }
        }

        Ok(match self.result()? {
            ExecutionResult::One => ExecutionResult::One,
            ExecutionResult::Zero => ExecutionResult::Zero,
            ExecutionResult::Val(v) => ExecutionResult::Val(match v {
                TensorOrScalarOrKey::Tensor { tensor, .. } => Cow::Borrowed(tensor),
                TensorOrScalarOrKey::Scalar(s) => Cow::Owned(T::new_scalar(s.clone().into())),
                TensorOrScalarOrKey::Key { nodeid, .. } => {
                    let less = self.graph.get_lib_data(lib, nodeid)?;

                    Cow::Owned(less)
                }
            }),
        })
    }

    #[allow(clippy::result_large_err)]
    /// Extracts the final value as a scalar.
    ///
    /// Stored scalars are borrowed. Scalar tensors and lazy/scaled tensor sums
    /// are converted to an owned scalar. A remaining library key is not looked
    /// up by this accessor and returns [`TensorNetworkError::NoScalar`].
    ///
    /// # Errors
    ///
    /// Returns [`TensorNetworkError::NoScalar`] for a non-scalar tensor or an
    /// unresolved library key and propagates graph-completeness or arithmetic
    /// errors from lazy result materialization.
    pub fn result_scalar<'a>(
        &'a self,
    ) -> Result<ExecutionResult<Cow<'a, S>>, TensorNetworkError<K, FK>>
    where
        T: Clone + ScalarTensor + 'a,
        T::Scalar: Into<S>,
        K: Display,
        FK: Display + Clone,
        S: Clone
            + Ref
            + for<'b> AddAssign<<S as Ref>::Ref<'b>>
            + for<'b> MulAssign<<S as Ref>::Ref<'b>>,
    {
        let (node, _, _) = self.graph.result()?;
        if let NetworkNode::Leaf(leaf) = node {
            return leaf
                .result_scalar(
                    |tensor| self.store.get_tensor(tensor),
                    |scalar| self.store.get_scalar_ref(scalar),
                )
                .ok_or(TensorNetworkError::NoScalar);
        }

        Ok(match self.result()? {
            ExecutionResult::One => ExecutionResult::One,
            ExecutionResult::Zero => ExecutionResult::Zero,
            ExecutionResult::Val(v) => ExecutionResult::Val(match v {
                TensorOrScalarOrKey::Tensor { tensor: t, .. } => Cow::Owned(
                    t.clone()
                        .scalar()
                        .ok_or(TensorNetworkError::NoScalar)?
                        .into(),
                ),
                TensorOrScalarOrKey::Scalar(s) => Cow::Borrowed(s),
                TensorOrScalarOrKey::Key { .. } => return Err(TensorNetworkError::NoScalar),
            }),
        })
    }

    pub fn cast<U>(self) -> Network<Str::Store<U, S>, K, FK, Aind>
    where
        K: Clone,
        FK: Clone,
        T: CastStructure<U> + HasStructure,
        T::Structure: TensorStructure,
        U: HasStructure,
        U::Structure: From<T::Structure> + TensorStructure<Slot = T::Slot>,
    {
        self.map(|a| a, |t| t.cast_structure())
    }
}

pub trait StructureLessDisplay {
    fn display(&self) -> String {
        String::new()
    }
}

impl<S: HasName> StructureLessDisplay for S
where
    S::Args: StructureLessDisplay,
    S::Name: Display,
{
    fn display(&self) -> String {
        format!(
            "{}({})",
            self.name().map(|t| t.to_string()).unwrap_or_default(),
            self.args().map(|t| t.display()).unwrap_or_default()
        )
    }
}

impl<S, K: Display + Debug, FK: Display + Debug, Aind: AbsInd> Network<S, K, FK, Aind> {
    pub fn dot(&self) -> std::string::String {
        self.graph.dot()
    }

    pub fn dot_pretty(&self) -> std::string::String
    where
        S: TensorScalarStore,
        S::Scalar: Display,
        K: StructureLessDisplay,
        S::Tensor: StructureLessDisplay,
    {
        self.graph.dot_impl(
            |i| {
                let ss = &self.store.get_scalar(i);
                format!("{}:{}", i, ss)
            },
            |k| k.display(),
            |t| {
                let tt = &self.store.get_tensor(t);
                tt.display()
            },
            |fk| fk.to_string(),
        )
    }
}

impl<T, S, FK: Debug, K: Debug, Aind: AbsInd> Network<NetworkStore<T, S>, K, FK, Aind> {
    pub fn dot_display_impl(
        &self,
        scalar_disp: impl Fn(&S) -> String,
        library_disp: impl Fn(&K) -> Option<String>,
        tensor_disp: impl Fn(&T) -> String,
        function_disp: impl Fn(&FK) -> String,
    ) -> std::string::String {
        self.graph.graph.dot_impl(
            &self.graph.graph.full_filter(),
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
                        // if let Ok(v) = lib.get(l) {
                        Some(format!("label = \"L:{}\"", library_disp(key.canonical())?))
                        // } else {
                        // None
                        // }
                    }
                    NetworkLeaf::LocalTensor(l) => Some(format!(
                        "label = \"T:{}\"",
                        tensor_disp(self.store.get_tensor(*l))
                    )),
                    NetworkLeaf::TensorSum(terms) => {
                        Some(format!("label = \"TS:{}\"", terms.len()))
                    }
                    NetworkLeaf::ScaledTensor(term) => Some(match term.scale {
                        Some(scalar) => format!(
                            "label = \"TT:{}*{}\"",
                            tensor_disp(self.store.get_tensor(term.tensor)),
                            scalar.display_with(|index| scalar_disp(self.store.get_scalar(index)))
                        ),
                        None => format!(
                            "label = \"TT:{}\"",
                            tensor_disp(self.store.get_tensor(term.tensor))
                        ),
                    }),
                    NetworkLeaf::ScaledTensorSum(terms) => {
                        Some(format!("label = \"TTS:{}\"", terms.len()))
                    }
                    NetworkLeaf::Scalar(s) => Some(format!(
                        "label = \"S:{}\"",
                        s.display_with(|index| scalar_disp(self.store.get_scalar(index)))
                    )),
                },
                NetworkNode::Op(o) => {
                    Some(format!("label = \"{}\"", o.display_with(&function_disp)))
                }
            },
        )
        // self.graph.dot()
    }
}

// use log::trace;
#[cfg(feature = "symbolica")]
pub mod parsing;
// use log::trace;
pub mod contract;
pub use contract::{
    ContractScalars, ContractionOrder, ContractionStrategy, Incremental, MinDagWork,
    MinIntermediateCost, MinResultRank, ProductComponents, ProductContraction, ProductFactors,
    SmallestDegree,
};
mod factorized;
pub use factorized::{
    FactorAxis, FactorizedError, FactorizedLayout, FactorizedProduct, FactorizedResult,
};
mod plan;
pub use plan::{ExecutionPlan, OperandId, ProductPairs};
use plan::{GraphStructure, PlannedOperation};
/// Schedules ready expression-graph operations during in-place execution.
///
/// This is the graph-level policy. `execute_all` repeatedly discovers
/// operations whose children are values, delegates each product's pair choice
/// to `C`, and replaces completed subgraphs. It does not create a durable plan:
/// scheduling is recomputed from the graph as it is rewritten. To reuse the
/// schedule and pair choices of a [`Sequential`] execution, record an
/// [`ExecutionPlan`] with [`Network::execute_recorded`].
pub trait ExecutionStrategy<E, FL, L, K, FK, Aind>
where
    E: ExecuteOp<FL, L, K, FK, Aind>,
{
    /// Rewrites ready operations according to this strategy's stopping rule.
    ///
    /// Full strategies normally run until no ready operation remains. Bounded
    /// strategies such as [`Steps`] intentionally may leave several nodes.
    #[allow(clippy::result_large_err)]
    fn execute_all<C: ContractionStrategy<E, L, K, FK, Aind>>(
        executor: &mut E,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        fnlib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display;
}

fn first_executable_operation<K, FK, Aind>(
    graph: &mut NetworkGraph<K, FK, Aind>,
) -> Option<NetworkOperation<FK>>
where
    K: Debug,
    FK: Clone + Debug,
    Aind: AbsInd,
{
    graph.cache_expr_tree_roots();
    graph.ready_operation_ref().map(|op_ref| (&op_ref).into())
}

#[allow(clippy::result_large_err)]
fn collapse_operation_subgraph<E, FL, L, K, FK, Aind>(
    executor: &E,
    graph: &mut NetworkGraph<K, FK, Aind>,
    operation: &NetworkOperation<FK>,
    replacement: NetworkLeaf<K, Aind>,
) -> Result<(), TensorNetworkError<K, FK>>
where
    E: ExecuteOp<FL, L, K, FK, Aind>,
    K: Debug + Display,
    FK: Debug + Display,
    Aind: AbsInd,
{
    let mut ignored: SuBitGraph = graph.graph.empty_subgraph();
    let node = graph
        .identify_subgraph_nodes_without_deleting_self_edges(
            operation.hedges(),
            NetworkNode::Leaf(replacement),
            &mut ignored,
        )
        .ok_or_else(|| {
            TensorNetworkError::Other(eyre!("ready operation subgraph did not contain any nodes"))
        })?;
    executor.set_stored_leaf_order(graph, node, Some(&ignored))?;
    graph.finish_deferred_node_identifications();
    if !ignored.is_empty() {
        graph.delete(&ignored);
    }
    Ok(())
}

#[allow(clippy::result_large_err)]
fn execute_operation_in_place<C, E, FL, L, K, FK, Aind>(
    executor: &mut E,
    graph: &mut NetworkGraph<K, FK, Aind>,
    operation: &NetworkOperation<FK>,
    lib: &L,
    fnlib: &FL,
    ignored: &mut SuBitGraph,
) -> Result<bool, TensorNetworkError<K, FK>>
where
    C: ContractionStrategy<E, L, K, FK, Aind>,
    E: ExecuteOp<FL, L, K, FK, Aind>,
    K: Clone + Debug + Display,
    FK: Clone + Debug + Display,
    Aind: AbsInd,
{
    if matches!(operation.op(), NetworkOp::Product)
        && <C as ContractionStrategy<E, L, K, FK, Aind>>::SUPPORTS_PARTIAL_GRAPH_REWRITE
    {
        // Node identifications preserve hedge IDs until the execution wave
        // deletes its deferred internal edges. Follow the operation root through
        // that identification so the default partial-strategy hook can install
        // a complete stored leaf without knowing the executor's function library.
        let root_hedge = graph
            .graph
            .iter_crown(operation.op_node())
            .next()
            .ok_or_else(|| {
                TensorNetworkError::Other(eyre!("ready product operation has no root incidence"))
            })?;
        let progressed = C::contract_product_in_place(executor, graph, operation, lib, ignored)?;
        if progressed {
            let node = graph.graph.node_id(root_hedge);
            if matches!(graph.graph[node], NetworkNode::Leaf(_)) {
                executor.set_stored_leaf_order(graph, node, Some(ignored))?;
            }
        }
        return Ok(progressed);
    }

    let replacement = executor.execute::<C>(graph, operation, lib, fnlib, None, None)?;
    let node = graph
        .identify_subgraph_nodes_without_deleting_self_edges(
            operation.hedges(),
            NetworkNode::Leaf(replacement),
            ignored,
        )
        .ok_or_else(|| {
            TensorNetworkError::Other(eyre!("ready operation subgraph did not contain any nodes"))
        })?;
    executor.set_stored_leaf_order(graph, node, Some(ignored))?;
    graph.finish_deferred_node_identifications();
    Ok(true)
}

fn plan_ready_operation_batch<K, FK, Aind>(
    graph: &mut NetworkGraph<K, FK, Aind>,
    ignored: &SuBitGraph,
) -> Vec<NetworkOperation<FK>>
where
    K: Debug,
    FK: Clone + Debug,
    Aind: AbsInd,
{
    let _span = profile::span(Timer::ExecuteFindReady);
    let rerooted = {
        let _span = profile::span(Timer::ExecuteCacheRoots);
        graph.cache_expr_tree_roots_ignoring(ignored)
    };
    let planned = {
        let _span = profile::span(Timer::ExecuteReadyBatch);
        graph.ready_operations_from_tree_ignoring(ignored)
    };
    let batch_len = planned.len();
    let batch_subgraph_hedges = if profile::enabled() && profile::verbose() {
        planned.iter().map(|op| op.hedges().len()).sum::<usize>()
    } else {
        0
    };

    if profile::enabled() && profile::verbose() {
        eprintln!(
            "spenso_profile execute.plan graph_nodes={} graph_hedges={} ignored_hedges={} rerooted={} ready_batch={} batch_subgraph_hedges={}",
            graph.graph.n_live(),
            graph.graph.n_hedges(),
            ignored.n_included(),
            rerooted,
            batch_len,
            batch_subgraph_hedges,
        );
    }

    planned
}

fn log_sum_add(
    sum_start: Option<std::time::Instant>,
    done: usize,
    total: usize,
    add_start: std::time::Instant,
) {
    if let Some(sum_start) = sum_start {
        let add_elapsed = add_start.elapsed();
        if add_elapsed.as_millis() >= 1_000 || done <= 8 || done.is_multiple_of(16) {
            eprintln!(
                "spenso_profile execute.sum_progress done={} total={} add_ms={:.3} elapsed_ms={:.3}",
                done,
                total,
                add_elapsed.as_secs_f64() * 1000.0,
                sum_start.elapsed().as_secs_f64() * 1000.0,
            );
        }
    }
}

#[cfg(feature = "symbolica")]
#[derive(Clone, Copy, Debug, Default)]
struct AtomSumShapeStats {
    logical_entries: usize,
    entries: usize,
    zero_entries: usize,
    top_level_sum_entries: usize,
    total_terms: usize,
    max_terms: usize,
    total_bytes: usize,
    max_bytes: usize,
}

#[cfg(feature = "symbolica")]
impl AtomSumShapeStats {
    fn observe_atom(&mut self, atom: AtomView<'_>, include_bytes: bool) -> (usize, usize) {
        let terms = atom.nterms();
        self.entries += 1;
        self.zero_entries += usize::from(atom.is_zero());
        self.top_level_sum_entries += usize::from(matches!(atom, AtomView::Add(_)));
        self.total_terms += terms;
        self.max_terms = self.max_terms.max(terms);
        let bytes = if include_bytes {
            let bytes = atom.get_byte_size();
            self.total_bytes += bytes;
            self.max_bytes = self.max_bytes.max(bytes);
            bytes
        } else {
            0
        };
        (terms, bytes)
    }

    fn merge(&mut self, other: Self) {
        self.logical_entries += other.logical_entries;
        self.entries += other.entries;
        self.zero_entries += other.zero_entries;
        self.top_level_sum_entries += other.top_level_sum_entries;
        self.total_terms += other.total_terms;
        self.max_terms = self.max_terms.max(other.max_terms);
        self.total_bytes += other.total_bytes;
        self.max_bytes = self.max_bytes.max(other.max_bytes);
    }
}

#[cfg(feature = "symbolica")]
trait AtomEntryShape {
    fn observe_atom_shape(self, stats: &mut AtomSumShapeStats, include_bytes: bool);
}

#[cfg(feature = "symbolica")]
impl AtomEntryShape for AtomView<'_> {
    fn observe_atom_shape(self, stats: &mut AtomSumShapeStats, include_bytes: bool) {
        stats.observe_atom(self, include_bytes);
    }
}

#[cfg(feature = "symbolica")]
impl<T> AtomEntryShape for AtomViewOrConcrete<'_, T> {
    fn observe_atom_shape(self, stats: &mut AtomSumShapeStats, include_bytes: bool) {
        if let AtomViewOrConcrete::Atom(atom) = self {
            stats.observe_atom(atom, include_bytes);
        }
    }
}

#[cfg(feature = "symbolica")]
impl<T> AtomEntryShape for &T {
    fn observe_atom_shape(self, _stats: &mut AtomSumShapeStats, _include_bytes: bool) {}
}

#[cfg(feature = "symbolica")]
impl<T> AtomEntryShape for RealOrComplexRef<'_, T> {
    fn observe_atom_shape(self, _stats: &mut AtomSumShapeStats, _include_bytes: bool) {}
}

#[cfg(feature = "symbolica")]
trait AtomSumShapeDiagnostics {
    fn atom_sum_shape_stats(&self, include_bytes: bool) -> AtomSumShapeStats;
}

#[cfg(not(feature = "symbolica"))]
trait AtomSumShapeDiagnostics {}

#[cfg(not(feature = "symbolica"))]
impl<T> AtomSumShapeDiagnostics for T {}

#[cfg(feature = "symbolica")]
impl<T> AtomSumShapeDiagnostics for T
where
    T: HasStructure + IteratableTensor,
    for<'a> T::Data<'a>: AtomEntryShape,
{
    fn atom_sum_shape_stats(&self, include_bytes: bool) -> AtomSumShapeStats {
        let mut stats = AtomSumShapeStats {
            logical_entries: self.structure().size().unwrap_or(0),
            ..Default::default()
        };
        for (_, entry) in self.iter_flat() {
            entry.observe_atom_shape(&mut stats, include_bytes);
        }
        stats
    }
}

#[cfg(feature = "symbolica")]
fn scalar_atom_sum_shape_stats<S: 'static>(
    scalar: &S,
    include_bytes: bool,
) -> Option<AtomSumShapeStats> {
    let atom = (scalar as &dyn std::any::Any).downcast_ref::<Atom>()?;
    let mut stats = AtomSumShapeStats {
        logical_entries: 1,
        ..Default::default()
    };
    stats.observe_atom(atom.as_view(), include_bytes);
    Some(stats)
}

#[cfg(feature = "symbolica")]
fn log_sum_leaf_atom_shapes<K, FK, Aind, Store, LT, L>(
    store: &Store,
    graph: &NetworkGraph<K, FK, Aind>,
    targets: &[(NodeIndex, &NetworkLeaf<K, Aind>)],
    lib: &L,
) where
    Store: NetworkStoreAccess,
    Store::Scalar: 'static,
    Store::Tensor: AtomSumShapeDiagnostics + From<LT::WithIndices> + HasStructure,
    LT: LibraryTensor + Clone,
    L: Library<<Store::Tensor as HasStructure>::Structure, Key = K, Value = Canonicalized<LT>>,
    K: Display + Debug,
    FK: Display + Debug,
    Aind: AbsInd,
    LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
    <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
{
    let include_bytes = profile::atom_bytes();
    let mut leaf_stats = Vec::new();
    for (offset, (node_id, leaf)) in targets.iter().enumerate() {
        let (kind, stats) = match leaf {
            NetworkLeaf::Scalar(index) => (
                "scalar",
                scalar_atom_sum_shape_stats(store.scalar_ref(*index), include_bytes)
                    .unwrap_or_default(),
            ),
            NetworkLeaf::LocalTensor(index) => (
                "tensor",
                store.tensor(*index).atom_sum_shape_stats(include_bytes),
            ),
            NetworkLeaf::TensorSum(indices) => {
                let mut stats = AtomSumShapeStats::default();
                for index in indices {
                    stats.merge(store.tensor(*index).atom_sum_shape_stats(include_bytes));
                }
                ("tensor_sum", stats)
            }
            NetworkLeaf::ScaledTensor(term) => {
                let mut stats = store
                    .tensor(term.tensor)
                    .atom_sum_shape_stats(include_bytes);
                if let Some(scalar) = term.scale {
                    stats.merge(
                        scalar_atom_sum_shape_stats(store.scalar_ref(scalar), include_bytes)
                            .unwrap_or_default(),
                    );
                }
                ("scaled_tensor", stats)
            }
            NetworkLeaf::ScaledTensorSum(terms) => {
                let mut stats = AtomSumShapeStats::default();
                for term in terms {
                    stats.merge(
                        store
                            .tensor(term.tensor)
                            .atom_sum_shape_stats(include_bytes),
                    );
                    if let Some(scalar) = term.scale {
                        stats.merge(
                            scalar_atom_sum_shape_stats(store.scalar_ref(scalar), include_bytes)
                                .unwrap_or_default(),
                        );
                    }
                }
                ("scaled_tensor_sum", stats)
            }
            NetworkLeaf::LibraryKey { .. } => {
                let stats = graph
                    .get_lib_data::<_, LT, L>(lib, *node_id)
                    .map(|data| Store::Tensor::from(data).atom_sum_shape_stats(include_bytes))
                    .unwrap_or_default();
                ("library", stats)
            }
        };
        leaf_stats.push((offset, kind, stats));
    }

    let inspected_atom_leaves = leaf_stats
        .iter()
        .filter(|(_, _, stats)| stats.entries > 0)
        .count();
    let leaves_with_top_level_sums = leaf_stats
        .iter()
        .filter(|(_, _, stats)| stats.top_level_sum_entries > 0)
        .count();
    let atom_entries = leaf_stats
        .iter()
        .map(|(_, _, stats)| stats.entries)
        .sum::<usize>();
    let logical_entries = leaf_stats
        .iter()
        .map(|(_, _, stats)| stats.logical_entries)
        .sum::<usize>();
    let zero_entries = leaf_stats
        .iter()
        .map(|(_, _, stats)| stats.zero_entries)
        .sum::<usize>();
    let structural_zero_entries = logical_entries.saturating_sub(atom_entries);
    let nonzero_entries = atom_entries.saturating_sub(zero_entries);
    let nonzero_density = if logical_entries == 0 {
        0.0
    } else {
        nonzero_entries as f64 / logical_entries as f64
    };
    let top_level_sum_entries = leaf_stats
        .iter()
        .map(|(_, _, stats)| stats.top_level_sum_entries)
        .sum::<usize>();
    let total_terms = leaf_stats
        .iter()
        .map(|(_, _, stats)| stats.total_terms)
        .sum::<usize>();
    let max_terms = leaf_stats
        .iter()
        .map(|(_, _, stats)| stats.max_terms)
        .max()
        .unwrap_or(0);
    let total_bytes = leaf_stats
        .iter()
        .map(|(_, _, stats)| stats.total_bytes)
        .sum::<usize>();
    let max_bytes = leaf_stats
        .iter()
        .map(|(_, _, stats)| stats.max_bytes)
        .max()
        .unwrap_or(0);

    eprintln!(
        "spenso_profile execute.sum_atom_leaves leaves={} inspected_atom_leaves={} leaves_with_top_level_sums={} logical_entries={} atom_entries={} zero_entries={} structural_zero_entries={} nonzero_entries={} nonzero_density={:.6} top_level_sum_entries={} total_terms={} max_terms={} bytes_enabled={} total_bytes={} max_bytes={}",
        targets.len(),
        inspected_atom_leaves,
        leaves_with_top_level_sums,
        logical_entries,
        atom_entries,
        zero_entries,
        structural_zero_entries,
        nonzero_entries,
        nonzero_density,
        top_level_sum_entries,
        total_terms,
        max_terms,
        include_bytes,
        total_bytes,
        max_bytes,
    );

    leaf_stats.sort_by_key(|(_, _, stats)| {
        std::cmp::Reverse((
            stats.total_bytes,
            stats.total_terms,
            stats.entries.saturating_sub(stats.zero_entries),
            stats.top_level_sum_entries,
        ))
    });
    for (rank, (offset, kind, stats)) in leaf_stats
        .into_iter()
        .filter(|(_, _, stats)| stats.entries > 0)
        .take(8)
        .enumerate()
    {
        let structural_zero_entries = stats.logical_entries.saturating_sub(stats.entries);
        let nonzero_entries = stats.entries.saturating_sub(stats.zero_entries);
        let nonzero_density = if stats.logical_entries == 0 {
            0.0
        } else {
            nonzero_entries as f64 / stats.logical_entries as f64
        };
        eprintln!(
            "spenso_profile execute.sum_atom_leaf rank={} leaf={} kind={} logical_entries={} atom_entries={} zero_entries={} structural_zero_entries={} nonzero_entries={} nonzero_density={:.6} top_level_sum_entries={} total_terms={} max_terms={} bytes_enabled={} total_bytes={} max_bytes={}",
            rank,
            offset,
            kind,
            stats.logical_entries,
            stats.entries,
            stats.zero_entries,
            structural_zero_entries,
            nonzero_entries,
            nonzero_density,
            stats.top_level_sum_entries,
            stats.total_terms,
            stats.max_terms,
            include_bytes,
            stats.total_bytes,
            stats.max_bytes,
        );
    }
}

fn balanced_ref_sum<T>(mut terms: Vec<T>, sum_start: Option<std::time::Instant>) -> T
where
    T: Ref + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
{
    debug_assert!(!terms.is_empty());

    let total = terms.len();
    let mut done = 1usize;
    while terms.len() > 1 {
        let mut next = Vec::with_capacity(terms.len().div_ceil(2));
        let mut iter = terms.into_iter();

        while let Some(mut lhs) = iter.next() {
            if let Some(rhs) = iter.next() {
                let add_start = std::time::Instant::now();
                lhs += rhs.refer();
                done += 1;
                log_sum_add(sum_start, done, total, add_start);
            }
            next.push(lhs);
        }

        terms = next;
    }

    terms.pop().expect("balanced sum has at least one term")
}

fn try_balanced_scalar_sum<K, Aind, Store>(
    store: &mut Store,
    targets: &[(NodeIndex, &NetworkLeaf<K, Aind>)],
    sum_start: Option<std::time::Instant>,
) -> Option<NetworkLeaf<K, Aind>>
where
    Store: NetworkStoreAccess,
    Store::Tensor: HasStructure + Clone,
    Store::Scalar: Clone
        + Ref
        + From<<Store::Tensor as HasStructure>::Scalar>
        + for<'a> AddAssign<<Store::Scalar as Ref>::Ref<'a>>
        + for<'a> MulAssign<<Store::Scalar as Ref>::Ref<'a>>,
{
    if Store::Tensor::PRESERVE_SCALAR_METADATA
        && targets
            .iter()
            .any(|(_, leaf)| !matches!(leaf, NetworkLeaf::Scalar(_)))
    {
        return None;
    }
    // Fully contracted tensors can retain lazy sum and coefficient wrappers.
    // Check every component before doing scalar algebra or modifying the store.
    if !targets.iter().all(|(_, leaf)| match leaf {
        NetworkLeaf::Scalar(_) => true,
        NetworkLeaf::LocalTensor(index) => store.tensor(*index).scalar_ref().is_some(),
        NetworkLeaf::TensorSum(indices) => indices
            .iter()
            .all(|index| store.tensor(*index).scalar_ref().is_some()),
        NetworkLeaf::ScaledTensor(term) => store.tensor(term.tensor).scalar_ref().is_some(),
        NetworkLeaf::ScaledTensorSum(terms) => terms
            .iter()
            .all(|term| store.tensor(term.tensor).scalar_ref().is_some()),
        NetworkLeaf::LibraryKey { .. } => false,
    }) {
        return None;
    }

    let mut terms = Vec::with_capacity(targets.len());
    // Closed contractions may retain lazy tensor leaves. Extract their scalar
    // entries before addition, independently of which kind of leaf comes first.
    for (_, leaf) in targets {
        match leaf.result_scalar(
            |tensor| store.tensor(tensor),
            |scalar| store.scalar_ref(scalar),
        )? {
            ExecutionResult::Val(value) => terms.push(value.into_owned()),
            ExecutionResult::Zero => {}
            ExecutionResult::One => unreachable!("leaf conversion does not produce implicit one"),
        }
    }

    if terms.is_empty() {
        return None;
    }
    let result = balanced_ref_sum(terms, sum_start);
    Some(NetworkLeaf::Scalar(store.push_scalar(result).into()))
}

fn try_balanced_tensor_sum<K, FK, Aind, Store, LT, L>(
    store: &mut Store,
    graph: &NetworkGraph<K, FK, Aind>,
    targets: &[(NodeIndex, &NetworkLeaf<K, Aind>)],
    lib: &L,
    sum_start: Option<std::time::Instant>,
) -> Option<NetworkLeaf<K, Aind>>
where
    Store: NetworkStoreAccess,
    Store::Tensor: HasStructure
        + ScalarTensor
        + TensorStructure
        + Clone
        + Ref
        + FastTensorSum
        + AtomSumShapeDiagnostics
        + From<LT::WithIndices>
        + ScalarMul<Store::Scalar, Output = Store::Tensor>
        + for<'a> AddAssign<<Store::Tensor as Ref>::Ref<'a>>,
    Store::Scalar: Clone + Into<<Store::Tensor as HasStructure>::Scalar> + 'static,
    LT: LibraryTensor + Clone,
    L: Library<<Store::Tensor as HasStructure>::Structure, Key = K, Value = Canonicalized<LT>>,
    K: Display + Debug,
    FK: Display + Debug,
    Aind: AbsInd,
    LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
    <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
{
    let mut terms = Vec::with_capacity(targets.len());
    for (node_id, leaf) in targets {
        match leaf {
            NetworkLeaf::Scalar(index) => {
                if !Store::Tensor::PRESERVE_SCALAR_METADATA {
                    return None;
                }
                let scalar = Store::Tensor::new_scalar(store.scalar_ref(*index).clone().into());
                terms.push(ScaledTensorRef::tensor(store.push_tensor(scalar)));
            }
            NetworkLeaf::LocalTensor(index) => {
                terms.push(ScaledTensorRef::tensor(*index));
            }
            NetworkLeaf::TensorSum(indices) => {
                for index in indices {
                    terms.push(ScaledTensorRef::tensor(*index));
                }
            }
            NetworkLeaf::ScaledTensor(term) => terms.push(term.clone()),
            NetworkLeaf::ScaledTensorSum(indices) => terms.extend(indices.iter().cloned()),
            NetworkLeaf::LibraryKey { .. } => {
                let tensor =
                    Store::Tensor::from(graph.get_lib_data::<_, LT, L>(lib, *node_id).ok()?);
                terms.push(ScaledTensorRef::tensor(store.push_tensor(tensor)));
            }
        }
    }

    let all_scalar_terms = terms
        .iter()
        .all(|term| store.tensor(term.tensor).scalar_ref().is_some());
    let keep_lazy = !all_scalar_terms
        && terms.len() >= MIN_LAZY_TENSOR_SUM_TERMS
        && (profile::lazy_tensor_sums() || {
            #[cfg(feature = "symbolica")]
            {
                // Broadcasting a scalar coefficient into every component can
                // make a small factored sum enormous before external tensors
                // reduce its rank. Keep those coefficients outside the tensor
                // until contraction, while still materializing small sums.
                let mut estimated_bytes = 0usize;
                terms.iter().any(|term| {
                    let shape = store.tensor(term.tensor).atom_sum_shape_stats(true);
                    let scalar_bytes = term
                        .scale
                        .and_then(|scale| {
                            scalar_atom_sum_shape_stats(store.scalar_ref(scale), true)
                        })
                        .map_or(0, |shape| shape.total_bytes);
                    estimated_bytes = estimated_bytes
                        .saturating_add(shape.total_bytes)
                        .saturating_add(
                            shape
                                .entries
                                .saturating_sub(shape.zero_entries)
                                .saturating_mul(scalar_bytes),
                        );
                    estimated_bytes >= MAX_EAGER_TENSOR_SUM_BYTES
                })
            }
            #[cfg(not(feature = "symbolica"))]
            false
        });

    if profile::enabled()
        && (keep_lazy || targets.len() > LARGE_SUM_PROFILE_THRESHOLD || profile::verbose())
    {
        eprintln!(
            "spenso_profile execute.sum_tensor_mode leaves={} terms={} mode={}",
            targets.len(),
            terms.len(),
            if keep_lazy { "lazy" } else { "materialized" },
        );
    }

    if !keep_lazy {
        Some(materialize_scaled_tensors(store, &terms, sum_start))
    } else {
        Some(scaled_tensor_sum_leaf(&terms))
    }
}

fn scaled_tensor_sum_leaf<K, Aind>(terms: &[ScaledTensorRef]) -> NetworkLeaf<K, Aind> {
    debug_assert!(!terms.is_empty());

    if terms.len() == 1 {
        let term = terms[0].clone();
        return match term.scale {
            Some(_) => NetworkLeaf::ScaledTensor(term),
            None => NetworkLeaf::LocalTensor(term.tensor),
        };
    }

    if terms.iter().all(|term| term.scale.is_none()) {
        NetworkLeaf::TensorSum(terms.iter().map(|term| term.tensor).collect())
    } else {
        NetworkLeaf::ScaledTensorSum(terms.to_vec())
    }
}

fn materialize_scaled_tensors<K, Aind, Store>(
    store: &mut Store,
    terms: &[ScaledTensorRef],
    sum_start: Option<std::time::Instant>,
) -> NetworkLeaf<K, Aind>
where
    Store: NetworkStoreAccess,
    Store::Tensor: Clone
        + Ref
        + FastTensorSum
        + ScalarMul<Store::Scalar, Output = Store::Tensor>
        + for<'a> AddAssign<<Store::Tensor as Ref>::Ref<'a>>,
    Store::Scalar: Clone,
{
    if terms.iter().all(|term| term.scale.is_none()) {
        let indices = terms.iter().map(|term| term.tensor).collect::<Vec<_>>();
        return materialize_tensor_sum(store, &indices, sum_start);
    }

    let mut materialized_terms = Vec::with_capacity(terms.len());
    for term in terms {
        let tensor = match term.scale {
            Some(scalar) => store
                .tensor(term.tensor)
                .scalar_mul(store.scalar_ref(scalar))
                .expect("scaled tensor term should support scalar multiplication"),
            None => store.tensor(term.tensor).clone(),
        };
        materialized_terms.push(store.push_tensor(tensor));
    }

    materialize_tensor_sum(store, &materialized_terms, sum_start)
}

fn materialize_tensor_sum<K, Aind, Store>(
    store: &mut Store,
    indices: &[usize],
    sum_start: Option<std::time::Instant>,
) -> NetworkLeaf<K, Aind>
where
    Store: NetworkStoreAccess,
    Store::Tensor: Clone + Ref + FastTensorSum + for<'a> AddAssign<<Store::Tensor as Ref>::Ref<'a>>,
{
    if let Some(result) = {
        let terms = indices
            .iter()
            .map(|index| store.tensor(*index))
            .collect::<Vec<_>>();
        Store::Tensor::fast_tensor_sum(&terms, sum_start)
    } {
        return NetworkLeaf::LocalTensor(store.push_tensor(result));
    }

    let terms = indices
        .iter()
        .map(|index| store.tensor(*index).clone())
        .collect::<Vec<_>>();
    let result = balanced_ref_sum(terms, sum_start);
    NetworkLeaf::LocalTensor(store.push_tensor(result))
}

#[cfg(feature = "symbolica")]
fn try_atom_scalar_sum<K, Aind, Store>(
    store: &mut Store,
    targets: &[(NodeIndex, &NetworkLeaf<K, Aind>)],
) -> Option<NetworkLeaf<K, Aind>>
where
    Store: NetworkStoreAccess,
    Store::Tensor: Clone + HasStructure,
    <Store::Tensor as HasStructure>::Scalar: Into<Store::Scalar>,
    Store::Scalar: Clone
        + Ref
        + for<'a> AddAssign<<Store::Scalar as Ref>::Ref<'a>>
        + for<'a> MulAssign<<Store::Scalar as Ref>::Ref<'a>>
        + 'static,
{
    if Store::Tensor::PRESERVE_SCALAR_METADATA
        && targets
            .iter()
            .any(|(_, leaf)| !matches!(leaf, NetworkLeaf::Scalar(_)))
    {
        return None;
    }
    use std::any::{Any, TypeId};
    use std::fs::File;
    use std::io::BufWriter;

    use symbolica::atom::Atom;
    use symbolica::streaming::{TermStreamer, TermStreamerConfig};

    if TypeId::of::<Store::Scalar>() != TypeId::of::<Atom>() {
        return None;
    }

    const MIN_ATOM_ADD_MANY_LEAVES: usize = 4;
    const MIN_STREAMED_SUM_LEAVES: usize = 32;
    if targets.len() < MIN_ATOM_ADD_MANY_LEAVES {
        return None;
    }

    let atoms = targets
        .iter()
        .map(|(_, leaf)| {
            // Closed tensor and lazy leaves have the same scalar meaning as
            // literal scalar leaves. Keep their scales and alias handles, and
            // move owned results into the bulk sum without another Atom clone.
            match leaf.result_scalar(
                |tensor| store.tensor(tensor),
                |scalar| store.scalar_ref(scalar),
            )? {
                ExecutionResult::Val(value) => {
                    let scalar: Box<dyn Any> = Box::new(value.into_owned());
                    scalar.downcast::<Atom>().ok().map(|atom| *atom)
                }
                ExecutionResult::Zero => Some(Atom::Zero),
                ExecutionResult::One => {
                    unreachable!("leaf conversion does not produce implicit one")
                }
            }
        })
        .collect::<Option<Vec<_>>>()?;

    let start = profile::enabled().then(std::time::Instant::now);

    let result = if targets.len() >= MIN_STREAMED_SUM_LEAVES {
        if profile::enabled() {
            eprintln!(
                "spenso_profile execute.sum_term_stream_start leaves={}",
                targets.len(),
            );
        }

        let mut stream = TermStreamer::<BufWriter<File>>::new(
            TermStreamerConfig::new()
                .path(std::env::temp_dir().to_string_lossy().into_owned())
                .max_mem_bytes(usize::try_from(4_u64 * 1024 * 1024 * 1024).unwrap_or(usize::MAX)),
        );

        for atom in atoms {
            // Explicit zero leaves must not become terms in the stream.
            if !atom.is_zero() {
                stream.push(atom);
            }
        }

        let mut result = stream.to_expression();
        if result.nterms() == 0 {
            result = Atom::Zero;
        }
        if let Some(start) = start {
            eprintln!(
                "spenso_profile execute.sum_term_stream_done leaves={} terms={} bytes={} elapsed_ms={:.3}",
                targets.len(),
                result.nterms(),
                result.as_view().get_byte_size(),
                start.elapsed().as_secs_f64() * 1000.0,
            );
        }
        result
    } else {
        if profile::verbose() {
            eprintln!(
                "spenso_profile execute.sum_atom_add_many_start leaves={}",
                targets.len(),
            );
        }

        let result = Atom::sum(atoms);
        if profile::verbose()
            && let Some(start) = start
        {
            eprintln!(
                "spenso_profile execute.sum_atom_add_many_done leaves={} terms={} bytes={} elapsed_ms={:.3}",
                targets.len(),
                result.nterms(),
                result.as_view().get_byte_size(),
                start.elapsed().as_secs_f64() * 1000.0,
            );
        }
        result
    };

    let boxed: Box<dyn Any> = Box::new(result);
    let scalar = *boxed.downcast::<Store::Scalar>().ok()?;
    Some(NetworkLeaf::Scalar(store.push_scalar(scalar).into()))
}

/// Executes ready operations on the calling thread and rewrites the graph in
/// batches until no operation is ready.
pub struct Sequential;
/// Executes independent ready operations with Rayon when supported.
///
/// Use [`Network::execute_parallel`] for this specialized path. It falls back
/// to [`Sequential`] when Symbolica's Rayon execution is unavailable or the
/// contraction strategy requires incremental graph rewrites.
pub struct Parallel;
/// Sequential compatibility strategy that discovers work through borrowed
/// graph views and executes an owned extracted subgraph.
pub struct SequentialRef;
/// Sequential compatibility strategy that extracts each ready operation before
/// executing and splicing it back into the graph.
pub struct SequentialExtract;

/// Names the built-in execution modes for runtime configuration.
///
/// [`Network::execute`] selects the corresponding strategy by its generic type;
/// [`Network::execute_with_order`] dispatches the sequential modes at runtime,
/// and [`Network::execute_parallel_with_order`] runs [`ExecutionMode::Parallel`]
/// on a concrete [`NetworkStore`].
///
/// ```
/// use spenso::network::ExecutionMode;
///
/// assert_eq!(ExecutionMode::default(), ExecutionMode::Sequential);
/// ```
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum ExecutionMode {
    /// Executes ready operations serially against the original graph.
    #[default]
    Sequential,
    /// Requests concurrent execution of independent ready operations with Rayon.
    ///
    /// Execution falls back to the sequential path when Rayon is unavailable or
    /// partial graph rewriting requires it.
    Parallel,
    /// Executes serially after locating ready operations through borrowed graph views.
    SequentialRef,
    /// Executes serially by extracting each ready operation's owned subgraph.
    SequentialExtract,
}

/// Executes at most `N` scheduling iterations.
///
/// This is an inspection or incremental-execution policy, not a guarantee of a
/// final value. [`Network::result`] can therefore report an incomplete graph
/// after this strategy returns `Ok(())`.
pub struct Steps<const N: usize> {}
/// Diagnostic form of [`Steps`] that prints extracted graphs on its legacy
/// non-incremental execution path.
pub struct StepsDebug<const N: usize> {}

impl<const N: usize, E, L, FL, FK: Debug, K: Debug, Aind: AbsInd>
    ExecutionStrategy<E, FL, L, K, FK, Aind> for StepsDebug<N>
where
    E: ExecuteOp<FL, L, K, FK, Aind>,
    K: Clone,
    FK: Clone,
{
    fn execute_all<C: ContractionStrategy<E, L, K, FK, Aind>>(
        executor: &mut E,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        fnlib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        if <C as ContractionStrategy<E, L, K, FK, Aind>>::SUPPORTS_PARTIAL_GRAPH_REWRITE {
            let mut ignored: SuBitGraph = graph.graph.empty_subgraph();
            for _ in 0..N {
                while executor.execute_self_loop_traces_ignoring(graph, lib, &mut ignored)? {
                    executor.retain_graph_tensors(graph);
                }

                profile::bump(Counter::ExecuteIteration, 1);
                let planned = plan_ready_operation_batch(graph, &ignored);
                if planned.is_empty() {
                    break;
                }

                let mut did_progress = false;
                for operation in planned {
                    if execute_operation_in_place::<C, E, FL, L, K, FK, Aind>(
                        executor,
                        graph,
                        &operation,
                        lib,
                        fnlib,
                        &mut ignored,
                    )? {
                        did_progress = true;
                        break;
                    }
                }

                if !did_progress {
                    break;
                }
                executor.retain_graph_tensors(graph);
            }

            if !ignored.is_empty() {
                graph.delete(&ignored);
            }

            return Ok(());
        }

        for _ in 0..N {
            while executor.execute_self_loop_traces(graph, lib)? {
                executor.retain_graph_tensors(graph);
            }

            // find the *one* ready op
            if let Some((mut extracted_graph, _op)) = graph.extract_next_ready_op() {
                println!(
                    "Extracted_graph: {}",
                    extracted_graph.dot_impl(
                        |s| s.to_string(),
                        |_| "".to_string(),
                        |s| s.to_string(),
                        |_| "".to_string()
                    )
                );
                println!(
                    "Graph: {}",
                    graph.dot_impl(
                        |s| s.to_string(),
                        |_| "".to_string(),
                        |s| s.to_string(),
                        |_| "".to_string()
                    )
                );
                // execute + splice
                let operation =
                    first_executable_operation(&mut extracted_graph).ok_or_else(|| {
                        TensorNetworkError::Other(eyre!(
                            "extracted graph has no executable operation"
                        ))
                    })?;
                let replacement =
                    executor.execute::<C>(&extracted_graph, &operation, lib, fnlib, None, None)?;
                collapse_operation_subgraph::<E, FL, L, K, FK, Aind>(
                    executor,
                    &mut extracted_graph,
                    &operation,
                    replacement,
                )?;
                println!(
                    "Replacement Graph: {}",
                    extracted_graph.dot_impl(
                        |s| s.to_string(),
                        |_| "".to_string(),
                        |s| s.to_string(),
                        |_| "".to_string()
                    )
                );

                graph.splice_descendents_of(extracted_graph);
                executor.retain_graph_tensors(graph);
            }
        }

        Ok(())
    }
}

impl<const N: usize, E, FL, L, K, FK, Aind: AbsInd> ExecutionStrategy<E, FL, L, K, FK, Aind>
    for Steps<N>
where
    E: ExecuteOp<FL, L, K, FK, Aind>,
    K: Clone + Debug,
    FK: Clone + Debug,
{
    fn execute_all<C: ContractionStrategy<E, L, K, FK, Aind>>(
        executor: &mut E,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        fnlib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        if <C as ContractionStrategy<E, L, K, FK, Aind>>::SUPPORTS_PARTIAL_GRAPH_REWRITE {
            let mut ignored: SuBitGraph = graph.graph.empty_subgraph();
            for _ in 0..N {
                while executor.execute_self_loop_traces_ignoring(graph, lib, &mut ignored)? {
                    executor.retain_graph_tensors(graph);
                }

                profile::bump(Counter::ExecuteIteration, 1);
                let planned = plan_ready_operation_batch(graph, &ignored);
                if planned.is_empty() {
                    break;
                }

                let mut did_progress = false;
                for operation in planned {
                    if execute_operation_in_place::<C, E, FL, L, K, FK, Aind>(
                        executor,
                        graph,
                        &operation,
                        lib,
                        fnlib,
                        &mut ignored,
                    )? {
                        did_progress = true;
                        break;
                    }
                }

                if !did_progress {
                    break;
                }
                executor.retain_graph_tensors(graph);
            }

            if !ignored.is_empty() {
                graph.delete(&ignored);
            }

            return Ok(());
        }

        for _ in 0..N {
            while executor.execute_self_loop_traces(graph, lib)? {
                executor.retain_graph_tensors(graph);
            }

            // find the *one* ready op
            if let Some((mut extracted_graph, _op)) = graph.extract_next_ready_op() {
                // execute + splice
                let operation =
                    first_executable_operation(&mut extracted_graph).ok_or_else(|| {
                        TensorNetworkError::Other(eyre!(
                            "extracted graph has no executable operation"
                        ))
                    })?;
                let replacement =
                    executor.execute::<C>(&extracted_graph, &operation, lib, fnlib, None, None)?;
                collapse_operation_subgraph::<E, FL, L, K, FK, Aind>(
                    executor,
                    &mut extracted_graph,
                    &operation,
                    replacement,
                )?;
                graph.splice_descendents_of(extracted_graph);
                executor.retain_graph_tensors(graph);
            }
        }

        Ok(())
    }
}

impl<E, L, FL, K, FK, Aind: AbsInd> ExecutionStrategy<E, FL, L, K, FK, Aind> for SequentialExtract
where
    E: ExecuteOp<FL, L, K, FK, Aind>,
    FK: Clone + Debug,
    K: Clone + Debug,
{
    fn execute_all<C: ContractionStrategy<E, L, K, FK, Aind>>(
        executor: &mut E,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        fnlib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        while {
            // find the *one* ready op
            profile::bump(Counter::ExecuteIteration, 1);
            let ready = {
                let _span = profile::span(Timer::ExecuteFindReady);
                graph.extract_next_ready_op()
            };
            if let Some((mut extracted_graph, _op)) = ready {
                profile::bump(Counter::ExecuteFound, 1);
                // execute + splice
                let operation =
                    first_executable_operation(&mut extracted_graph).ok_or_else(|| {
                        TensorNetworkError::Other(eyre!(
                            "extracted graph has no executable operation"
                        ))
                    })?;
                let replacement =
                    executor.execute::<C>(&extracted_graph, &operation, lib, fnlib, None, None)?;
                collapse_operation_subgraph::<E, FL, L, K, FK, Aind>(
                    executor,
                    &mut extracted_graph,
                    &operation,
                    replacement,
                )?;
                graph.splice_descendents_of(extracted_graph);
                executor.retain_graph_tensors(graph);
                true
            } else {
                false
            }
        } {}

        Ok(())
    }
}

impl<E, L, FL, K, FK, Aind: AbsInd> ExecutionStrategy<E, FL, L, K, FK, Aind> for SequentialRef
where
    E: ExecuteOp<FL, L, K, FK, Aind>,
    FK: Clone + Debug,
    K: Clone + Debug,
{
    fn execute_all<C: ContractionStrategy<E, L, K, FK, Aind>>(
        executor: &mut E,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        fnlib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        while {
            profile::bump(Counter::ExecuteIteration, 1);
            let ready = {
                let _span = profile::span(Timer::ExecuteFindReady);
                graph.extract_next_ready_ref_op()
            };
            if let Some((mut extracted_graph, _op)) = ready {
                profile::bump(Counter::ExecuteFound, 1);
                let operation =
                    first_executable_operation(&mut extracted_graph).ok_or_else(|| {
                        TensorNetworkError::Other(eyre!(
                            "extracted graph has no executable operation"
                        ))
                    })?;
                let replacement =
                    executor.execute::<C>(&extracted_graph, &operation, lib, fnlib, None, None)?;
                collapse_operation_subgraph::<E, FL, L, K, FK, Aind>(
                    executor,
                    &mut extracted_graph,
                    &operation,
                    replacement,
                )?;
                graph.splice_descendents_of(extracted_graph);
                executor.retain_graph_tensors(graph);
                true
            } else {
                false
            }
        } {}

        Ok(())
    }
}

impl<E, L, FL, K, FK, Aind: AbsInd> ExecutionStrategy<E, FL, L, K, FK, Aind> for Sequential
where
    E: ExecuteOp<FL, L, K, FK, Aind>,
    FK: Clone + Debug,
    K: Clone + Debug,
{
    fn execute_all<C: ContractionStrategy<E, L, K, FK, Aind>>(
        executor: &mut E,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        fnlib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        execute_sequential::<C, E, FL, L, K, FK, Aind>(
            executor,
            graph,
            lib,
            fnlib,
            SequentialScope::Everything,
        )
    }
}

/// The ready operations that [`execute_sequential`] evaluates.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SequentialScope {
    /// Every ready operation, until none remains.
    Everything,
    /// Every ready operation except the root, which stays unevaluated.
    BelowRoot,
}

impl SequentialScope {
    fn select<K: Debug, FK: Debug, Aind: AbsInd>(
        self,
        graph: &NetworkGraph<K, FK, Aind>,
        mut planned: Vec<NetworkOperation<FK>>,
    ) -> Vec<NetworkOperation<FK>> {
        if self == Self::BelowRoot {
            let root = graph.graph.node_id(graph.head());
            planned.retain(|operation| operation.op_node() != root);
        }
        planned
    }
}

/// The scheduling loop of [`Sequential`], restricted to `scope`.
fn execute_sequential<C, E, FL, L, K, FK, Aind>(
    executor: &mut E,
    graph: &mut NetworkGraph<K, FK, Aind>,
    lib: &L,
    fnlib: &FL,
    scope: SequentialScope,
) -> Result<(), TensorNetworkError<K, FK>>
where
    C: ContractionStrategy<E, L, K, FK, Aind>,
    E: ExecuteOp<FL, L, K, FK, Aind>,
    K: Clone + Debug + Display,
    FK: Clone + Debug + Display,
    Aind: AbsInd,
{
    if <C as ContractionStrategy<E, L, K, FK, Aind>>::SUPPORTS_PARTIAL_GRAPH_REWRITE {
        let mut ignored: SuBitGraph = graph.graph.empty_subgraph();
        loop {
            if executor.execute_self_loop_traces_ignoring(graph, lib, &mut ignored)? {
                executor.retain_graph_tensors(graph);
                continue;
            }

            profile::bump(Counter::ExecuteIteration, 1);
            let planned = plan_ready_operation_batch(graph, &ignored);
            let planned = scope.select(graph, planned);
            if planned.is_empty() {
                break;
            }

            let mut did_progress = false;
            for operation in planned {
                if execute_operation_in_place::<C, E, FL, L, K, FK, Aind>(
                    executor,
                    graph,
                    &operation,
                    lib,
                    fnlib,
                    &mut ignored,
                )? {
                    did_progress = true;
                    break;
                }
            }

            if !did_progress {
                break;
            }
            executor.retain_graph_tensors(graph);
        }

        if !ignored.is_empty() {
            graph.delete(&ignored);
        }

        return Ok(());
    }

    run_sequential_batches::<C, E, FL, L, K, FK, Aind>(
        executor,
        graph,
        lib,
        fnlib,
        scope,
        &mut BatchSchedule::Scan,
    )
}

/// Where [`run_sequential_batches`] takes its ready-operation batches from.
enum BatchSchedule<'a, FK> {
    /// Scan the graph for the ready operations of every batch.
    Scan,
    /// Scan the graph and record every batch with its product pairs.
    Record(&'a mut ExecutionPlan<FK>),
    /// Execute the recorded batches, starting at batch `next`.
    Replay {
        plan: &'a ExecutionPlan<FK>,
        next: usize,
        /// Whether a graph operation is the recorded one. Comparing function
        /// keys requires `FK: PartialEq`, which scanning does not.
        same_op: fn(&NetworkOp<FK>, &NetworkOp<FK>) -> bool,
    },
}

/// The error of a replayed plan whose operations do not fit the network.
fn plan_mismatch<K: Display, FK: Display>() -> TensorNetworkError<K, FK> {
    TensorNetworkError::ExecutionPlanMismatch
}

/// Checks that every operation of a replayed `batch` is ready in `graph`: its
/// operation node holds the recorded operation, its children are leaves, and
/// they span the recorded half-edges, so no other node is attached to them.
#[allow(clippy::result_large_err)]
fn check_replayed_batch<K: Debug + Display, FK: Debug + Display, Aind: AbsInd>(
    graph: &NetworkGraph<K, FK, Aind>,
    batch: &[PlannedOperation<FK>],
    ignored: &SuBitGraph,
    same_op: fn(&NetworkOp<FK>, &NetworkOp<FK>) -> bool,
) -> Result<(), TensorNetworkError<K, FK>> {
    let live =
        |node: NodeIndex| node.0 < graph.graph.node_bound() && graph.graph.node_store.is_live(node);
    for planned in batch {
        let operation = &planned.operation;
        let ready = live(operation.op_node())
            && matches!(&graph.graph[operation.op_node()], NetworkNode::Op(op) if same_op(op, operation.op()))
            && operation
                .children()
                .iter()
                .all(|child| live(*child) && matches!(graph.graph[*child], NetworkNode::Leaf(_)))
            && graph.operation_hedges_ignoring(operation.op_node(), operation.children(), ignored)
                == operation.hedges();
        if !ready {
            return Err(plan_mismatch());
        }
    }
    Ok(())
}

/// Executes ready-operation batches of a non-partial contraction strategy until
/// none remains, taking the batches from `schedule` and restricting them to
/// `scope`.
///
/// Every batch first traces the self-loops that the previous batch created,
/// which only depends on the graph structure. A replayed batch is checked
/// against the graph and its products contract their recorded pairs first.
#[allow(clippy::result_large_err)]
fn run_sequential_batches<C, E, FL, L, K, FK, Aind>(
    executor: &mut E,
    graph: &mut NetworkGraph<K, FK, Aind>,
    lib: &L,
    fnlib: &FL,
    scope: SequentialScope,
    schedule: &mut BatchSchedule<'_, FK>,
) -> Result<(), TensorNetworkError<K, FK>>
where
    C: ContractionStrategy<E, L, K, FK, Aind>,
    E: ExecuteOp<FL, L, K, FK, Aind>,
    K: Clone + Debug + Display,
    FK: Clone + Debug + Display,
    Aind: AbsInd,
{
    let mut ignored: SuBitGraph = graph.graph.empty_subgraph();
    let mut batch_index = 0usize;

    loop {
        if executor.execute_self_loop_traces_ignoring(graph, lib, &mut ignored)? {
            executor.retain_graph_tensors(graph);
            continue;
        }

        profile::bump(Counter::ExecuteIteration, 1);
        let mut scanned = Vec::new();
        let planned: &[PlannedOperation<FK>] = match schedule {
            BatchSchedule::Scan | BatchSchedule::Record(_) => {
                let ready = plan_ready_operation_batch(graph, &ignored);
                scanned = scope
                    .select(graph, ready)
                    .into_iter()
                    .map(PlannedOperation::scanned)
                    .collect();
                scanned.as_slice()
            }
            BatchSchedule::Replay {
                plan,
                next,
                same_op,
            } => {
                let plan = *plan;
                match plan.batches.get(*next) {
                    Some(batch) => {
                        *next += 1;
                        check_replayed_batch(graph, batch, &ignored, *same_op)?;
                        batch
                    }
                    None => {
                        let ready = plan_ready_operation_batch(graph, &ignored);
                        if scope.select(graph, ready).is_empty() {
                            break;
                        }
                        return Err(plan_mismatch());
                    }
                }
            }
        };

        if planned.is_empty() {
            break;
        }

        profile::bump(Counter::ExecuteFound, planned.len() as u64);
        let mut replacements = Vec::with_capacity(planned.len());
        let is_recording = matches!(schedule, BatchSchedule::Record(_));
        let mut pair_logs = if is_recording {
            Vec::with_capacity(planned.len())
        } else {
            Vec::new()
        };
        let profile_batch = profile::enabled();
        let batch_start = if profile_batch {
            Some(std::time::Instant::now())
        } else {
            None
        };
        for (op_index, planned_op) in planned.iter().enumerate() {
            let operation = &planned_op.operation;
            let op_start = if profile_batch {
                if profile::verbose()
                    && planned.len() <= 1024
                    && (op_index < 16 || op_index % 64 == 0)
                {
                    eprintln!(
                        "spenso_profile execute.batch_op_start batch={} op_index={} total={} op={} leaves={} subgraph_hedges={}",
                        batch_index,
                        op_index,
                        planned.len(),
                        operation.op().display_with(|fun| fun.to_string()),
                        operation.leaf_count(),
                        operation.hedges().len(),
                    );
                }
                Some(std::time::Instant::now())
            } else {
                None
            };
            let replacement = match schedule {
                BatchSchedule::Scan => {
                    executor.execute::<C>(graph, operation, lib, fnlib, None, None)?
                }
                BatchSchedule::Record(_) => {
                    let mut pairs = ProductPairs::default();
                    let leaf = executor.execute::<C>(
                        graph,
                        operation,
                        lib,
                        fnlib,
                        None,
                        Some(&mut pairs),
                    )?;
                    pair_logs.push(pairs);
                    leaf
                }
                BatchSchedule::Replay { .. } => executor.execute::<C>(
                    graph,
                    operation,
                    lib,
                    fnlib,
                    Some(&planned_op.pairs),
                    None,
                )?,
            };
            replacements.push(replacement);
            if let Some(op_start) = op_start {
                let elapsed = op_start.elapsed();
                if profile::verbose() || elapsed.as_millis() >= 100 {
                    eprintln!(
                        "spenso_profile execute.slow_op batch={} op_index={} elapsed_ms={:.3} op={} leaves={} subgraph_hedges={}",
                        batch_index,
                        op_index,
                        elapsed.as_secs_f64() * 1000.0,
                        operation.op().display_with(|fun| fun.to_string()),
                        operation.leaf_count(),
                        operation.hedges().len(),
                    );
                }
                if profile::verbose() && planned.len() <= 1024 && (op_index + 1) % 64 == 0 {
                    eprintln!(
                        "spenso_profile execute.batch_progress batch={} done={} total={} elapsed_ms={:.3}",
                        batch_index,
                        op_index + 1,
                        planned.len(),
                        batch_start
                            .map(|start| start.elapsed().as_secs_f64() * 1000.0)
                            .unwrap_or_default(),
                    );
                }
            }
        }
        if profile::verbose()
            && let Some(batch_start) = batch_start
        {
            eprintln!(
                "spenso_profile execute.batch_done batch={} ops={} elapsed_ms={:.3}",
                batch_index,
                planned.len(),
                batch_start.elapsed().as_secs_f64() * 1000.0,
            );
        }

        for (planned_op, replacement) in planned.iter().zip(replacements) {
            let node = graph
                .identify_subgraph_nodes_without_deleting_self_edges(
                    planned_op.operation.hedges(),
                    NetworkNode::Leaf(replacement),
                    &mut ignored,
                )
                .ok_or_else(|| {
                    TensorNetworkError::Other(eyre!(
                        "ready operation subgraph did not contain any nodes"
                    ))
                })?;
            executor.set_stored_leaf_order(graph, node, Some(&ignored))?;
        }
        graph.finish_deferred_node_identifications();
        executor.retain_graph_tensors(graph);
        if let BatchSchedule::Record(plan) = schedule {
            plan.batches.push(
                scanned
                    .into_iter()
                    .zip(pair_logs)
                    .map(|(planned_op, pairs)| PlannedOperation {
                        pairs,
                        ..planned_op
                    })
                    .collect(),
            );
        }
        batch_index += 1;
    }

    if !ignored.is_empty() {
        graph.delete(&ignored);
    }

    Ok(())
}

struct ParallelExecutionOutput<T, Sc, K, Aind> {
    replacement: NetworkLeaf<K, Aind>,
    tensors: Vec<T>,
    scalars: Vec<Sc>,
    scalar_aliases: Vec<Option<Sc>>,
}

fn remap_parallel_replacement<K, Aind>(
    replacement: &mut NetworkLeaf<K, Aind>,
    base_tensors: usize,
    base_scalars: usize,
    tensor_offset: usize,
    scalar_offset: usize,
) {
    replacement.map_scalar_refs(|scalar| scalar.rebase_from(base_scalars, scalar_offset));
    replacement.map_tensor_refs(|index| {
        if index >= base_tensors {
            tensor_offset + (index - base_tensors)
        } else {
            index
        }
    });
}

impl Parallel {
    #[allow(clippy::result_large_err)]
    pub fn execute_all<T, Sc, L, FL, K, FK, Aind, C>(
        executor: &mut NetworkStore<T, Sc>,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        fnlib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        NetworkStore<T, Sc>: ExecuteOp<FL, L, K, FK, Aind, Tensor = T, Scalar = Sc>,
        for<'a> NetworkStoreOverlay<'a, T, Sc>:
            ExecuteOp<FL, L, K, FK, Aind, Tensor = T, Scalar = Sc>,
        C: ContractionStrategy<NetworkStore<T, Sc>, L, K, FK, Aind>,
        for<'a> C: ContractionStrategy<NetworkStoreOverlay<'a, T, Sc>, L, K, FK, Aind>,
        T: Clone + Send + Sync,
        Sc: Clone + Send + Sync,
        L: Sync,
        FL: Sync,
        K: Clone + Debug + Display + Send + Sync,
        FK: Clone + Debug + Display + Send + Sync,
        Aind: AbsInd + Send + Sync,
    {
        #[cfg(feature = "symbolica")]
        if !crate::symbolic_parallelism::symbolica_rayon_enabled() {
            return <Sequential as ExecutionStrategy<
                NetworkStore<T, Sc>,
                FL,
                L,
                K,
                FK,
                Aind,
            >>::execute_all::<C>(executor, graph, lib, fnlib);
        }

        if <C as ContractionStrategy<NetworkStore<T, Sc>, L, K, FK, Aind>>::SUPPORTS_PARTIAL_GRAPH_REWRITE
        {
            return <Sequential as ExecutionStrategy<
                NetworkStore<T, Sc>,
                FL,
                L,
                K,
                FK,
                Aind,
            >>::execute_all::<C>(executor, graph, lib, fnlib);
        }

        // Merges below mark the self-loops they create; only loops present
        // before execution need a trace, as on the sequential path.
        if executor.execute_self_loop_traces(graph, lib)? {
            executor.retain_graph_tensors(graph);
        }

        let mut ignored: SuBitGraph = graph.graph.empty_subgraph();

        loop {
            profile::bump(Counter::ExecuteIteration, 1);
            let planned = plan_ready_operation_batch(graph, &ignored);

            if planned.is_empty() {
                break;
            }

            profile::bump(Counter::ExecuteFound, planned.len() as u64);
            let replacements = if planned.len() == 1 {
                vec![executor.execute::<C>(graph, &planned[0], lib, fnlib, None, None)?]
            } else {
                let base_tensors = executor.tensors.len();
                let base_scalars = executor.scalar.len();
                let base_executor = &*executor;
                let worker_ops = planned.clone();

                let outputs = worker_ops
                    .into_par_iter()
                    .map(|planned_op| -> Result<_, Box<TensorNetworkError<K, FK>>> {
                        let mut local = NetworkStoreOverlay::new(base_executor);
                        let replacement = local
                            .execute::<C>(graph, &planned_op, lib, fnlib, None, None)
                            .map_err(Box::new)?;
                        let (tensors, scalars, scalar_aliases) = local.into_additions();

                        Ok(ParallelExecutionOutput {
                            replacement,
                            tensors,
                            scalars,
                            scalar_aliases,
                        })
                    })
                    .collect::<Result<Vec<_>, Box<TensorNetworkError<K, FK>>>>()
                    .map_err(|err| *err)?;

                let mut replacements = Vec::with_capacity(outputs.len());
                for output in outputs {
                    let tensor_offset = executor.tensors.len();
                    let scalar_offset = executor.scalar.len();
                    let mut replacement = output.replacement;
                    remap_parallel_replacement(
                        &mut replacement,
                        base_tensors,
                        base_scalars,
                        tensor_offset,
                        scalar_offset,
                    );

                    executor.tensors.extend(output.tensors);
                    executor.scalar.extend(output.scalars);
                    executor.scalar_aliases.extend(output.scalar_aliases);
                    replacements.push(replacement);
                }

                replacements
            };

            for (planned_op, replacement) in planned.into_iter().zip(replacements) {
                let node = graph
                    .identify_subgraph_nodes_without_deleting_self_edges(
                        planned_op.hedges(),
                        NetworkNode::Leaf(replacement),
                        &mut ignored,
                    )
                    .ok_or_else(|| {
                        TensorNetworkError::Other(eyre!(
                            "ready operation subgraph did not contain any nodes"
                        ))
                    })?;
                executor.set_stored_leaf_order(graph, node, Some(&ignored))?;
            }
            graph.finish_deferred_node_identifications();
            executor.retain_graph_tensors(graph);
        }

        if !ignored.is_empty() {
            graph.delete(&ignored);
        }

        Ok(())
    }
}

/// Storage-side implementation of one ready network operation.
///
/// Most callers use [`Network::execute`]. This trait is the extension boundary
/// for stores that can materialize tensor-library leaves, apply registered
/// functions, trace self-loops, and evaluate a ready operation selected by the
/// graph and contraction strategies.
pub trait ExecuteOp<FL, L, K, FK, Aind>: Sized + NetworkStoreAccess {
    // type LibStruct;
    /// Resolves and inspects every library-backed tensor leaf in `graph` when
    /// the store requests upfront library inspection.
    fn inspect_graph_library_tensors(
        &mut self,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<(), Box<TensorNetworkError<K, FK>>>
    where
        K: Display,
        FK: Display;

    /// Contracts one trace represented by a tensor-leaf self-loop.
    ///
    /// Returns `true` when the graph was rewritten and should be scanned again.
    #[allow(clippy::result_large_err)]
    fn execute_self_loop_traces(
        &mut self,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display;

    /// Contracts one tensor-leaf self-loop outside `ignored`.
    ///
    /// Rewritten self-loop edges are added to `ignored` for deferred deletion.
    #[allow(clippy::result_large_err)]
    fn execute_self_loop_traces_ignoring(
        &mut self,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        ignored: &mut SuBitGraph,
    ) -> Result<bool, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display;

    /// Evaluates one ready operation and returns the leaf that replaces its
    /// subgraph.
    ///
    /// Product operations delegate pair selection to `C`, which replays
    /// `replay` when given and writes the dense contracted pair log into
    /// `record` when given (see [`ContractionStrategy::contract`]); other
    /// operations ignore both. Function operations use `fn_lib`, and library
    /// tensor leaves are resolved through `lib`.
    #[allow(clippy::result_large_err)]
    fn execute<C: ContractionStrategy<Self, L, K, FK, Aind>>(
        &mut self,
        graph: &NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        fn_lib: &FL,
        replay: Option<&ProductPairs>,
        record: Option<&mut ProductPairs>,
    ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display;

    /// Points the ports of a leaf just installed at `node` at the axes of the
    /// payload this store holds for it. Every merge of an evaluated leaf into
    /// the graph calls this before the leaf's ports are read. During a
    /// deferred rewrite, `ignored` identifies hedges scheduled for deletion
    /// which can still carry the same labels as surviving component axes.
    #[allow(clippy::result_large_err)]
    fn set_stored_leaf_order(
        &self,
        graph: &mut NetworkGraph<K, FK, Aind>,
        node: NodeIndex,
        ignored: Option<&SuBitGraph>,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display;
}

impl<S, T, Sc, Store, K, FK, Aind: AbsInd> Network<Store, K, FK, Aind>
where
    Store: TensorScalarStore<Tensor = T, Scalar = Sc> + NetworkStoreAccess<Tensor = T, Scalar = Sc>,
    T: HasStructure<Structure = S>,
{
    #[allow(clippy::result_large_err)]
    /// Executes this network in place with separate scheduling and contraction
    /// policies.
    ///
    /// `Strat` owns the order in which ready graph operations are processed;
    /// `C` chooses and evaluates tensor pairs inside a product. The tensor
    /// library resolves non-local tensor leaves, and the function library
    /// evaluates registered function nodes. Pair selection is recomputed during
    /// this call and is not stored as a reusable plan; [`Self::execute_recorded`]
    /// stores it.
    ///
    /// On success, this method refreshes [`Self::state`] from the rewritten
    /// graph. The concrete result stays in `self`; extract it with
    /// [`Self::result_tensor`], [`Self::result_scalar`], or [`Self::result`]. A
    /// bounded `Strat` may stop before a unique result exists.
    ///
    /// # Errors
    ///
    /// Propagates tensor/function-library resolution, structural, contraction,
    /// arithmetic, and graph-invariant failures as [`TensorNetworkError`]. The
    /// mutation is not transactional: completed independent operations are not
    /// rolled back if a later operation fails.
    pub fn execute<
        Strat: ExecutionStrategy<Store, FL, L, K, FK, Aind>,
        C: ContractionStrategy<Store, L, K, FK, Aind>,
        LT,
        L,
        FL,
    >(
        &mut self,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
    {
        execute_graph::<Strat, C, Store, L, FL, K, FK, Aind>(
            &mut self.graph,
            &mut self.store,
            lib,
            fn_lib,
        )?;
        self.state = self.graph.state();
        Ok(())
    }

    /// Contracts this network sequentially with [`MinIntermediateCost`].
    ///
    /// Shorthand for [`Self::execute`] with [`Sequential`] scheduling and the
    /// default [`ContractionOrder`].
    ///
    /// ```
    /// # use std::error::Error;
    /// use spenso::network::library::panicing::ErroringLibrary;
    /// use spenso::network::library::{DummyKey, DummyLibrary};
    /// use spenso::network::store::NetworkStore;
    /// use spenso::network::{ExecutionResult, Network};
    /// use spenso::structure::representation::{Euclidean, RepName};
    /// use spenso::structure::{OrderedStructure, TensorStructure};
    /// use spenso::tensors::data::DenseTensor;
    ///
    /// type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    /// type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    ///
    /// let vector = |data: Vec<f64>| {
    ///     let structure = OrderedStructure::new(vec![Euclidean {}.new_slot(2, 0)]).into_canonical();
    ///     Net::from_tensor(DenseTensor::from_storage_data(data, structure).unwrap())
    /// };
    /// let mut network = vector(vec![1.0, 2.0]) * vector(vec![3.0, 4.0]);
    /// network.contract(
    ///     &DummyLibrary::<Tensor, DummyKey>::new(),
    ///     &ErroringLibrary::<DummyKey>::new(),
    /// )?;
    /// let ExecutionResult::Val(value) = network.result_scalar()? else {
    ///     panic!("the dot product has a value");
    /// };
    /// assert_eq!(*value, 11.0);
    /// # Ok::<(), Box<dyn Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Has the same failure behavior as [`Self::execute`].
    pub fn contract<LT, L, FL>(
        &mut self,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
        MinIntermediateCost: ContractionStrategy<Store, L, K, FK, Aind>,
    {
        self.contract_with::<MinIntermediateCost, LT, L, FL>(lib, fn_lib)
    }

    /// Contracts this network sequentially with the contraction strategy `C`.
    ///
    /// Shorthand for [`Self::execute`] with [`Sequential`] scheduling.
    ///
    /// # Errors
    ///
    /// Has the same failure behavior as [`Self::execute`].
    pub fn contract_with<C, LT, L, FL>(
        &mut self,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        C: ContractionStrategy<Store, L, K, FK, Aind>,
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
    {
        self.execute::<Sequential, C, LT, L, FL>(lib, fn_lib)
    }

    /// Executes this network with an execution mode and a contraction order
    /// chosen at runtime.
    ///
    /// Each [`ContractionOrder`] selects its strategy ([`MinIntermediateCost`],
    /// [`MinResultRank`], [`SmallestDegree`] or [`MinDagWork`]) and each
    /// sequential [`ExecutionMode`] its scheduling strategy, then this calls
    /// [`Self::execute`]. Parallel execution needs a concrete [`NetworkStore`]
    /// and thread-safe payloads, so it has its own entry point,
    /// [`Self::execute_parallel_with_order`]; keeping it out of this method
    /// leaves sequential execution available to every store.
    ///
    /// ```
    /// # use std::error::Error;
    /// use spenso::network::library::panicing::ErroringLibrary;
    /// use spenso::network::library::{DummyKey, DummyLibrary};
    /// use spenso::network::store::NetworkStore;
    /// use spenso::network::{ContractionOrder, ExecutionMode, ExecutionResult, Network};
    /// use spenso::structure::representation::{Euclidean, RepName};
    /// use spenso::structure::{OrderedStructure, TensorStructure};
    /// use spenso::tensors::data::DenseTensor;
    ///
    /// type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    /// type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    ///
    /// let vector = |data: Vec<f64>| {
    ///     let structure = OrderedStructure::new(vec![Euclidean {}.new_slot(2, 0)]).into_canonical();
    ///     Net::from_tensor(DenseTensor::from_storage_data(data, structure).unwrap())
    /// };
    /// let mut network = vector(vec![1.0, 2.0]) * vector(vec![3.0, 4.0]);
    /// network.execute_with_order(
    ///     ExecutionMode::Sequential,
    ///     ContractionOrder::ResultRank,
    ///     &DummyLibrary::<Tensor, DummyKey>::new(),
    ///     &ErroringLibrary::<DummyKey>::new(),
    /// )?;
    /// let ExecutionResult::Val(value) = network.result_scalar()? else {
    ///     panic!("the dot product has a value");
    /// };
    /// assert_eq!(*value, 11.0);
    /// # Ok::<(), Box<dyn Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`TensorNetworkError::ParallelModeUnsupported`] for
    /// [`ExecutionMode::Parallel`]. Otherwise has the same failure behavior as
    /// [`Self::execute`].
    pub fn execute_with_order<LT, L, FL>(
        &mut self,
        mode: ExecutionMode,
        order: ContractionOrder,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
        MinIntermediateCost: ContractionStrategy<Store, L, K, FK, Aind>,
        MinResultRank: ContractionStrategy<Store, L, K, FK, Aind>,
        SmallestDegree: ContractionStrategy<Store, L, K, FK, Aind>,
        MinDagWork: ContractionStrategy<Store, L, K, FK, Aind>,
    {
        match mode {
            ExecutionMode::Sequential => {
                self.execute_order::<Sequential, LT, L, FL>(order, lib, fn_lib)
            }
            ExecutionMode::SequentialRef => {
                self.execute_order::<SequentialRef, LT, L, FL>(order, lib, fn_lib)
            }
            ExecutionMode::SequentialExtract => {
                self.execute_order::<SequentialExtract, LT, L, FL>(order, lib, fn_lib)
            }
            ExecutionMode::Parallel => Err(TensorNetworkError::ParallelModeUnsupported),
        }
    }

    /// Executes this network with the scheduling strategy `Strat` and the
    /// contraction strategy `order` names.
    ///
    /// This is the counterpart of [`Self::execute_with_order`] for a
    /// scheduling strategy fixed at compile time, such as a bounded
    /// [`Steps`]:
    ///
    /// ```
    /// # use std::error::Error;
    /// use spenso::network::library::panicing::ErroringLibrary;
    /// use spenso::network::library::{DummyKey, DummyLibrary};
    /// use spenso::network::store::NetworkStore;
    /// use spenso::network::{ContractionOrder, ExecutionResult, Network, Steps};
    /// use spenso::structure::representation::{Euclidean, RepName};
    /// use spenso::structure::{OrderedStructure, TensorStructure};
    /// use spenso::tensors::data::DenseTensor;
    ///
    /// type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    /// type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    ///
    /// let vector = |data: Vec<f64>| {
    ///     let structure = OrderedStructure::new(vec![Euclidean {}.new_slot(2, 0)]).into_canonical();
    ///     Net::from_tensor(DenseTensor::from_storage_data(data, structure).unwrap())
    /// };
    /// let mut network = vector(vec![1.0, 2.0]) * vector(vec![3.0, 4.0]);
    /// network.execute_order::<Steps<1>, _, _, _>(
    ///     ContractionOrder::DagWork,
    ///     &DummyLibrary::<Tensor, DummyKey>::new(),
    ///     &ErroringLibrary::<DummyKey>::new(),
    /// )?;
    /// let ExecutionResult::Val(value) = network.result_scalar()? else {
    ///     panic!("the dot product has a value");
    /// };
    /// assert_eq!(*value, 11.0);
    /// # Ok::<(), Box<dyn Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Has the same failure behavior as [`Self::execute`].
    pub fn execute_order<Strat, LT, L, FL>(
        &mut self,
        order: ContractionOrder,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        Strat: ExecutionStrategy<Store, FL, L, K, FK, Aind>,
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
        MinIntermediateCost: ContractionStrategy<Store, L, K, FK, Aind>,
        MinResultRank: ContractionStrategy<Store, L, K, FK, Aind>,
        SmallestDegree: ContractionStrategy<Store, L, K, FK, Aind>,
        MinDagWork: ContractionStrategy<Store, L, K, FK, Aind>,
    {
        match order {
            ContractionOrder::IntermediateCost => {
                self.execute::<Strat, MinIntermediateCost, LT, L, FL>(lib, fn_lib)
            }
            ContractionOrder::ResultRank => {
                self.execute::<Strat, MinResultRank, LT, L, FL>(lib, fn_lib)
            }
            ContractionOrder::SmallestDegree => {
                self.execute::<Strat, SmallestDegree, LT, L, FL>(lib, fn_lib)
            }
            ContractionOrder::DagWork => self.execute::<Strat, MinDagWork, LT, L, FL>(lib, fn_lib),
        }
    }

    /// Executes this network with the scheduling strategy `Strat` and the
    /// [`Incremental`] form of the contraction strategy `order` names, which
    /// contracts one pair of a product per rewrite.
    ///
    /// A scheduling iteration tries the ready operations in order and stops
    /// after the first one that it rewrites successfully. With
    /// [`Steps<1>`](Steps) this therefore contracts one pair of one ready
    /// product, not one pair of every ready product; with [`Sequential`] it
    /// runs to completion one pair at a time:
    ///
    /// ```
    /// # use std::error::Error;
    /// use spenso::network::library::panicing::ErroringLibrary;
    /// use spenso::network::library::{DummyKey, DummyLibrary};
    /// use spenso::network::store::NetworkStore;
    /// use spenso::network::{ContractionOrder, ExecutionResult, Network, Sequential, Steps};
    /// use spenso::structure::representation::{Euclidean, RepName};
    /// use spenso::structure::{OrderedStructure, TensorStructure};
    /// use spenso::tensors::data::DenseTensor;
    ///
    /// type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
    /// type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
    ///
    /// let tensor = |slots: &[usize], data: Vec<f64>| {
    ///     let slots = slots.iter().map(|&id| Euclidean {}.new_slot(2, id)).collect();
    ///     let structure = OrderedStructure::new(slots).into_canonical();
    ///     Net::from_tensor(DenseTensor::from_storage_data(data, structure).unwrap())
    /// };
    /// let tensors = DummyLibrary::<Tensor, DummyKey>::new();
    /// let functions = ErroringLibrary::<DummyKey>::new();
    /// // u[i] M[i,j] w[j] needs two pair contractions.
    /// let mut network = tensor(&[0], vec![1.0, 2.0])
    ///     * tensor(&[0, 1], vec![1.0, 0.0, 0.0, 3.0])
    ///     * tensor(&[1], vec![3.0, 4.0]);
    /// network.execute_incremental_order::<Steps<1>, _, _, _>(
    ///     ContractionOrder::ResultRank,
    ///     &tensors,
    ///     &functions,
    /// )?;
    /// assert!(network.result_scalar().is_err());
    /// network.execute_incremental_order::<Sequential, _, _, _>(
    ///     ContractionOrder::ResultRank,
    ///     &tensors,
    ///     &functions,
    /// )?;
    /// let ExecutionResult::Val(value) = network.result_scalar()? else {
    ///     panic!("the bilinear form has a value");
    /// };
    /// assert_eq!(*value, 27.0);
    /// # Ok::<(), Box<dyn Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Has the same failure behavior as [`Self::execute`].
    pub fn execute_incremental_order<Strat, LT, L, FL>(
        &mut self,
        order: ContractionOrder,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        Strat: ExecutionStrategy<Store, FL, L, K, FK, Aind>,
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
        Incremental<MinIntermediateCost>: ContractionStrategy<Store, L, K, FK, Aind>,
        Incremental<MinResultRank>: ContractionStrategy<Store, L, K, FK, Aind>,
        Incremental<SmallestDegree>: ContractionStrategy<Store, L, K, FK, Aind>,
        Incremental<MinDagWork>: ContractionStrategy<Store, L, K, FK, Aind>,
    {
        match order {
            ContractionOrder::IntermediateCost => {
                self.execute::<Strat, Incremental<MinIntermediateCost>, LT, L, FL>(lib, fn_lib)
            }
            ContractionOrder::ResultRank => {
                self.execute::<Strat, Incremental<MinResultRank>, LT, L, FL>(lib, fn_lib)
            }
            ContractionOrder::SmallestDegree => {
                self.execute::<Strat, Incremental<SmallestDegree>, LT, L, FL>(lib, fn_lib)
            }
            ContractionOrder::DagWork => {
                self.execute::<Strat, Incremental<MinDagWork>, LT, L, FL>(lib, fn_lib)
            }
        }
    }

    #[allow(clippy::result_large_err)]
    /// Executes this network like [`Self::execute`] with [`Sequential`]
    /// scheduling and returns the plan of that execution.
    ///
    /// The plan records every batch of ready operations and the tensor pairs
    /// that `C` contracted inside every product. [`Self::execute_with_plan`]
    /// replays it on a network with the same graph, such as another clone of
    /// the template that this network was cloned from, with other tensor and
    /// scalar values. See [`ExecutionPlan`] for an example.
    ///
    /// # Errors
    ///
    /// Returns an error if `C` rewrites products in place
    /// ([`ContractionStrategy::SUPPORTS_PARTIAL_GRAPH_REWRITE`]), whose
    /// executions cannot be replayed. Otherwise fails as [`Self::execute`].
    pub fn execute_recorded<C, LT, L, FL>(
        &mut self,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<ExecutionPlan<FK>, TensorNetworkError<K, FK>>
    where
        C: ContractionStrategy<Store, L, K, FK, Aind>,
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
    {
        Self::check_replayable::<C, L>()?;
        self.begin_execution::<LT, L, FL>(lib)?;
        let mut plan = ExecutionPlan::new(GraphStructure::of(&self.graph));
        run_sequential_batches::<C, Store, FL, L, K, FK, Aind>(
            &mut self.store,
            &mut self.graph,
            lib,
            fn_lib,
            SequentialScope::Everything,
            &mut BatchSchedule::Record(&mut plan),
        )?;
        self.complete_execution::<LT, L, FL>()?;
        Ok(plan)
    }

    #[allow(clippy::result_large_err)]
    /// Executes this network with the batches and product pairs of `plan`.
    ///
    /// `plan` must come from [`Self::execute_recorded`] with the same `C` on a
    /// network with the same graph structure and slot connectivity.
    /// Intermediate batches are replayed without rescanning the graph (a final
    /// readiness check still verifies that no ready operations remain after the
    /// last recorded batch) and recorded pairs are not rescored; products whose
    /// values make a recorded pair unavailable contract their remaining
    /// operands with `C`. The result equals that of [`Self::execute`] with
    /// [`Sequential`] up to the contraction order. See [`ExecutionPlan`] for an
    /// example.
    ///
    /// # Errors
    ///
    /// Returns [`TensorNetworkError::UnsupportedPlanStrategy`] if `C` rewrites
    /// products in place, or [`TensorNetworkError::ExecutionPlanMismatch`] if
    /// the network's graph structure or slot connectivity differs from the
    /// recorded plan, a recorded operation is not ready, or ready operations
    /// remain after the last recorded batch. Otherwise fails as
    /// [`Self::execute`].
    pub fn execute_with_plan<C, LT, L, FL>(
        &mut self,
        plan: &ExecutionPlan<FK>,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        C: ContractionStrategy<Store, L, K, FK, Aind>,
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug + PartialEq,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
    {
        Self::check_replayable::<C, L>()?;
        self.begin_execution::<LT, L, FL>(lib)?;
        if !plan.structure.matches(&self.graph, PartialEq::eq) {
            return Err(plan_mismatch());
        }
        run_sequential_batches::<C, Store, FL, L, K, FK, Aind>(
            &mut self.store,
            &mut self.graph,
            lib,
            fn_lib,
            SequentialScope::Everything,
            &mut BatchSchedule::Replay {
                plan,
                next: 0,
                same_op: PartialEq::eq,
            },
        )?;
        self.complete_execution::<LT, L, FL>()
    }

    // TensorNetworkError is returned by value across Network's execution API.
    #[allow(clippy::result_large_err)]
    /// Executes this network with the [`ExecutionPlan`] in `plan`, or records one
    /// there if it is empty.
    ///
    /// Copies of one template share `plan`, so only the first of them searches
    /// for a contraction order ([`Self::execute_recorded`]) and the later ones
    /// replay it ([`Self::execute_with_plan`]). Every caller sharing `plan` must
    /// use the same contraction strategy `C` on clones of the same template; see
    /// [`ExecutionPlan`] for a full record-and-replay example. Threads never wait
    /// for each other: those that start before a plan exists each record one, and
    /// the first is kept.
    ///
    /// # Errors
    ///
    /// Fails as [`Self::execute_recorded`] or [`Self::execute_with_plan`].
    pub fn execute_planned<C, LT, L, FL>(
        &mut self,
        plan: &OnceLock<ExecutionPlan<FK>>,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        C: ContractionStrategy<Store, L, K, FK, Aind>,
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug + PartialEq,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
    {
        if let Some(recorded) = plan.get() {
            return self.execute_with_plan::<C, LT, L, FL>(recorded, lib, fn_lib);
        }
        let recorded = self.execute_recorded::<C, LT, L, FL>(lib, fn_lib)?;
        // A plan that another thread recorded meanwhile is as good as this one.
        let _ = plan.set(recorded);
        Ok(())
    }

    /// Rejects contraction strategies that rewrite products in place, whose
    /// executions are not recorded in batches.
    #[allow(clippy::result_large_err)]
    fn check_replayable<C, L>() -> Result<(), TensorNetworkError<K, FK>>
    where
        C: ContractionStrategy<Store, L, K, FK, Aind>,
        K: Display,
        FK: Display,
    {
        if C::SUPPORTS_PARTIAL_GRAPH_REWRITE {
            return Err(TensorNetworkError::UnsupportedPlanStrategy);
        }
        Ok(())
    }

    /// Prepares the graph for execution: rejects bound ports, merges nested
    /// sums and products, and traces the self-loops present before execution.
    #[allow(clippy::result_large_err)]
    fn begin_execution<LT, L, FL>(&mut self, lib: &L) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
    {
        begin_graph_execution::<Store, L, FL, K, FK, Aind>(&mut self.graph, &mut self.store, lib)
    }

    /// Materializes a terminal lazy sum, drops unreferenced values, and
    /// refreshes [`Self::state`] after execution.
    #[allow(clippy::result_large_err)]
    fn complete_execution<LT, L, FL>(&mut self) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK>,
        LT: LibraryTensor<WithIndices = T>,
        Store: ExecuteOp<FL, L, K, FK, Aind>,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone,
    {
        complete_graph_execution::<Store, L, FL, K, FK, Aind>(&mut self.graph, &mut self.store)?;
        self.state = self.graph.state();
        Ok(())
    }
}

/// Shared in-place execution driver behind [`Network::execute`] and
/// component-sharing execution.
///
/// It prepares the graph ([`begin_graph_execution`]), runs `Strat`, and
/// completes the result ([`complete_graph_execution`]). The executor owns every
/// payload the graph references.
fn execute_graph<Strat, C, E, L, FL, K, FK, Aind>(
    graph: &mut NetworkGraph<K, FK, Aind>,
    executor: &mut E,
    lib: &L,
    fn_lib: &FL,
) -> Result<(), TensorNetworkError<K, FK>>
where
    Strat: ExecutionStrategy<E, FL, L, K, FK, Aind>,
    C: ContractionStrategy<E, L, K, FK, Aind>,
    E: ExecuteOp<FL, L, K, FK, Aind>,
    E::Tensor: Clone
        + Ref
        + FastTensorSum
        + ScalarMul<E::Scalar, Output = E::Tensor>
        + for<'a> AddAssign<<E::Tensor as Ref>::Ref<'a>>,
    E::Scalar: Clone,
    K: Display + Clone + Debug,
    FK: Display + Clone + Debug,
    Aind: AbsInd,
{
    begin_graph_execution::<E, L, FL, K, FK, Aind>(graph, executor, lib)?;
    Strat::execute_all::<C>(executor, graph, lib, fn_lib)?;
    complete_graph_execution::<E, L, FL, K, FK, Aind>(graph, executor)
}

/// Prepares `graph` for execution: rejects bound ports, merges nested sums and
/// products, and traces the self-loops present before execution.
fn begin_graph_execution<E, L, FL, K, FK, Aind>(
    graph: &mut NetworkGraph<K, FK, Aind>,
    executor: &mut E,
    lib: &L,
) -> Result<(), TensorNetworkError<K, FK>>
where
    E: ExecuteOp<FL, L, K, FK, Aind>,
    K: Display + Clone + Debug,
    FK: Display + Clone + Debug,
    Aind: AbsInd,
{
    ensure_unbound_ports(graph)?;
    {
        let _span = profile::span(Timer::MergeOps);
        profile::bump(Counter::MergeOps, 1);
        graph.merge_ops();
    }
    if executor.execute_self_loop_traces(graph, lib)? {
        executor.retain_graph_tensors(graph);
    }
    Ok(())
}

/// Materializes a terminal lazy sum of `graph` and drops the values it no
/// longer references.
fn complete_graph_execution<E, L, FL, K, FK, Aind>(
    graph: &mut NetworkGraph<K, FK, Aind>,
    executor: &mut E,
) -> Result<(), TensorNetworkError<K, FK>>
where
    E: ExecuteOp<FL, L, K, FK, Aind>,
    E::Tensor: Clone
        + Ref
        + FastTensorSum
        + ScalarMul<E::Scalar, Output = E::Tensor>
        + for<'a> AddAssign<<E::Tensor as Ref>::Ref<'a>>,
    E::Scalar: Clone,
    K: Display + Clone + Debug,
    FK: Display + Clone + Debug,
    Aind: AbsInd,
{
    // Automatic deferral is internal to execution. Keep the ordinary
    // terminal result available through result(), including sums below a
    // negation or a product. Explicit lazy execution retains its opt-in API.
    if !profile::lazy_tensor_sums()
        && let Ok((NetworkNode::Leaf(leaf), root, _)) = graph.result()
    {
        let materialized = match leaf {
            NetworkLeaf::TensorSum(indices) => {
                Some(materialize_tensor_sum(executor, indices, None))
            }
            NetworkLeaf::ScaledTensorSum(terms) => {
                Some(materialize_scaled_tensors(executor, terms, None))
            }
            _ => None,
        };
        if let Some(leaf) = materialized {
            graph.graph[root] = NetworkNode::Leaf(leaf);
            graph.invalidate_logical_layout(root);
            executor.set_stored_leaf_order(graph, root, None)?;
        }
    }
    executor.retain_graph_tensors(graph);
    Ok(())
}

/// Rejects component execution of a graph with bound tensor ports.
fn ensure_unbound_ports<K, FK, Aind>(
    graph: &NetworkGraph<K, FK, Aind>,
) -> Result<(), TensorNetworkError<K, FK>>
where
    K: Display + Debug,
    FK: Display + Debug,
    Aind: AbsInd,
{
    if graph.has_bound_ports() {
        return Err(eyre!("materialize bound tensor ports before component execution").into());
    }
    Ok(())
}

fn execute_next_self_loop_trace<LT, L, K, FK, Aind, Store>(
    store: &mut Store,
    graph: &mut NetworkGraph<K, FK, Aind>,
    lib: &L,
) -> Result<bool, TensorNetworkError<K, FK>>
where
    Store: NetworkStoreAccess,
    Store::Tensor: HasStructure
        + TensorStructure
        + Clone
        + Trace
        + Ref
        + FastTensorSum
        + ScalarMul<Store::Scalar, Output = Store::Tensor>
        + for<'a> AddAssign<<Store::Tensor as Ref>::Ref<'a>>
        + From<LT::WithIndices>,
    Store::Scalar: Clone,
    LT: LibraryTensor + Clone,
    L: Library<<Store::Tensor as HasStructure>::Structure, Key = K, Value = Canonicalized<LT>>,
    K: Display + Debug,
    FK: Display + Debug,
    Aind: AbsInd,
    LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
    <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
    <<Store::Tensor as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
{
    let Some(node) = graph.graph.iter_nodes().find_map(|(node, crown, data)| {
        if !matches!(data, NetworkNode::Leaf(_)) {
            return None;
        }

        crown
            .clone()
            .any(|hedge| graph.graph[[&hedge]].is_slot() && graph.graph.is_self_loop(hedge))
            .then_some(node)
    }) else {
        return Ok(false);
    };

    let traced = match &graph.graph[node] {
        NetworkNode::Leaf(NetworkLeaf::LocalTensor(local)) => {
            checked_internal_contract(store.tensor(*local))?
        }
        NetworkNode::Leaf(NetworkLeaf::LibraryKey { .. }) => {
            checked_internal_contract(&Store::Tensor::from(graph.get_lib_data(lib, node)?))?
        }
        NetworkNode::Leaf(NetworkLeaf::TensorSum(indices)) => {
            let materialized = materialize_tensor_sum::<K, Aind, Store>(store, indices, None);
            let NetworkLeaf::LocalTensor(local) = materialized else {
                unreachable!("materialized tensor sum is a local tensor")
            };
            checked_internal_contract(store.tensor(local))?
        }
        NetworkNode::Leaf(NetworkLeaf::ScaledTensor(term)) => {
            let materialized = materialize_scaled_tensors::<K, Aind, Store>(
                store,
                std::slice::from_ref(term),
                None,
            );
            let NetworkLeaf::LocalTensor(local) = materialized else {
                unreachable!("materialized tensor term is a local tensor")
            };
            checked_internal_contract(store.tensor(local))?
        }
        NetworkNode::Leaf(NetworkLeaf::ScaledTensorSum(terms)) => {
            let materialized = materialize_scaled_tensors::<K, Aind, Store>(store, terms, None);
            let NetworkLeaf::LocalTensor(local) = materialized else {
                unreachable!("materialized tensor terms are a local tensor")
            };
            checked_internal_contract(store.tensor(local))?
        }
        NetworkNode::Leaf(NetworkLeaf::Scalar(_)) => return Ok(false),
        NetworkNode::Op(_) => unreachable!("self-loop trace search only selects tensor leaves"),
    };

    let traced_position = store.push_tensor(traced);
    graph.replace_node_deleting_self_loop_slots(
        node,
        NetworkNode::Leaf(NetworkLeaf::LocalTensor(traced_position)),
    );
    graph.set_stored_leaf_order(node, &*store, None)?;

    Ok(true)
}

fn execute_next_self_loop_trace_ignoring<LT, L, K, FK, Aind, Store>(
    store: &mut Store,
    graph: &mut NetworkGraph<K, FK, Aind>,
    lib: &L,
    ignored: &mut SuBitGraph,
) -> Result<bool, TensorNetworkError<K, FK>>
where
    Store: NetworkStoreAccess,
    Store::Tensor: HasStructure
        + TensorStructure
        + Clone
        + Trace
        + Ref
        + FastTensorSum
        + ScalarMul<Store::Scalar, Output = Store::Tensor>
        + for<'a> AddAssign<<Store::Tensor as Ref>::Ref<'a>>
        + From<LT::WithIndices>,
    Store::Scalar: Clone,
    LT: LibraryTensor + Clone,
    L: Library<<Store::Tensor as HasStructure>::Structure, Key = K, Value = Canonicalized<LT>>,
    K: Display + Debug,
    FK: Display + Debug,
    Aind: AbsInd,
    LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
    <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
    <<Store::Tensor as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
{
    let Some(node) = graph.graph.iter_nodes().find_map(|(node, crown, data)| {
        if !matches!(data, NetworkNode::Leaf(_)) {
            return None;
        }

        crown
            .clone()
            .any(|hedge| {
                !ignored.includes(&hedge)
                    && graph.graph[[&hedge]].is_slot()
                    && graph.graph.is_self_loop(hedge)
            })
            .then_some(node)
    }) else {
        return Ok(false);
    };

    let traced = match &graph.graph[node] {
        NetworkNode::Leaf(NetworkLeaf::LocalTensor(local)) => {
            checked_internal_contract(store.tensor(*local))?
        }
        NetworkNode::Leaf(NetworkLeaf::LibraryKey { .. }) => {
            checked_internal_contract(&Store::Tensor::from(graph.get_lib_data(lib, node)?))?
        }
        NetworkNode::Leaf(NetworkLeaf::TensorSum(indices)) => {
            let materialized = materialize_tensor_sum::<K, Aind, Store>(store, indices, None);
            let NetworkLeaf::LocalTensor(local) = materialized else {
                unreachable!("materialized tensor sum is a local tensor")
            };
            checked_internal_contract(store.tensor(local))?
        }
        NetworkNode::Leaf(NetworkLeaf::ScaledTensor(term)) => {
            let materialized = materialize_scaled_tensors::<K, Aind, Store>(
                store,
                std::slice::from_ref(term),
                None,
            );
            let NetworkLeaf::LocalTensor(local) = materialized else {
                unreachable!("materialized tensor term is a local tensor")
            };
            checked_internal_contract(store.tensor(local))?
        }
        NetworkNode::Leaf(NetworkLeaf::ScaledTensorSum(terms)) => {
            let materialized = materialize_scaled_tensors::<K, Aind, Store>(store, terms, None);
            let NetworkLeaf::LocalTensor(local) = materialized else {
                unreachable!("materialized tensor terms are a local tensor")
            };
            checked_internal_contract(store.tensor(local))?
        }
        NetworkNode::Leaf(NetworkLeaf::Scalar(_)) => return Ok(false),
        NetworkNode::Op(_) => unreachable!("self-loop trace search only selects tensor leaves"),
    };

    let traced_position = store.push_tensor(traced);
    graph.replace_node_ignoring_self_loop_slots(
        node,
        NetworkNode::Leaf(NetworkLeaf::LocalTensor(traced_position)),
        ignored,
    );
    graph.set_stored_leaf_order(node, &*store, Some(ignored))?;

    Ok(true)
}

impl<S, T, Sc, K, FK, Aind: AbsInd> Network<NetworkStore<T, Sc>, K, FK, Aind>
where
    T: HasStructure<Structure = S>,
{
    #[allow(clippy::result_large_err)]
    /// Executes independent ready operations in parallel when the runtime and
    /// contraction strategy permit it.
    ///
    /// This is the specialized counterpart of [`Self::execute`] for a concrete
    /// [`NetworkStore`]. It uses [`Parallel`], which falls back to sequential
    /// execution when Symbolica's Rayon execution is unavailable or the
    /// strategy needs incremental graph rewrites.
    ///
    /// The current specialized path rewrites `graph` and `store` but does not
    /// refresh the cached [`Self::state`]. Use a result accessor to validate the
    /// final kind rather than relying on `state` after this call.
    ///
    /// # Errors
    ///
    /// Has the same non-transactional failure behavior as [`Self::execute`].
    pub fn execute_parallel<C, LT, L, FL>(
        &mut self,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display + Clone + Debug + Send + Sync,
        FK: Display + Clone + Debug + Send + Sync,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK> + Sync,
        LT: LibraryTensor<WithIndices = T>,
        NetworkStore<T, Sc>: ExecuteOp<FL, L, K, FK, Aind, Tensor = T, Scalar = Sc>,
        for<'a> NetworkStoreOverlay<'a, T, Sc>:
            ExecuteOp<FL, L, K, FK, Aind, Tensor = T, Scalar = Sc>,
        C: ContractionStrategy<NetworkStore<T, Sc>, L, K, FK, Aind>,
        for<'a> C: ContractionStrategy<NetworkStoreOverlay<'a, T, Sc>, L, K, FK, Aind>,
        T: Clone
            + Send
            + Sync
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone + Send + Sync,
        Aind: Send + Sync,
    {
        if self.graph.has_bound_ports() {
            return Err(
                eyre::eyre!("materialize bound tensor ports before component execution").into(),
            );
        }
        {
            let _span = profile::span(Timer::MergeOps);
            profile::bump(Counter::MergeOps, 1);
            self.merge_ops();
        }
        Parallel::execute_all::<T, Sc, L, FL, K, FK, Aind, C>(
            &mut self.store,
            &mut self.graph,
            lib,
            fn_lib,
        )?;
        // Match the terminal materialization contract of sequential execution.
        self.complete_execution::<LT, L, FL>()
    }

    /// Executes independent ready operations in parallel with the contraction
    /// strategy `order` names.
    ///
    /// This is the runtime-order counterpart of [`Self::execute_parallel`] and
    /// runs [`ExecutionMode::Parallel`], which the store-generic
    /// [`Self::execute_with_order`] rejects. See [`Self::execute_with_order`]
    /// for a runnable example of choosing a [`ContractionOrder`] at runtime.
    ///
    /// # Errors
    ///
    /// Has the same failure behavior as [`Self::execute_parallel`].
    pub fn execute_parallel_with_order<LT, L, FL>(
        &mut self,
        order: ContractionOrder,
        lib: &L,
        fn_lib: &FL,
    ) -> Result<(), TensorNetworkError<K, FK>>
    where
        K: Display + Clone + Debug + Send + Sync,
        FK: Display + Clone + Debug + Send + Sync,
        L: Library<S, Key = K, Value = Canonicalized<LT>> + Sync,
        FL: FunctionLibrary<T, Sc, Key = FK> + Sync,
        LT: LibraryTensor<WithIndices = T>,
        NetworkStore<T, Sc>: ExecuteOp<FL, L, K, FK, Aind, Tensor = T, Scalar = Sc>,
        for<'a> NetworkStoreOverlay<'a, T, Sc>:
            ExecuteOp<FL, L, K, FK, Aind, Tensor = T, Scalar = Sc>,
        MinIntermediateCost: ContractionStrategy<NetworkStore<T, Sc>, L, K, FK, Aind>,
        for<'a> MinIntermediateCost:
            ContractionStrategy<NetworkStoreOverlay<'a, T, Sc>, L, K, FK, Aind>,
        MinResultRank: ContractionStrategy<NetworkStore<T, Sc>, L, K, FK, Aind>,
        for<'a> MinResultRank: ContractionStrategy<NetworkStoreOverlay<'a, T, Sc>, L, K, FK, Aind>,
        SmallestDegree: ContractionStrategy<NetworkStore<T, Sc>, L, K, FK, Aind>,
        for<'a> SmallestDegree: ContractionStrategy<NetworkStoreOverlay<'a, T, Sc>, L, K, FK, Aind>,
        MinDagWork: ContractionStrategy<NetworkStore<T, Sc>, L, K, FK, Aind>,
        for<'a> MinDagWork: ContractionStrategy<NetworkStoreOverlay<'a, T, Sc>, L, K, FK, Aind>,
        T: Clone
            + Send
            + Sync
            + Ref
            + FastTensorSum
            + ScalarMul<Sc, Output = T>
            + for<'a> AddAssign<<T as Ref>::Ref<'a>>,
        Sc: Clone + Send + Sync,
        Aind: Send + Sync,
    {
        match order {
            ContractionOrder::IntermediateCost => {
                self.execute_parallel::<MinIntermediateCost, LT, L, FL>(lib, fn_lib)
            }
            ContractionOrder::ResultRank => {
                self.execute_parallel::<MinResultRank, LT, L, FL>(lib, fn_lib)
            }
            ContractionOrder::SmallestDegree => {
                self.execute_parallel::<SmallestDegree, LT, L, FL>(lib, fn_lib)
            }
            ContractionOrder::DagWork => {
                self.execute_parallel::<MinDagWork, LT, L, FL>(lib, fn_lib)
            }
        }
    }
}

impl<LT, L, K, FK, FL, Aind, Store> ExecuteOp<FL, L, K, FK, Aind> for Store
where
    LT: LibraryTensor + Clone,
    Store: NetworkStoreAccess,
    Store::Tensor: ScalarTensor
        + TensorStructure
        + Neg<Output = Store::Tensor>
        + Clone
        + Trace
        + Ref
        + FastTensorSum
        + Contract<LCM = Store::Tensor>
        + ScalarMul<Store::Scalar, Output = Store::Tensor>
        + for<'a> AddAssign<<Store::Tensor as Ref>::Ref<'a>>
        + AddAssign<LT::WithIndices>
        + From<LT::WithIndices>
        + AtomSumShapeDiagnostics,
    L: Library<<Store::Tensor as HasStructure>::Structure, Key = K, Value = Canonicalized<LT>>,
    Store::Scalar: Neg<Output = Store::Scalar>
        + RefOne
        + Div<Output = Store::Scalar>
        + for<'a> AddAssign<<Store::Scalar as Ref>::Ref<'a>>
        + Clone
        + for<'a> AddAssign<<Store::Tensor as HasStructure>::ScalarRef<'a>>
        + From<<Store::Tensor as HasStructure>::Scalar>
        + Into<<Store::Tensor as HasStructure>::Scalar>
        + Ref
        + for<'a> MulAssign<<Store::Scalar as Ref>::Ref<'a>>
        + 'static,
    K: Display + Debug + Clone,
    FK: Display + Debug + Clone,
    FL: FunctionLibrary<Store::Tensor, Store::Scalar, Key = FK>,
    Aind: AbsInd,
    LT::WithIndices: ApplyPendingIndexPermutation<Output = LT::WithIndices>,
    <<LT::WithIndices as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
    <<Store::Tensor as HasStructure>::Structure as TensorStructure>::Slot:
        IsAbstractSlot<Aind = Aind>,
{
    fn inspect_graph_library_tensors(
        &mut self,
        graph: &NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<(), Box<TensorNetworkError<K, FK>>> {
        if !self.needs_library_tensor_inspection() {
            return Ok(());
        }
        for (node, _, data) in graph.graph.iter_nodes() {
            if matches!(data, NetworkNode::Leaf(NetworkLeaf::LibraryKey { .. })) {
                let tensor = Store::Tensor::from(graph.get_lib_data(lib, node).map_err(Box::new)?);
                self.inspect_library_tensor(tensor);
            }
        }
        Ok(())
    }

    fn execute_self_loop_traces(
        &mut self,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
    ) -> Result<bool, TensorNetworkError<K, FK>> {
        let mut did_trace = false;
        while execute_next_self_loop_trace::<LT, L, K, FK, Aind, Self>(self, graph, lib)? {
            did_trace = true;
        }

        Ok(did_trace)
    }

    fn execute_self_loop_traces_ignoring(
        &mut self,
        graph: &mut NetworkGraph<K, FK, Aind>,
        lib: &L,
        ignored: &mut SuBitGraph,
    ) -> Result<bool, TensorNetworkError<K, FK>> {
        let mut did_trace = false;
        while execute_next_self_loop_trace_ignoring::<LT, L, K, FK, Aind, Self>(
            self, graph, lib, ignored,
        )? {
            did_trace = true;
        }

        Ok(did_trace)
    }

    fn set_stored_leaf_order(
        &self,
        graph: &mut NetworkGraph<K, FK, Aind>,
        node: NodeIndex,
        ignored: Option<&SuBitGraph>,
    ) -> Result<(), TensorNetworkError<K, FK>> {
        Ok(graph.set_stored_leaf_order(node, self, ignored)?)
    }

    fn execute<C: ContractionStrategy<Self, L, K, FK, Aind>>(
        &mut self,
        graph: &NetworkGraph<K, FK, Aind>,
        operation: &NetworkOperation<FK>,
        lib: &L,
        fn_lib: &FL,
        replay: Option<&ProductPairs>,
        record: Option<&mut ProductPairs>,
    ) -> Result<NetworkLeaf<K, Aind>, TensorNetworkError<K, FK>> {
        let _execute_span = profile::span(Timer::ExecuteOp);
        let op = operation.op().clone();
        let op_timer = match &op {
            NetworkOp::Neg => {
                profile::bump(Counter::ExecuteNeg, 1);
                Timer::ExecuteNeg
            }
            NetworkOp::Product => {
                profile::bump(Counter::ExecuteProduct, 1);
                Timer::ExecuteProduct
            }
            NetworkOp::Sum => {
                profile::bump(Counter::ExecuteSum, 1);
                Timer::ExecuteSum
            }
            NetworkOp::Function(_) => {
                profile::bump(Counter::ExecuteFunction, 1);
                Timer::ExecuteFunction
            }
            NetworkOp::Power(_) => {
                profile::bump(Counter::ExecutePower, 1);
                Timer::ExecutePower
            }
        };
        let _op_span = profile::span(op_timer);
        match op {
            NetworkOp::Neg => {
                if operation.children().len() != 1 {
                    return Err(TensorNetworkError::MoreThanOneNeg);
                }
                let child_id = operation.children()[0];
                if let NetworkNode::Leaf(leaf) = &graph.graph[child_id] {
                    let new_node = match leaf {
                        NetworkLeaf::Scalar(s) => {
                            let s = self.scalar_ref(*s).clone().neg();
                            let pos = self.push_scalar(s);

                            NetworkLeaf::Scalar(pos.into())
                        }
                        NetworkLeaf::LibraryKey { .. } => {
                            let inds = graph.get_lib_data(lib, child_id)?;

                            let t = Store::Tensor::from(inds).neg();
                            let pos = self.push_tensor(t);
                            NetworkLeaf::LocalTensor(pos)
                        }
                        NetworkLeaf::LocalTensor(t) => {
                            let t = self.tensor(*t).clone().neg();
                            let pos = self.push_tensor(t);
                            NetworkLeaf::LocalTensor(pos)
                        }
                        NetworkLeaf::TensorSum(indices) => {
                            let mut negated = Vec::with_capacity(indices.len());
                            for index in indices {
                                let tensor = self.tensor(*index).clone().neg();
                                negated.push(self.push_tensor(tensor));
                            }
                            NetworkLeaf::TensorSum(negated)
                        }
                        NetworkLeaf::ScaledTensor(term) => {
                            let term = if let Some(scalar) = term.scale {
                                let scalar = self.scalar_ref(scalar).clone().neg();
                                ScaledTensorRef::scaled(term.tensor, self.push_scalar(scalar))
                            } else {
                                let tensor = self.tensor(term.tensor).clone().neg();
                                ScaledTensorRef::tensor(self.push_tensor(tensor))
                            };
                            NetworkLeaf::ScaledTensor(term)
                        }
                        NetworkLeaf::ScaledTensorSum(terms) => {
                            let mut negated = Vec::with_capacity(terms.len());
                            for term in terms {
                                if let Some(scalar) = term.scale {
                                    let scalar = self.scalar_ref(scalar).clone().neg();
                                    negated.push(ScaledTensorRef::scaled(
                                        term.tensor,
                                        self.push_scalar(scalar),
                                    ));
                                } else {
                                    let tensor = self.tensor(term.tensor).clone().neg();
                                    negated.push(ScaledTensorRef::tensor(self.push_tensor(tensor)));
                                }
                            }
                            NetworkLeaf::ScaledTensorSum(negated)
                        }
                    };
                    Ok(new_node)
                } else {
                    Err(TensorNetworkError::ChildlessNeg)
                }
            }
            NetworkOp::Product => {
                // println!("Doing Product");
                C::contract(self, graph, operation, lib, replay, record)
            }
            NetworkOp::Sum => {
                let profile_sum = profile::enabled()
                    && (operation.leaf_count() > LARGE_SUM_PROFILE_THRESHOLD || profile::verbose());
                let sum_start = profile_sum.then(std::time::Instant::now);
                if profile_sum {
                    eprintln!(
                        "spenso_profile execute.sum_start leaves={} children={} subgraph_hedges={}",
                        operation.leaf_count(),
                        operation.children().len(),
                        operation.hedges().len(),
                    );
                }

                let target_start = profile_sum.then(std::time::Instant::now);
                let mut targets = Vec::new();
                let mut scalar_targets = 0usize;
                let mut tensor_targets = 0usize;
                let mut library_targets = 0usize;
                for node in operation.children() {
                    if let NetworkNode::Leaf(l) = &graph.graph[*node] {
                        match l {
                            NetworkLeaf::Scalar(_) => scalar_targets += 1,
                            NetworkLeaf::LocalTensor(_)
                            | NetworkLeaf::TensorSum(_)
                            | NetworkLeaf::ScaledTensor(_)
                            | NetworkLeaf::ScaledTensorSum(_) => tensor_targets += 1,
                            NetworkLeaf::LibraryKey { .. } => library_targets += 1,
                        }
                        targets.push((*node, l));
                    }
                }
                if let Some(target_start) = target_start {
                    eprintln!(
                        "spenso_profile execute.sum_targets leaves={} scalar_targets={} tensor_targets={} library_targets={} elapsed_ms={:.3}",
                        targets.len(),
                        scalar_targets,
                        tensor_targets,
                        library_targets,
                        target_start.elapsed().as_secs_f64() * 1000.0,
                    );
                }
                #[cfg(feature = "symbolica")]
                if profile_sum {
                    log_sum_leaf_atom_shapes::<K, FK, Aind, Self, LT, L>(
                        self, graph, &targets, lib,
                    );
                }

                let (nf, first) = &targets[0];

                #[cfg(feature = "symbolica")]
                if let Some(new_node) = try_atom_scalar_sum(self, &targets) {
                    if let Some(sum_start) = sum_start {
                        eprintln!(
                            "spenso_profile execute.sum_done leaves={} elapsed_ms={:.3}",
                            targets.len(),
                            sum_start.elapsed().as_secs_f64() * 1000.0,
                        );
                    }
                    return Ok(new_node);
                }

                if let Some(new_node) = try_balanced_scalar_sum(self, &targets, sum_start) {
                    if let Some(sum_start) = sum_start {
                        eprintln!(
                            "spenso_profile execute.sum_done leaves={} elapsed_ms={:.3}",
                            targets.len(),
                            sum_start.elapsed().as_secs_f64() * 1000.0,
                        );
                    }
                    return Ok(new_node);
                }

                if let Some(new_node) = try_balanced_tensor_sum::<K, FK, Aind, Self, LT, L>(
                    self, graph, &targets, lib, sum_start,
                ) {
                    if let Some(sum_start) = sum_start {
                        eprintln!(
                            "spenso_profile execute.sum_done leaves={} elapsed_ms={:.3}",
                            targets.len(),
                            sum_start.elapsed().as_secs_f64() * 1000.0,
                        );
                    }
                    return Ok(new_node);
                }

                let new_node = match first {
                    NetworkLeaf::Scalar(s) => {
                        let mut accumulator = self.scalar_ref(*s).clone();

                        for (offset, (_, t)) in targets[1..].iter().enumerate() {
                            let add_start = std::time::Instant::now();
                            match t {
                                NetworkLeaf::Scalar(s) => {
                                    accumulator += self.scalar_ref(*s).refer();
                                }
                                NetworkLeaf::LocalTensor(t) => {
                                    if let Some(s) = self.tensor(*t).scalar_ref() {
                                        accumulator += s;
                                    } else {
                                        return Err(TensorNetworkError::NotAllScalars(
                                            "".to_string(),
                                        ));
                                    }
                                }
                                NetworkLeaf::TensorSum(indices) => {
                                    for index in indices {
                                        if let Some(s) = self.tensor(*index).scalar_ref() {
                                            accumulator += s;
                                        } else {
                                            return Err(TensorNetworkError::NotAllScalars(
                                                "".to_string(),
                                            ));
                                        }
                                    }
                                }
                                NetworkLeaf::ScaledTensor(term) => {
                                    let materialized = materialize_scaled_tensors::<K, Aind, Self>(
                                        self,
                                        std::slice::from_ref(term),
                                        None,
                                    );
                                    let NetworkLeaf::LocalTensor(index) = materialized else {
                                        unreachable!("materialized tensor term is a local tensor")
                                    };
                                    if let Some(s) = self.tensor(index).scalar_ref() {
                                        accumulator += s;
                                    } else {
                                        return Err(TensorNetworkError::NotAllScalars(
                                            "".to_string(),
                                        ));
                                    }
                                }
                                NetworkLeaf::ScaledTensorSum(terms) => {
                                    let materialized = materialize_scaled_tensors::<K, Aind, Self>(
                                        self, terms, None,
                                    );
                                    let NetworkLeaf::LocalTensor(index) = materialized else {
                                        unreachable!("materialized tensor terms are a local tensor")
                                    };
                                    if let Some(s) = self.tensor(index).scalar_ref() {
                                        accumulator += s;
                                    } else {
                                        return Err(TensorNetworkError::NotAllScalars(
                                            "".to_string(),
                                        ));
                                    }
                                }
                                NetworkLeaf::LibraryKey { .. } => {
                                    return Err(TensorNetworkError::ScalarLibSum("".to_string()));
                                }
                            }
                            log_sum_add(sum_start, offset + 2, targets.len(), add_start);
                        }

                        let pos = self.push_scalar(accumulator);
                        NetworkLeaf::Scalar(pos.into())
                    }
                    NetworkLeaf::LocalTensor(t) => {
                        let mut accumulator = self.tensor(*t).clone();
                        if accumulator.is_scalar() {
                            let mut accumulator =
                                Store::Scalar::from(accumulator.scalar().unwrap());

                            for (offset, (_, t)) in targets[1..].iter().enumerate() {
                                let add_start = std::time::Instant::now();
                                match t {
                                    NetworkLeaf::Scalar(s) => {
                                        accumulator += self.scalar_ref(*s).refer();
                                    }
                                    NetworkLeaf::LocalTensor(t) => {
                                        if let Some(s) = self.tensor(*t).scalar_ref() {
                                            accumulator += s;
                                        } else {
                                            return Err(TensorNetworkError::NotAllScalars(
                                                "".to_string(),
                                            ));
                                        }
                                    }
                                    NetworkLeaf::TensorSum(indices) => {
                                        for index in indices {
                                            if let Some(s) = self.tensor(*index).scalar_ref() {
                                                accumulator += s;
                                            } else {
                                                return Err(TensorNetworkError::NotAllScalars(
                                                    "".to_string(),
                                                ));
                                            }
                                        }
                                    }
                                    NetworkLeaf::ScaledTensor(term) => {
                                        let materialized =
                                            materialize_scaled_tensors::<K, Aind, Self>(
                                                self,
                                                std::slice::from_ref(term),
                                                None,
                                            );
                                        let NetworkLeaf::LocalTensor(index) = materialized else {
                                            unreachable!(
                                                "materialized tensor term is a local tensor"
                                            )
                                        };
                                        if let Some(s) = self.tensor(index).scalar_ref() {
                                            accumulator += s;
                                        } else {
                                            return Err(TensorNetworkError::NotAllScalars(
                                                "".to_string(),
                                            ));
                                        }
                                    }
                                    NetworkLeaf::ScaledTensorSum(terms) => {
                                        let materialized =
                                            materialize_scaled_tensors::<K, Aind, Self>(
                                                self, terms, None,
                                            );
                                        let NetworkLeaf::LocalTensor(index) = materialized else {
                                            unreachable!(
                                                "materialized tensor terms are a local tensor"
                                            )
                                        };
                                        if let Some(s) = self.tensor(index).scalar_ref() {
                                            accumulator += s;
                                        } else {
                                            return Err(TensorNetworkError::NotAllScalars(
                                                "".to_string(),
                                            ));
                                        }
                                    }
                                    NetworkLeaf::LibraryKey { .. } => {
                                        return Err(TensorNetworkError::ScalarLibSum(
                                            "".to_string(),
                                        ));
                                    }
                                }
                                log_sum_add(sum_start, offset + 2, targets.len(), add_start);
                            }

                            let pos = self.push_scalar(accumulator);
                            NetworkLeaf::Scalar(pos.into())
                        } else {
                            for (offset, (nid, t)) in targets[1..].iter().enumerate() {
                                let add_start = std::time::Instant::now();
                                match t {
                                    NetworkLeaf::Scalar(_) => {
                                        return Err(TensorNetworkError::SumScalarTensor(
                                            "".to_string(),
                                        ));
                                    }
                                    NetworkLeaf::LocalTensor(t) => {
                                        accumulator += self.tensor(*t).refer();
                                    }
                                    NetworkLeaf::TensorSum(indices) => {
                                        for index in indices {
                                            accumulator += self.tensor(*index).refer();
                                        }
                                    }
                                    NetworkLeaf::ScaledTensor(term) => {
                                        let materialized =
                                            materialize_scaled_tensors::<K, Aind, Self>(
                                                self,
                                                std::slice::from_ref(term),
                                                None,
                                            );
                                        let NetworkLeaf::LocalTensor(index) = materialized else {
                                            unreachable!(
                                                "materialized tensor term is a local tensor"
                                            )
                                        };
                                        accumulator += self.tensor(index).refer();
                                    }
                                    NetworkLeaf::ScaledTensorSum(terms) => {
                                        let materialized =
                                            materialize_scaled_tensors::<K, Aind, Self>(
                                                self, terms, None,
                                            );
                                        let NetworkLeaf::LocalTensor(index) = materialized else {
                                            unreachable!(
                                                "materialized tensor terms are a local tensor"
                                            )
                                        };
                                        accumulator += self.tensor(index).refer();
                                    }
                                    NetworkLeaf::LibraryKey { .. } => {
                                        let with_index = graph.get_lib_data(lib, *nid)?;

                                        accumulator += with_index;
                                    }
                                }
                                log_sum_add(sum_start, offset + 2, targets.len(), add_start);
                            }

                            let pos = self.push_tensor(accumulator);

                            NetworkLeaf::LocalTensor(pos)
                        }
                    }
                    NetworkLeaf::LibraryKey { .. } => {
                        let inds = graph.get_lib_data(lib, *nf)?;
                        let mut accumulator = Store::Tensor::from(inds);
                        for (offset, (nid, t)) in targets[1..].iter().enumerate() {
                            let add_start = std::time::Instant::now();
                            match t {
                                NetworkLeaf::Scalar(_) => {
                                    return Err(TensorNetworkError::SumScalarTensor(
                                        "".to_string(),
                                    ));
                                }
                                NetworkLeaf::LocalTensor(t) => {
                                    accumulator += self.tensor(*t).refer();
                                }
                                NetworkLeaf::TensorSum(indices) => {
                                    for index in indices {
                                        accumulator += self.tensor(*index).refer();
                                    }
                                }
                                NetworkLeaf::ScaledTensor(term) => {
                                    let materialized = materialize_scaled_tensors::<K, Aind, Self>(
                                        self,
                                        std::slice::from_ref(term),
                                        None,
                                    );
                                    let NetworkLeaf::LocalTensor(index) = materialized else {
                                        unreachable!("materialized tensor term is a local tensor")
                                    };
                                    accumulator += self.tensor(index).refer();
                                }
                                NetworkLeaf::ScaledTensorSum(terms) => {
                                    let materialized = materialize_scaled_tensors::<K, Aind, Self>(
                                        self, terms, None,
                                    );
                                    let NetworkLeaf::LocalTensor(index) = materialized else {
                                        unreachable!("materialized tensor terms are a local tensor")
                                    };
                                    accumulator += self.tensor(index).refer();
                                }
                                NetworkLeaf::LibraryKey { .. } => {
                                    let with = graph.get_lib_data(lib, *nid)?;
                                    accumulator += with;
                                }
                            }
                            log_sum_add(sum_start, offset + 2, targets.len(), add_start);
                        }

                        let pos = self.push_tensor(accumulator);

                        NetworkLeaf::LocalTensor(pos)
                    }
                    NetworkLeaf::TensorSum(_)
                    | NetworkLeaf::ScaledTensor(_)
                    | NetworkLeaf::ScaledTensorSum(_) => {
                        return Err(TensorNetworkError::SumScalarTensor(
                            "lazy tensor sum mixed with scalar sum terms".to_string(),
                        ));
                    }
                };
                if let Some(sum_start) = sum_start {
                    eprintln!(
                        "spenso_profile execute.sum_done leaves={} elapsed_ms={:.3}",
                        targets.len(),
                        sum_start.elapsed().as_secs_f64() * 1000.0,
                    );
                }

                Ok(new_node)
            }
            NetworkOp::Function(f) => {
                if operation.children().len() != 1 {
                    return Err(TensorNetworkError::Other(eyre!(
                        "Cannot have more than one tensor argument to function"
                    )));
                }
                let child_id = operation.children()[0];
                if let NetworkNode::Leaf(leaf) = &graph.graph[child_id] {
                    let new_node = match leaf {
                        NetworkLeaf::Scalar(s) => {
                            let s = self.function_scalar_argument(self.scalar_ref(*s).clone());
                            let s = fn_lib.apply_scalar(&f, s)?;
                            let pos = self.push_scalar(s);

                            NetworkLeaf::Scalar(pos.into())
                        }
                        NetworkLeaf::LibraryKey { .. } => {
                            let inds = graph.get_lib_data(lib, child_id)?;
                            let t = fn_lib.apply(&f, Store::Tensor::from(inds))?;
                            let pos = self.push_tensor(t);
                            NetworkLeaf::LocalTensor(pos)
                        }
                        NetworkLeaf::LocalTensor(t) => {
                            let t = self.function_argument(self.tensor(*t).clone());
                            let t = fn_lib.apply(&f, t)?;
                            let pos = self.push_tensor(t);
                            NetworkLeaf::LocalTensor(pos)
                        }
                        NetworkLeaf::TensorSum(indices) => {
                            let materialized =
                                materialize_tensor_sum::<K, Aind, Self>(self, indices, None);
                            let NetworkLeaf::LocalTensor(index) = materialized else {
                                unreachable!("materialized tensor sum is a local tensor")
                            };
                            let t = self.function_argument(self.tensor(index).clone());
                            let t = fn_lib.apply(&f, t)?;
                            let pos = self.push_tensor(t);
                            NetworkLeaf::LocalTensor(pos)
                        }
                        NetworkLeaf::ScaledTensor(term) => {
                            let materialized = materialize_scaled_tensors::<K, Aind, Self>(
                                self,
                                std::slice::from_ref(term),
                                None,
                            );
                            let NetworkLeaf::LocalTensor(index) = materialized else {
                                unreachable!("materialized tensor term is a local tensor")
                            };
                            let t = self.function_argument(self.tensor(index).clone());
                            let t = fn_lib.apply(&f, t)?;
                            let pos = self.push_tensor(t);
                            NetworkLeaf::LocalTensor(pos)
                        }
                        NetworkLeaf::ScaledTensorSum(terms) => {
                            let materialized =
                                materialize_scaled_tensors::<K, Aind, Self>(self, terms, None);
                            let NetworkLeaf::LocalTensor(index) = materialized else {
                                unreachable!("materialized tensor terms are a local tensor")
                            };
                            let t = self.function_argument(self.tensor(index).clone());
                            let t = fn_lib.apply(&f, t)?;
                            let pos = self.push_tensor(t);
                            NetworkLeaf::LocalTensor(pos)
                        }
                    };
                    Ok(new_node)
                } else {
                    Err(TensorNetworkError::ChildlessNeg)
                }
            }
            NetworkOp::Power(pow) => {
                if operation.children().len() != 1 {
                    return Err(TensorNetworkError::Other(eyre!(
                        "Cannot have more than one tensor argument to power:{}",
                        graph.dot()
                    )));
                }
                let n = pow.unsigned_abs();
                let child_id = operation.children()[0];
                let NetworkNode::Leaf(leaf) = &graph.graph[child_id] else {
                    return Err(TensorNetworkError::ChildlessNeg);
                };
                if let NetworkLeaf::Scalar(si) = leaf {
                    if pow == 1 {
                        return Ok(leaf.clone());
                    }
                    let tensor = Store::Tensor::new_scalar(self.scalar_ref(*si).clone().into());
                    let power = |base| {
                        let base = Store::Scalar::from(base);
                        let mut result = base.ref_one();
                        for _ in 0..n {
                            result *= base.refer();
                        }
                        if pow < 0 {
                            result = result.ref_one() / result;
                        }
                        result
                    };
                    return if Store::Tensor::PRESERVE_SCALAR_METADATA {
                        let tensor = tensor.scalar_power(pow, |base| power(base).into());
                        Ok(NetworkLeaf::LocalTensor(self.push_tensor(tensor)))
                    } else {
                        let result = power(tensor.scalar_power_base().unwrap());
                        Ok(NetworkLeaf::Scalar(self.push_scalar(result).into()))
                    };
                }

                let (mut t, original) = match leaf {
                    NetworkLeaf::LibraryKey { key, .. } => {
                        let inds = graph.get_lib_data(lib, child_id)?;
                        (
                            Store::Tensor::from(inds),
                            NetworkLeaf::library_key(key.clone()),
                        )
                    }
                    NetworkLeaf::LocalTensor(ti) => {
                        (self.tensor(*ti).clone(), NetworkLeaf::LocalTensor(*ti))
                    }
                    NetworkLeaf::TensorSum(indices) => {
                        let materialized =
                            materialize_tensor_sum::<K, Aind, Self>(self, indices, None);
                        let NetworkLeaf::LocalTensor(ti) = materialized else {
                            unreachable!("materialized tensor sum is a local tensor")
                        };
                        (self.tensor(ti).clone(), materialized)
                    }
                    NetworkLeaf::ScaledTensor(term) => {
                        let materialized = materialize_scaled_tensors::<K, Aind, Self>(
                            self,
                            std::slice::from_ref(term),
                            None,
                        );
                        let NetworkLeaf::LocalTensor(ti) = materialized else {
                            unreachable!("materialized tensor term is a local tensor")
                        };
                        (self.tensor(ti).clone(), materialized)
                    }
                    NetworkLeaf::ScaledTensorSum(terms) => {
                        let materialized =
                            materialize_scaled_tensors::<K, Aind, Self>(self, terms, None);
                        let NetworkLeaf::LocalTensor(ti) = materialized else {
                            unreachable!("materialized tensor terms are a local tensor")
                        };
                        (self.tensor(ti).clone(), materialized)
                    }
                    NetworkLeaf::Scalar(_) => unreachable!("scalar power handled above"),
                };
                match pow {
                    0 => {
                        let one = self.scalar(0).ref_one();
                        let pos = self.push_scalar(one);
                        Ok(NetworkLeaf::Scalar(pos.into()))
                    }
                    1 => Ok(original),
                    _ => {
                        let (scalar, exponent) = if t.is_scalar() {
                            (t, pow)
                        } else {
                            let squares = n / 2;
                            let square = t.contract(&t)?;
                            if n % 2 == 1 {
                                for _ in 0..squares {
                                    t = square.contract(&t)?;
                                }
                                if pow >= 0 {
                                    let pos = self.push_tensor(t);
                                    return Ok(NetworkLeaf::LocalTensor(pos));
                                }
                                if !t.is_scalar() {
                                    return Err(TensorNetworkError::NegativeExponentNonScalar(
                                        "".to_string(),
                                    ));
                                }
                                (t, -1)
                            } else {
                                (
                                    square,
                                    if pow < 0 {
                                        -(squares as i8)
                                    } else {
                                        squares as i8
                                    },
                                )
                            }
                        };
                        let power = |base| {
                            let base = Store::Scalar::from(base);
                            let mut result = base.clone();
                            for _ in 1..exponent.unsigned_abs() {
                                result *= base.refer();
                            }
                            if exponent < 0 {
                                result = result.ref_one() / result;
                            }
                            result
                        };
                        if Store::Tensor::PRESERVE_SCALAR_METADATA {
                            let tensor = scalar.scalar_power(exponent, |base| power(base).into());
                            Ok(NetworkLeaf::LocalTensor(self.push_tensor(tensor)))
                        } else {
                            let base = if exponent == 1 {
                                scalar.scalar()
                            } else {
                                scalar.scalar_power_base()
                            };
                            let result = power(base.unwrap());
                            Ok(NetworkLeaf::Scalar(self.push_scalar(result).into()))
                        }
                    }
                }
            }
        }
    }
}

pub trait Ref {
    type Ref<'a>
    where
        Self: 'a;
    fn refer(&self) -> Self::Ref<'_>;
}

impl Ref for f64 {
    type Ref<'a>
        = &'a f64
    where
        Self: 'a;

    fn refer(&self) -> Self::Ref<'_> {
        self
    }
}

// #[cfg(feature = "symbolica")]
#[cfg(feature = "symbolica")]
pub mod symbolica_interop;

#[cfg(test)]
mod tests;
