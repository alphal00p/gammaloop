//! Pairwise tensor contraction over structural slot matches.
//!
//! [`Contract`](crate::contraction::Contract) is the user-facing operation. The
//! other traits in this module are storage-backend hooks selected after the two
//! tensor structures have been merged.

use linnet::half_edge::subgraph::{SubSetLike, subset::SubSet};
use log::trace;

use crate::{
    algebra::{
        algebraic_traits::{IsZero, RefZero},
        upgrading_arithmetic::{
            FallibleAddAssign, FallibleMul, FallibleSubAssign, TrySmallestUpgrade,
        },
    },
    structure::{
        HasStructure, MergeInfo, SlotIndex, StructureContract, StructureError, TensorStructure,
        dimension::{Dimension, DimensionError},
    },
    tensors::data::DataTensor,
};

use thiserror::Error;

#[derive(Error, Debug)]
/// Failure to determine or evaluate a pairwise tensor contraction.
///
/// Structural and dimension errors are detected before or while mapping
/// components. [`Self::Other`] preserves backend-specific context that does not
/// fit either category.
pub enum ContractionError {
    /// A sparse kernel requires at least one explicitly stored component.
    #[error("Sparse tensor is empty")]
    EmptySparse,
    /// An operand has a zero-length axis, so it has no component to take the
    /// zero of a nonempty result from.
    #[error("Tensor has no components")]
    NoComponents,
    /// The operand structures cannot be merged consistently.
    #[error("Structure Error:{0}")]
    StructureError(#[from] StructureError),
    /// A symbolic or otherwise invalid dimension could not be used numerically,
    /// including a slice whose symbolic offset hides its metric signs.
    #[error("Dimension Error:{0}")]
    DimensionError(#[from] DimensionError),
    /// A storage or coefficient operation failed.
    #[error(transparent)]
    Other(#[from] eyre::Error),
}

/// Contracts every matching pair of dual slots between two tensors.
///
/// A slot matches only when its representation and dimension match the dual
/// representation of the other slot *and* both slots carry the same abstract
/// index. Unmatched slots are free indices and remain in the result. If there
/// are no matches, this operation is the exterior product. A dummy index is not
/// a wildcard: two dummy slots contract only when their complete index values
/// are equal and their representations are dual-compatible.
///
/// The output structure is determined by [`StructureContract::merge`], so its
/// coordinate order is the merged structure's canonical external-slot order,
/// not necessarily the order in which the operands were supplied. Dense
/// components use that structure's row-major flat indexing (the last external
/// coordinate varies fastest).
///
/// `LCM` is the common result type chosen by the coefficient and storage
/// implementations. In particular, contracting two [`DataTensor`] values keeps
/// a sparse result only for sparse--sparse input; every combination containing
/// a dense operand produces a dense result.
///
/// [`DataTensor`]: crate::tensors::data::DataTensor
pub trait Contract<T = Self, Settings = ()> {
    /// Result type produced by contracting with `T`, including any coefficient
    /// type promotion required by multiplication and accumulation.
    type LCM;
    /// Contracts matching dual slots without mutating either operand.
    ///
    /// # Errors
    ///
    /// Returns [`ContractionError::StructureError`] when the structures cannot
    /// be merged and propagates dimension, sparse-storage, or coefficient
    /// failures from the selected backend.
    fn contract(&self, other: &T) -> Result<Self::LCM, ContractionError>;
}

/// Contracts dual slot pairs that occur within one tensor.
///
/// This is the trace counterpart of [`Contract`]. Implementations return a new
/// value and leave the source tensor unchanged.
pub trait Trace {
    #[must_use]
    fn internal_contract(&self) -> Self;
}

/// Storage-backend hook for the zero-match case of [`Contract`].
pub trait ExteriorProduct<T> {
    type LCM: HasStructure;
    fn exterior_product(
        &self,
        other: &T,
        result_structure: <Self::LCM as HasStructure>::Structure,
    ) -> Result<Self::LCM, ContractionError>;
}

/// Storage-backend hook for an exterior product whose output slots interleave.
pub trait ExteriorProductInterleaved<T> {
    type LCM: HasStructure;
    fn exterior_product_interleaved(
        &self,
        other: &T,
        result_structure: <Self::LCM as HasStructure>::Structure,
        partition: SubSet<SlotIndex>,
    ) -> Result<Self::LCM, ContractionError>;
}

/// Storage-backend hook for a contraction with exactly one matched slot pair.
pub trait SingleContract<T> {
    type LCM: HasStructure;
    fn single_contract(
        &self,
        other: &T,
        resulting_structure: <Self::LCM as HasStructure>::Structure,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError>;
}

/// Single-pair contraction hook whose free output slots interleave.
pub trait SingleContractInterleaved<T> {
    type LCM: HasStructure;
    fn single_contract_interleaved(
        &self,
        other: &T,
        resulting_structure: <Self::LCM as HasStructure>::Structure,
        resulting_partition: SubSet<SlotIndex>,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError>;
}

/// Storage-backend hook for a contraction with multiple matched slot pairs.
pub trait MultiContract<T> {
    type LCM: HasStructure;
    fn multi_contract(
        &self,
        other: &T,
        resulting_structure: <Self::LCM as HasStructure>::Structure,
    ) -> Result<Self::LCM, ContractionError>;
}

/// Multi-pair contraction hook whose free output slots interleave.
pub trait MultiContractInterleaved<T> {
    type LCM: HasStructure;
    fn multi_contract_interleaved(
        &self,
        other: &T,
        pos_self: SubSet<SlotIndex>,
        pos_other: SubSet<SlotIndex>,
        resulting_structure: <Self::LCM as HasStructure>::Structure,
        resulting_partition: SubSet<SlotIndex>,
    ) -> Result<Self::LCM, ContractionError>;
}

pub trait ContractableWith<T>
where
    Self: FallibleMul<T, Output = Self::Out> + Sized + TrySmallestUpgrade<T, LCM = Self::Out>,
{
    type Out: FallibleAddAssign<Self::Out> + FallibleSubAssign<Self::Out> + Clone + RefZero;
}

impl<T, U, Out> ContractableWith<T> for U
where
    U: FallibleMul<T, Output = Out> + TrySmallestUpgrade<T, LCM = Out>,
    // T: FallibleMul<U, Output = Out>,
    Out: FallibleAddAssign<Out> + FallibleSubAssign<Out> + Clone + RefZero,
{
    type Out = Out;
}

/// Zero-filled storage for a dense result of `size` components.
///
/// The zero is derived from the first component of `operand`, so that it
/// matches its precision and shape. An empty result needs no such component.
fn dense_zeros<U, T>(operand: &[U], size: usize) -> Result<Vec<U::Out>, ContractionError>
where
    U: ContractableWith<T>,
{
    if size == 0 {
        return Ok(Vec::new());
    }
    let component = operand.first().ok_or(ContractionError::NoComponents)?;
    let zero = component.try_upgrade().unwrap().into_owned().ref_zero();
    Ok(vec![zero; size])
}

/// Check that the matched slots have known metric signs and at least one
/// coordinate to sum over, as fiber iterators assume.
pub(crate) fn check_matched_slots<S: TensorStructure>(
    structure: &S,
    matched: impl IntoIterator<Item = SlotIndex>,
) -> Result<(), ContractionError> {
    for representation in matched
        .into_iter()
        .filter_map(|position| structure.get_rep(position))
    {
        representation.signature_offset()?;
        if representation.dim.size() == Dimension::Concrete(0) {
            return Err(ContractionError::NoComponents);
        }
    }
    Ok(())
}

pub mod exteriorproduct;
pub mod multicontract;
pub mod singlecontract;
pub mod trace;

impl<T, U, O> Contract<T> for U
where
    U: SingleContract<T, LCM = O>
        + SingleContractInterleaved<T, LCM = O>
        + MultiContract<T, LCM = O>
        + MultiContractInterleaved<T, LCM = O>
        + ExteriorProduct<T, LCM = O>
        + ExteriorProductInterleaved<T, LCM = O>
        + HasStructure,
    // U::Structure: TensorStructure+ScalarStructure,
    T: HasStructure<Structure = U::Structure>,
    T: SingleContract<U, LCM = O>
        + SingleContractInterleaved<U, LCM = O>
        + MultiContract<U, LCM = O>
        + MultiContractInterleaved<U, LCM = O>
        + ExteriorProduct<U, LCM = O>
        + ExteriorProductInterleaved<U, LCM = O>
        + HasStructure<Structure = U::Structure>,
    U::Structure: StructureContract,
    O: HasStructure<Structure = U::Structure>,
{
    type LCM = O;
    fn contract(&self, other: &T) -> Result<Self::LCM, ContractionError> {
        let (resulting_structure, pos_self, pos_other, mergeinfo) =
            self.structure().merge(other.structure())?;

        check_matched_slots(self.structure(), pos_self.included_iter())?;

        // Count bits set to true in the BitVec
        let common_count_self = pos_self.n_included();

        match common_count_self {
            0 => {
                trace!("exterior");
                match mergeinfo {
                    MergeInfo::Interleaved(partition) => {
                        self.exterior_product_interleaved(other, resulting_structure, partition)
                    }
                    MergeInfo::FirstBeforeSecond => {
                        self.exterior_product(other, resulting_structure)
                    }
                    MergeInfo::SecondBeforeFirst => {
                        other.exterior_product(self, resulting_structure)
                    }
                }
            }
            1 => {
                // Find indices where bits are set to true
                let i = pos_self
                    .included_iter()
                    .next()
                    .expect("Expected a bit to be set");
                let j = pos_other
                    .included_iter()
                    .next()
                    .expect("Expected a bit to be set");
                trace!("single");
                match mergeinfo {
                    MergeInfo::Interleaved(partition) => self.single_contract_interleaved(
                        other,
                        resulting_structure,
                        partition,
                        i,
                        j,
                    ),
                    MergeInfo::FirstBeforeSecond => {
                        self.single_contract(other, resulting_structure, i, j)
                    }
                    MergeInfo::SecondBeforeFirst => {
                        other.single_contract(self, resulting_structure, j, i)
                    }
                }
            }
            _ => {
                trace!("multi");
                match mergeinfo {
                    MergeInfo::Interleaved(partition) => self.multi_contract_interleaved(
                        other,
                        pos_self,
                        pos_other,
                        resulting_structure,
                        partition,
                    ),
                    MergeInfo::FirstBeforeSecond => self.multi_contract(other, resulting_structure),
                    MergeInfo::SecondBeforeFirst => other.multi_contract(self, resulting_structure),
                }
            }
        }
    }
}

impl<T, U, I, O> Contract<DataTensor<T, I>> for DataTensor<U, I>
where
    U: ContractableWith<T, Out = O>,
    T: ContractableWith<U, Out = O>,
    O: FallibleAddAssign<O> + FallibleSubAssign<O> + Clone + RefZero + IsZero,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DataTensor<U::Out, I>;
    fn contract(&self, other: &DataTensor<T, I>) -> Result<Self::LCM, ContractionError> {
        match (self, other) {
            (DataTensor::Dense(s), DataTensor::Dense(o)) => Ok(DataTensor::Dense(s.contract(o)?)),
            (DataTensor::Dense(s), DataTensor::Sparse(o)) => Ok(DataTensor::Dense(s.contract(o)?)),
            (DataTensor::Sparse(s), DataTensor::Dense(o)) => Ok(DataTensor::Dense(s.contract(o)?)),
            (DataTensor::Sparse(s), DataTensor::Sparse(o)) => {
                Ok(DataTensor::Sparse(s.contract(o)?))
            }
        }
    }
}
