use std::collections::HashMap;

use linnet::half_edge::subgraph::subset::SubSet;

use crate::{
    algebra::{
        algebraic_traits::{IsZero, RefZero},
        upgrading_arithmetic::{FallibleAddAssign, FallibleSubAssign, TrySmallestUpgrade},
    },
    iterators::{
        CoreFlatFiberIterator, Fiber, IteratableTensor, IteratesAlongFibers, ResetableIterator,
    },
    structure::{
        HasStructure, SlotIndex, StructureContract, TensorStructure, concrete_index::ExpandedIndex,
        dimension::Dimension,
    },
    tensors::data::{DataIterator, DenseTensor, GetTensorData, SetTensorData, SparseTensor},
};

use std::iter::Iterator;

use super::{
    ContractableWith, ContractionError, ExteriorProduct, ExteriorProductInterleaved, dense_zeros,
};

impl<T, U, I> ExteriorProduct<SparseTensor<T, I>> for SparseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = SparseTensor<U::Out, I>;

    fn exterior_product(
        &self,
        other: &SparseTensor<T, I>,
        final_structure: I,
    ) -> Result<Self::LCM, ContractionError> {
        let mut out = SparseTensor::empty(
            final_structure,
            self.zero.mul_fallible(&other.zero).unwrap(),
        );
        if self.elements.is_empty() || other.elements.is_empty() {
            return Ok(out);
        }
        let stride = other.size()?;

        for (i, u) in self.flat_iter() {
            for (j, t) in other.flat_iter() {
                let _ = out.set_flat(i * stride + j, u.mul_fallible(t).unwrap());
            }
        }

        Ok(out)
    }
}

impl<T, U, I> ExteriorProduct<DenseTensor<T, I>> for DenseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn exterior_product(
        &self,
        other: &DenseTensor<T, I>,
        final_structure: I,
    ) -> Result<Self::LCM, ContractionError> {
        if let Some(empty) = zero_size_product(&final_structure) {
            return Ok(empty);
        }
        let mut out = DenseTensor {
            data: dense_zeros::<U, T>(&self.data, final_structure.size()?)?,
            structure: final_structure,
        };

        let stride = other.size()?;

        for (i, u) in self.flat_iter() {
            for (j, t) in other.flat_iter() {
                let _ = out.set_flat(i * stride + j, u.mul_fallible(t).unwrap());
            }
        }

        Ok(out)
    }
}

impl<T, U, I> ExteriorProduct<SparseTensor<T, I>> for DenseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn exterior_product(
        &self,
        other: &SparseTensor<T, I>,
        final_structure: I,
    ) -> Result<Self::LCM, ContractionError> {
        if let Some(empty) = zero_size_product(&final_structure) {
            return Ok(empty);
        }
        let mut out = DenseTensor {
            data: dense_zeros::<U, T>(&self.data, final_structure.size()?)?,
            structure: final_structure,
        };
        let stride = other.size()?;

        for (i, u) in self.flat_iter() {
            for (j, t) in other.flat_iter() {
                let _ = out.set_flat(i * stride + j, u.mul_fallible(t).unwrap());
            }
        }

        Ok(out)
    }
}

impl<T, U, I> ExteriorProduct<DenseTensor<T, I>> for SparseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    T: TrySmallestUpgrade<U, LCM = U::Out>,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn exterior_product(
        &self,
        other: &DenseTensor<T, I>,
        final_structure: I,
    ) -> Result<Self::LCM, ContractionError> {
        if let Some(empty) = zero_size_product(&final_structure) {
            return Ok(empty);
        }
        let zero = if let Some((_, s)) = self.flat_iter().next() {
            s.try_upgrade().unwrap().as_ref().ref_zero()
        } else if let Some((_, o)) = other.iter_flat().next() {
            o.try_upgrade().unwrap().as_ref().ref_zero()
        } else {
            return Err(ContractionError::EmptySparse);
        };
        let mut out = DenseTensor {
            data: vec![zero.clone(); final_structure.size()?],
            structure: final_structure,
        };

        let stride = other.size()?;

        for (i, u) in self.flat_iter() {
            for (j, t) in other.flat_iter() {
                let _ = out.set_flat(i * stride + j, u.mul_fallible(t).unwrap());
            }
        }

        Ok(out)
    }
}

impl<T, U, I> ExteriorProductInterleaved<SparseTensor<T, I>> for SparseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = SparseTensor<U::Out, I>;

    fn exterior_product_interleaved(
        &self,
        other: &SparseTensor<T, I>,
        resulting_structure: <Self::LCM as crate::structure::HasStructure>::Structure,
        partition: SubSet<SlotIndex>,
    ) -> Result<Self::LCM, ContractionError> {
        let mut result_data = HashMap::default();
        // Two nonempty operands have no zero dimension, so neither does their
        // product. Checking storage first never computes the result size,
        // which can overflow `usize` for large sparse dimensions.
        if !self.elements.is_empty() && !other.elements.is_empty() {
            let self_fiber_class = Fiber::from(&partition, &resulting_structure); //We use the partition as a filter here, for indices that belong to self, vs those that belong to other

            let (mut self_fiber_class_iter, mut other_fiber_class_iter) =
                CoreFlatFiberIterator::new_paired_conjugates(&self_fiber_class); // these are iterators over the open indices of self and other, except expressed in the flat indices of the resulting structure

            //We first iterate over the free indices (self_fiber_class)
            for fiber_class_a_id in self_fiber_class_iter.by_ref() {
                for fiber_class_b_id in other_fiber_class_iter.by_ref() {
                    // This is the index in the resulting structure for these two class indices
                    let result_index = fiber_class_a_id + fiber_class_b_id;

                    //To obtain the corresponding flat indices for the self and other we partition the expanded index
                    let ((_, expa), (_, expb)): ((Vec<_>, ExpandedIndex), (Vec<_>, ExpandedIndex)) =
                        resulting_structure
                            .expanded_index(result_index)?
                            .into_iter()
                            .enumerate()
                            .partition(|(i, _)| partition[SlotIndex(*i)]);

                    // And now we flatten
                    let i = self.structure().flat_index(expa).unwrap();
                    let j = other.structure().flat_index(expb).unwrap();

                    if let Some(u) = self.get_ref_linear(i)
                        && let Some(v) = other.get_ref_linear(j)
                    {
                        result_data.insert(result_index, u.mul_fallible(v).unwrap());
                    }
                }
                other_fiber_class_iter.reset();
            }
        }
        let result = SparseTensor {
            zero: self.zero.mul_fallible(&other.zero).unwrap(),
            elements: result_data,
            structure: resulting_structure,
        };

        Ok(result)
    }
}

impl<T, U, I> ExteriorProductInterleaved<DenseTensor<T, I>> for DenseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn exterior_product_interleaved(
        &self,
        other: &DenseTensor<T, I>,
        resulting_structure: <Self::LCM as crate::structure::HasStructure>::Structure,
        partition: SubSet<SlotIndex>,
    ) -> Result<Self::LCM, ContractionError> {
        if let Some(empty) = zero_size_product(&resulting_structure) {
            return Ok(empty);
        }
        let mut result_data = dense_zeros::<U, T>(&self.data, resulting_structure.size()?)?;

        let self_fiber_class = Fiber::from(&partition, &resulting_structure); //We use the partition as a filter here, for indices that belong to self, vs those that belong to other
        let (mut self_fiber_class_iter, mut other_fiber_class_iter) =
            CoreFlatFiberIterator::new_paired_conjugates(&self_fiber_class); // these are iterators over the open indices of self and other, except expressed in the flat indices of the resulting structure

        //We first iterate over the free indices (self_fiber_class)
        for fiber_class_a_id in self_fiber_class_iter.by_ref() {
            for fiber_class_b_id in other_fiber_class_iter.by_ref() {
                // This is the index in the resulting structure for these two class indices
                let result_index = fiber_class_a_id + fiber_class_b_id;

                //To obtain the corresponding flat indices for the self and other we partition the expanded index
                let ((_, expa), (_, expb)): ((Vec<_>, ExpandedIndex), (Vec<_>, ExpandedIndex)) =
                    resulting_structure
                        .expanded_index(result_index)?
                        .into_iter()
                        .enumerate()
                        .partition(|(i, _)| partition[SlotIndex(*i)]);

                // And now we flatten
                let i = self.structure().flat_index(expa).unwrap();
                let j = other.structure().flat_index(expb).unwrap();

                result_data[usize::from(result_index)] = self
                    .get_ref_linear(i)
                    .unwrap()
                    .mul_fallible(other.get_ref_linear(j).unwrap())
                    .unwrap();
            }
            other_fiber_class_iter.reset();
        }
        let result = DenseTensor {
            data: result_data,
            structure: resulting_structure,
        };

        Ok(result)
    }
}

impl<T, U, I> ExteriorProductInterleaved<SparseTensor<T, I>> for DenseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn exterior_product_interleaved(
        &self,
        other: &SparseTensor<T, I>,
        resulting_structure: <Self::LCM as crate::structure::HasStructure>::Structure,
        partition: SubSet<SlotIndex>,
    ) -> Result<Self::LCM, ContractionError> {
        if let Some(empty) = zero_size_product(&resulting_structure) {
            return Ok(empty);
        }
        let mut result_data = dense_zeros::<U, T>(&self.data, resulting_structure.size()?)?;

        let self_fiber_class = Fiber::from(&partition, &resulting_structure); //We use the partition as a filter here, for indices that belong to self, vs those that belong to other
        let (mut self_fiber_class_iter, mut other_fiber_class_iter) =
            CoreFlatFiberIterator::new_paired_conjugates(&self_fiber_class); // these are iterators over the open indices of self and other, except expressed in the flat indices of the resulting structure

        //We first iterate over the free indices (self_fiber_class)
        for fiber_class_a_id in self_fiber_class_iter.by_ref() {
            for fiber_class_b_id in other_fiber_class_iter.by_ref() {
                // This is the index in the resulting structure for these two class indices
                let result_index = fiber_class_a_id + fiber_class_b_id;

                //To obtain the corresponding flat indices for the self and other we partition the expanded index
                let ((_, expa), (_, expb)): ((Vec<_>, ExpandedIndex), (Vec<_>, ExpandedIndex)) =
                    resulting_structure
                        .expanded_index(result_index)?
                        .into_iter()
                        .enumerate()
                        .partition(|(i, _)| partition[SlotIndex(*i)]);

                // And now we flatten
                let i = self.structure().flat_index(expa).unwrap();
                let j = other.structure().flat_index(expb).unwrap();

                if let Some(t) = other.get_ref_linear(j) {
                    result_data[usize::from(result_index)] =
                        self.get_ref_linear(i).unwrap().mul_fallible(t).unwrap();
                }
            }
            other_fiber_class_iter.reset();
        }
        let result = DenseTensor {
            data: result_data,
            structure: resulting_structure,
        };

        Ok(result)
    }
}

impl<T, U, I> ExteriorProductInterleaved<DenseTensor<T, I>> for SparseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    T: TrySmallestUpgrade<U, LCM = U::Out>,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn exterior_product_interleaved(
        &self,
        other: &DenseTensor<T, I>,
        resulting_structure: <Self::LCM as crate::structure::HasStructure>::Structure,
        partition: SubSet<SlotIndex>,
    ) -> Result<Self::LCM, ContractionError> {
        if let Some(empty) = zero_size_product(&resulting_structure) {
            return Ok(empty);
        }
        let zero = if let Some((_, s)) = self.flat_iter().next() {
            s.try_upgrade().unwrap().as_ref().ref_zero()
        } else if let Some((_, o)) = other.iter_flat().next() {
            o.try_upgrade().unwrap().as_ref().ref_zero()
        } else {
            return Err(ContractionError::EmptySparse);
        };
        let mut result_data = vec![zero.clone(); resulting_structure.size()?];

        let self_fiber_class = Fiber::from(&partition, &resulting_structure); //We use the partition as a filter here, for indices that belong to self, vs those that belong to other
        let (mut self_fiber_class_iter, mut other_fiber_class_iter) =
            CoreFlatFiberIterator::new_paired_conjugates(&self_fiber_class); // these are iterators over the open indices of self and other, except expressed in the flat indices of the resulting structure

        //We first iterate over the free indices (self_fiber_class)
        for fiber_class_a_id in self_fiber_class_iter.by_ref() {
            for fiber_class_b_id in other_fiber_class_iter.by_ref() {
                // This is the index in the resulting structure for these two class indices
                let result_index = fiber_class_a_id + fiber_class_b_id;

                //To obtain the corresponding flat indices for the self and other we partition the expanded index
                let ((_, expa), (_, expb)): ((Vec<_>, ExpandedIndex), (Vec<_>, ExpandedIndex)) =
                    resulting_structure
                        .expanded_index(result_index)?
                        .into_iter()
                        .enumerate()
                        .partition(|(i, _)| partition[SlotIndex(*i)]);

                // And now we flatten
                let i = self.structure().flat_index(expa).unwrap();
                let j = other.structure().flat_index(expb).unwrap();

                if let Some(u) = self.get_ref_linear(i) {
                    result_data[usize::from(result_index)] =
                        u.mul_fallible(other.get_ref_linear(j).unwrap()).unwrap();
                }
            }
            other_fiber_class_iter.reset();
        }
        let result = DenseTensor {
            data: result_data,
            structure: resulting_structure,
        };

        Ok(result)
    }
}

/// Returns the empty result of an exterior product with a zero-size
/// dimension.
///
/// Such a product has no components, so neither operand has to supply the zero
/// of the output type. The dimensions are inspected one by one rather than
/// multiplied, since the full size of a structure with large sparse dimensions
/// can overflow `usize` before a zero dimension is reached.
fn zero_size_product<T, I>(structure: &I) -> Option<DenseTensor<T, I>>
where
    I: TensorStructure + Clone,
{
    structure
        .shape()
        .contains(&Dimension::Concrete(0))
        .then(|| DenseTensor {
            data: Vec::new(),
            structure: structure.clone(),
        })
}

// The fixtures overflow the result size of a 64-bit `usize`.
#[cfg(all(test, target_pointer_width = "64"))]
mod tests {
    use linnet::half_edge::subgraph::subset::SubSet;

    use crate::contraction::ExteriorProductInterleaved;
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{Euclidean, LibraryRep, LibrarySlot, Lorentz, RepName};
    use crate::structure::slot::IsAbstractSlot;
    use crate::structure::{
        MergeInfo, OrderedStructure, SlotIndex, StructureContract, TensorStructure,
    };
    use crate::tensors::data::{DenseTensor, SparseTensor};

    /// Each dimension fits `usize`, but three of them multiply to `2^66`.
    const LARGE: usize = 1 << 22;

    fn euc(index: usize) -> LibrarySlot<AbstractIndex> {
        Euclidean {}.new_slot(LARGE, index).to_lib()
    }

    fn structure(slots: &[LibrarySlot<AbstractIndex>]) -> OrderedStructure<LibraryRep> {
        OrderedStructure::new(slots.to_vec()).into_canonical()
    }

    /// Merges `left` and `right`, which must interleave.
    fn interleaved(
        left: &OrderedStructure<LibraryRep>,
        right: &OrderedStructure<LibraryRep>,
    ) -> (OrderedStructure<LibraryRep>, SubSet<SlotIndex>) {
        let (result, _, _, info) = left.merge(right).unwrap();
        let MergeInfo::Interleaved(partition) = info else {
            panic!("slots must interleave");
        };
        (result, partition)
    }

    /// Empty sparse operands on interleaved slots `[0, 2]` and `[1]` have an
    /// empty product, which never computes the overflowing result size.
    #[test]
    fn empty_interleaved_sparse_operands_skip_the_overflowing_result_size() {
        let left = SparseTensor::<f64, _>::empty(structure(&[euc(0), euc(2)]), 0.0);
        let right = SparseTensor::<f64, _>::empty(structure(&[euc(1)]), 0.0);
        let (result_structure, partition) = interleaved(&left.structure, &right.structure);

        let product = left
            .exterior_product_interleaved(&right, result_structure.clone(), partition)
            .unwrap();
        assert!(product.elements.is_empty());
        assert_eq!(product.structure, result_structure);
    }

    /// A zero dimension stored after three large ones empties a dense product
    /// without multiplying the large dimensions first.
    #[test]
    fn zero_dimension_empties_a_dense_product_before_its_size_overflows() {
        let empty_axis = Lorentz {}.new_slot(0, 3).to_lib();
        let dense = DenseTensor::<f64, _>::zero(structure(&[euc(0), empty_axis]));
        let sparse = SparseTensor::<f64, _>::empty(structure(&[euc(1), euc(2)]), 0.0);
        let (result_structure, partition) = interleaved(&dense.structure, &sparse.structure);
        assert_eq!(
            result_structure.external_structure_iter().last(),
            Some(empty_axis),
            "the zero dimension is stored last"
        );

        let product = dense
            .exterior_product_interleaved(&sparse, result_structure.clone(), partition)
            .unwrap();
        assert!(product.data.is_empty());
        assert_eq!(product.structure, result_structure);
    }
}
