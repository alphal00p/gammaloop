use linnet::half_edge::subgraph::subset::SubSet;
use log::trace;
use std::collections::HashMap;
// use num::Zero;

use crate::{
    algebra::{
        algebraic_traits::{IsZero, RefZero},
        upgrading_arithmetic::{FallibleAddAssign, FallibleSubAssign, TrySmallestUpgrade},
    },
    iterators::{
        CoreFlatFiberIterator, Fiber, FiberData, IteratableTensor, IteratesAlongFibers,
        ResetableIterator,
    },
    structure::{
        HasStructure, SlotIndex, StructureContract, TensorStructure, concrete_index::ExpandedIndex,
        slot::IsAbstractSlot,
    },
    tensors::data::{DataIterator, DenseTensor, SparseTensor},
};

use std::iter::Iterator;

use super::{
    ContractableWith, ContractionError, SingleContract, SingleContractInterleaved, dense_zeros,
};

impl<T, U, I> SingleContract<DenseTensor<T, I>> for DenseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn single_contract(
        &self,
        other: &DenseTensor<T, I>,
        final_structure: I,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError> {
        // trace!("single contract dense dense");
        let mut result_data = dense_zeros::<U, T>(&self.data, final_structure.size()?)?;
        if result_data.is_empty() {
            return Ok(DenseTensor {
                data: result_data,
                structure: final_structure,
            });
        }
        let mut result_index = 0;

        //get the class iterators (for free indices) for self and other
        let mut self_class_iter = self.fiber_class(i.into()).iter();
        let mut other_class_iter = other.fiber_class(j.into()).iter();

        let metric = self.reps()[i.0].negative()?;

        // Since the resulting structure is a clean concatenation of self\i and other\j we can just iterate in each class and add +1 to the resulting index
        for mut fiber_a in self_class_iter.by_ref() {
            for fiber_b in other_class_iter.by_ref() {
                for (k, ((a, _), (b, _))) in (fiber_a.by_ref()).zip(fiber_b).enumerate() {
                    if metric[k] {
                        result_data[result_index]
                            .sub_assign_fallible(&(a.mul_fallible(b).unwrap()));
                    } else {
                        result_data[result_index].add_assign_fallible(&a.mul_fallible(b).unwrap());
                    }
                }
                result_index += 1;
                fiber_a.reset();
            }
            other_class_iter.reset();
        }
        let result = DenseTensor {
            data: result_data,
            structure: final_structure,
        };

        Ok(result)
    }
}

impl<T, U, I> SingleContract<SparseTensor<T, I>> for DenseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn single_contract(
        &self,
        other: &SparseTensor<T, I>,
        final_structure: I,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError> {
        // trace!("single contract dense sparse");
        let mut result_data = dense_zeros::<U, T>(&self.data, final_structure.size()?)?;
        if result_data.is_empty() {
            return Ok(DenseTensor {
                data: result_data,
                structure: final_structure,
            });
        }
        let mut result_index = 0;

        //get the class iterators (for free indices) for self and other
        let mut self_class_iter = self.fiber_class(i.into()).iter();
        let mut other_class_iter = other.fiber_class(j.into()).iter();

        let metric = self.reps()[i.0].negative()?;

        for mut fiber_a in self_class_iter.by_ref() {
            for mut fiber_b in other_class_iter.by_ref() {
                // `skip` counts the absent entries since the previous sparse one.
                let mut coordinate = 0;
                for (b, skip, _) in fiber_b.by_ref() {
                    coordinate += skip;
                    if let Some((a, _)) = fiber_a.by_ref().nth(skip) {
                        if metric[coordinate] {
                            result_data[result_index]
                                .sub_assign_fallible(&a.mul_fallible(b).unwrap());
                        } else {
                            result_data[result_index]
                                .add_assign_fallible(&a.mul_fallible(b).unwrap());
                        }
                    }
                    coordinate += 1;
                }
                result_index += 1;
                fiber_a.reset();
            }
            other_class_iter.reset();
        }

        let result = DenseTensor {
            data: result_data,
            structure: final_structure,
        };

        Ok(result)
    }
}

impl<T, U, I> SingleContract<DenseTensor<T, I>> for SparseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    T: TrySmallestUpgrade<U, LCM = U::Out>,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn single_contract(
        &self,
        other: &DenseTensor<T, I>,
        final_structure: I,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError> {
        // trace!("single contract sparse dense");
        let zero = if let Some((_, s)) = self.flat_iter().next() {
            s.try_upgrade().unwrap().as_ref().ref_zero()
        } else if let Some((_, o)) = other.iter_flat().next() {
            o.try_upgrade().unwrap().as_ref().ref_zero()
        } else {
            return Err(ContractionError::EmptySparse);
        };

        let mut result_data = vec![zero.clone(); final_structure.size()?];
        if result_data.is_empty() {
            return Ok(DenseTensor {
                data: result_data,
                structure: final_structure,
            });
        }
        let mut result_index = 0;

        // println!("i{i}j{j}self{}other{}", self.order(), other.order());
        let mut self_iter = self.fiber_class(i.into()).iter();
        let mut other_iter = other.fiber_class(j.into()).iter();

        let metric = self.reps()[i.0].negative()?;

        for mut fiber_a in self_iter.by_ref() {
            for mut fiber_b in other_iter.by_ref() {
                // `skip` counts the absent entries since the previous sparse one.
                let mut coordinate = 0;
                for (a, skip, _) in fiber_a.by_ref() {
                    coordinate += skip;
                    if let Some((b, _)) = fiber_b.by_ref().nth(skip) {
                        if metric[coordinate] {
                            result_data[result_index]
                                .sub_assign_fallible(&a.mul_fallible(b).unwrap());
                        } else {
                            result_data[result_index]
                                .add_assign_fallible(&a.mul_fallible(b).unwrap());
                        }
                    }
                    coordinate += 1;
                }
                result_index += 1;
                fiber_a.reset();
            }
            other_iter.reset();
        }

        let result = DenseTensor {
            data: result_data,
            structure: final_structure,
        };

        Ok(result)
    }
}

impl<T, U, I> SingleContract<SparseTensor<T, I>> for SparseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = SparseTensor<U::Out, I>;
    #[allow(clippy::comparison_chain)]
    fn single_contract(
        &self,
        other: &SparseTensor<T, I>,
        final_structure: I,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError> {
        trace!("single contract sparse sparse");

        let mut result_data = HashMap::default();
        let zero = self.zero.try_upgrade().unwrap().as_ref().ref_zero();
        if self.flat_iter().next().is_some() {
            let mut result_index = 0;

            let self_iter = self.fiber_class(i.into()).iter();
            let mut other_iter = other.fiber_class(j.into()).iter();

            let metric = self.external_structure()[i.0].rep().negative()?;

            for mut fiber_a in self_iter {
                for mut fiber_b in other_iter.by_ref() {
                    let mut items = fiber_a
                        .next()
                        .map(|(a, skip, _)| (a, skip))
                        .zip(fiber_b.next().map(|(b, skip, _)| (b, skip)));

                    let mut value = zero.clone();
                    let mut nonzero = false;

                    while let Some(((a, skip_a), (b, skip_b))) = items {
                        if skip_a > skip_b {
                            let b = fiber_b
                                .by_ref()
                                .next()
                                .map(|(b, skip, _)| (b, skip + skip_b + 1));
                            items = Some((a, skip_a)).zip(b);
                        } else if skip_b > skip_a {
                            let a = fiber_a
                                .by_ref()
                                .next()
                                .map(|(a, skip, _)| (a, skip + skip_a + 1));
                            items = a.zip(Some((b, skip_b)));
                        } else {
                            if metric[skip_a] {
                                value.sub_assign_fallible(&a.mul_fallible(b).unwrap());
                            } else {
                                value.add_assign_fallible(&a.mul_fallible(b).unwrap());
                            }
                            let b = fiber_b
                                .by_ref()
                                .next()
                                .map(|(b, skip, _)| (b, skip + skip_b + 1));
                            let a = fiber_a
                                .by_ref()
                                .next()
                                .map(|(a, skip, _)| (a, skip + skip_a + 1));
                            items = a.zip(b);
                            nonzero = true;
                        }
                    }
                    if nonzero && !value.is_zero() {
                        result_data.insert(result_index.into(), value);
                    }
                    result_index += 1;
                    fiber_a.reset();
                }
                other_iter.reset();
            }
        }
        let result = SparseTensor {
            zero,
            elements: result_data,
            structure: final_structure,
        };

        Ok(result)
    }
}

impl<T, U, I> SingleContractInterleaved<DenseTensor<T, I>> for DenseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn single_contract_interleaved(
        &self,
        other: &DenseTensor<T, I>,
        resulting_structure: <Self::LCM as crate::structure::HasStructure>::Structure,
        resulting_partition: SubSet<SlotIndex>,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError> {
        let mut result_data = dense_zeros::<U, T>(&self.data, resulting_structure.size()?)?;
        if result_data.is_empty() {
            return Ok(DenseTensor {
                data: result_data,
                structure: resulting_structure,
            });
        }

        let self_fiber_class = Fiber::from(&resulting_partition, &resulting_structure); //We use the partition as a filter here, for indices that belong to self, vs those that belong to other
        let (mut self_fiber_class_iter, mut other_fiber_class_iter) =
            CoreFlatFiberIterator::new_paired_conjugates(&self_fiber_class); // these are iterators over the open indices of self and other, except expressed in the flat indices of the resulting structure

        let mut iter_self = self.fiber(FiberData::from(i)).iter(); //The summed over index comes from the actual self structure (and is a single index)
        let mut iter_other = other.fiber(FiberData::from(j)).iter(); // same for other

        let metric = self.reps()[i.0].negative()?;

        //We first iterate over the free indices (self_fiber_class)
        for fiber_class_a_id in self_fiber_class_iter.by_ref() {
            for fiber_class_b_id in other_fiber_class_iter.by_ref() {
                // This is the index in the resulting structure for these two class indices
                let result_index = fiber_class_a_id + fiber_class_b_id;

                //To obtain the corresponding flat indices for the self and other we partition the expanded index
                let ((_, mut expa), (_, mut expb)): (
                    (Vec<_>, ExpandedIndex),
                    (Vec<_>, ExpandedIndex),
                ) = resulting_structure
                    .expanded_index(result_index)?
                    .into_iter()
                    .enumerate()
                    .partition(|(i, _)| resulting_partition[SlotIndex(*i)]);

                expa.indices.insert(i.0, 0);

                expb.indices.insert(j.0, 0);

                // And now we flatten
                let shift_a = self.structure().flat_index(&expa).unwrap();
                let shift_b = other.structure().flat_index(&expb).unwrap();

                // we shift the fiber start by the flattened indices. This also resets the iterator
                iter_self.shift(shift_a.into());
                iter_other.shift(shift_b.into());

                for (k, ((a, _), (b, _))) in
                    (iter_self.by_ref()).zip(iter_other.by_ref()).enumerate()
                {
                    if metric[k] {
                        result_data[usize::from(result_index)]
                            .sub_assign_fallible(&(a.mul_fallible(b).unwrap()));
                    } else {
                        result_data[usize::from(result_index)]
                            .add_assign_fallible(&a.mul_fallible(b).unwrap());
                    }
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

impl<T, U, I> SingleContractInterleaved<SparseTensor<T, I>> for DenseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn single_contract_interleaved(
        &self,
        other: &SparseTensor<T, I>,
        resulting_structure: <Self::LCM as crate::structure::HasStructure>::Structure,
        resulting_partition: SubSet<SlotIndex>,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError> {
        let mut result_data = dense_zeros::<U, T>(&self.data, resulting_structure.size()?)?;
        if result_data.is_empty() {
            return Ok(DenseTensor {
                data: result_data,
                structure: resulting_structure,
            });
        }

        let self_fiber_class = Fiber::from(&resulting_partition, &resulting_structure); //We use the partition as a filter here, for indices that belong to self, vs those that belong to other
        let (mut self_fiber_class_iter, mut other_fiber_class_iter) =
            CoreFlatFiberIterator::new_paired_conjugates(&self_fiber_class); // these are iterators over the open indices of self and other, except expressed in the flat indices of the resulting structure

        let mut iter_self = self.fiber(FiberData::from(i)).iter(); //The summed over index comes from the actual self structure (and is a single index)
        let mut iter_other = other.fiber(FiberData::from(j)).iter(); // same for other

        let metric = self.reps()[i.0].negative()?;

        //We first iterate over the free indices (self_fiber_class)
        for fiber_class_a_id in self_fiber_class_iter.by_ref() {
            for fiber_class_b_id in other_fiber_class_iter.by_ref() {
                // This is the index in the resulting structure for these two class indices
                let result_index = fiber_class_a_id + fiber_class_b_id;

                //To obtain the corresponding flat indices for the self and other we partition the expanded index
                let ((_, mut expa), (_, mut expb)): (
                    (Vec<_>, ExpandedIndex),
                    (Vec<_>, ExpandedIndex),
                ) = resulting_structure
                    .expanded_index(result_index)?
                    .into_iter()
                    .enumerate()
                    .partition(|(i, _)| resulting_partition[SlotIndex(*i)]);

                expa.indices.insert(i.0, 0);

                expb.indices.insert(j.0, 0);

                // And now we flatten
                let shift_a = self.structure().flat_index(&expa).unwrap();
                let shift_b = other.structure().flat_index(&expb).unwrap();

                // we shift the fiber start by the flattened indices. This also resets the iterator
                iter_self.shift(shift_a.into());
                iter_other.shift(shift_b.into());

                // `skip` counts the absent entries since the previous sparse one.
                let mut coordinate = 0;
                for (b, skip, _) in iter_other.by_ref() {
                    coordinate += skip;
                    if let Some((a, _)) = iter_self.by_ref().nth(skip) {
                        if metric[coordinate] {
                            result_data[usize::from(result_index)]
                                .sub_assign_fallible(&a.mul_fallible(b).unwrap());
                        } else {
                            result_data[usize::from(result_index)]
                                .add_assign_fallible(&a.mul_fallible(b).unwrap());
                        }
                    }
                    coordinate += 1;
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

impl<T, U, I> SingleContractInterleaved<DenseTensor<T, I>> for SparseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    T: TrySmallestUpgrade<U, LCM = U::Out>,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = DenseTensor<U::Out, I>;

    fn single_contract_interleaved(
        &self,
        other: &DenseTensor<T, I>,
        resulting_structure: <Self::LCM as crate::structure::HasStructure>::Structure,
        resulting_partition: SubSet<SlotIndex>,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError> {
        let zero = if let Some((_, s)) = self.flat_iter().next() {
            s.try_upgrade().unwrap().as_ref().ref_zero()
        } else if let Some((_, o)) = other.iter_flat().next() {
            o.try_upgrade().unwrap().as_ref().ref_zero()
        } else {
            return Err(ContractionError::EmptySparse);
        };

        let mut result_data = vec![zero.clone(); resulting_structure.size()?];
        if result_data.is_empty() {
            return Ok(DenseTensor {
                data: result_data,
                structure: resulting_structure,
            });
        }

        let self_fiber_class = Fiber::from(&resulting_partition, &resulting_structure); //We use the partition as a filter here, for indices that belong to self, vs those that belong to other
        let (mut self_fiber_class_iter, mut other_fiber_class_iter) =
            CoreFlatFiberIterator::new_paired_conjugates(&self_fiber_class); // these are iterators over the open indices of self and other, except expressed in the flat indices of the resulting structure

        let mut iter_self = self.fiber(FiberData::from(i)).iter(); //The summed over index comes from the actual self structure (and is a single index)
        let mut iter_other = other.fiber(FiberData::from(j)).iter(); // same for other

        let metric = self.reps()[i.0].negative()?;

        //We first iterate over the free indices (self_fiber_class)
        for fiber_class_a_id in self_fiber_class_iter.by_ref() {
            for fiber_class_b_id in other_fiber_class_iter.by_ref() {
                // This is the index in the resulting structure for these two class indices
                let result_index = fiber_class_a_id + fiber_class_b_id;

                //To obtain the corresponding flat indices for the self and other we partition the expanded index
                let ((_, mut expa), (_, mut expb)): (
                    (Vec<_>, ExpandedIndex),
                    (Vec<_>, ExpandedIndex),
                ) = resulting_structure
                    .expanded_index(result_index)?
                    .into_iter()
                    .enumerate()
                    .partition(|(i, _)| resulting_partition[SlotIndex(*i)]);

                expa.indices.insert(i.0, 0);

                expb.indices.insert(j.0, 0);

                // And now we flatten
                let shift_a = self.structure().flat_index(&expa).unwrap();
                let shift_b = other.structure().flat_index(&expb).unwrap();

                // we shift the fiber start by the flattened indices. This also resets the iterator
                iter_self.shift(shift_a.into());
                iter_other.shift(shift_b.into());

                // `skip` counts the absent entries since the previous sparse one.
                let mut coordinate = 0;
                for (a, skip, _) in iter_self.by_ref() {
                    coordinate += skip;
                    if let Some((b, _)) = iter_other.by_ref().nth(skip) {
                        if metric[coordinate] {
                            result_data[usize::from(result_index)]
                                .sub_assign_fallible(&a.mul_fallible(b).unwrap());
                        } else {
                            result_data[usize::from(result_index)]
                                .add_assign_fallible(&a.mul_fallible(b).unwrap());
                        }
                    }
                    coordinate += 1;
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

impl<T, U, I> SingleContractInterleaved<SparseTensor<T, I>> for SparseTensor<U, I>
where
    U: ContractableWith<
            T,
            Out: FallibleAddAssign<U::Out> + FallibleSubAssign<U::Out> + Clone + RefZero + IsZero,
        >,
    I: TensorStructure + Clone + StructureContract,
{
    type LCM = SparseTensor<U::Out, I>;
    #[allow(clippy::comparison_chain)]
    fn single_contract_interleaved(
        &self,
        other: &SparseTensor<T, I>,
        resulting_structure: <Self::LCM as crate::structure::HasStructure>::Structure,
        resulting_partition: SubSet<SlotIndex>,
        i: SlotIndex,
        j: SlotIndex,
    ) -> Result<Self::LCM, ContractionError> {
        let mut result_data = HashMap::default();
        let zero = self.zero.try_upgrade().unwrap().as_ref().ref_zero();
        if self.flat_iter().next().is_some() {
            let self_fiber_class = Fiber::from(&resulting_partition, &resulting_structure); //We use the partition as a filter here, for indices that belong to self, vs those that belong to other
            let (mut self_fiber_class_iter, mut other_fiber_class_iter) =
                CoreFlatFiberIterator::new_paired_conjugates(&self_fiber_class); // these are iterators over the open indices of self and other, except expressed in the flat indices of the resulting structure

            let mut iter_self = self.fiber(FiberData::from(i)).iter(); //The summed over index comes from the actual self structure (and is a single index)
            let mut iter_other = other.fiber(FiberData::from(j)).iter(); // same for other

            let metric = self.reps()[i.0].negative()?;
            //We first iterate over the free indices (self_fiber_class)
            for fiber_class_a_id in self_fiber_class_iter.by_ref() {
                for fiber_class_b_id in other_fiber_class_iter.by_ref() {
                    // This is the index in the resulting structure for these two class indices
                    let result_index = fiber_class_a_id + fiber_class_b_id;

                    //To obtain the corresponding flat indices for the self and other we partition the expanded index
                    let ((_, mut expa), (_, mut expb)): (
                        (Vec<_>, ExpandedIndex),
                        (Vec<_>, ExpandedIndex),
                    ) = resulting_structure
                        .expanded_index(result_index)?
                        .into_iter()
                        .enumerate()
                        .partition(|(i, _)| resulting_partition[SlotIndex(*i)]);

                    expa.indices.insert(i.0, 0);

                    expb.indices.insert(j.0, 0);

                    // And now we flatten
                    let shift_a = self.structure().flat_index(&expa).unwrap();
                    let shift_b = other.structure().flat_index(&expb).unwrap();

                    // we shift the fiber start by the flattened indices. This also resets the iterator
                    iter_self.shift(shift_a.into());
                    iter_other.shift(shift_b.into());

                    let mut items = iter_self
                        .next()
                        .map(|(a, skip, _)| (a, skip))
                        .zip(iter_other.next().map(|(b, skip, _)| (b, skip)));

                    let mut value = zero.clone();
                    let mut nonzero = false;

                    while let Some(((a, skip_a), (b, skip_b))) = items {
                        if skip_a > skip_b {
                            //Advance iter_other
                            let b = iter_other
                                .by_ref()
                                .next()
                                .map(|(b, skip, _)| (b, skip + skip_b + 1));
                            items = Some((a, skip_a)).zip(b);
                        } else if skip_b > skip_a {
                            //Advance iter_self
                            let a = iter_self
                                .by_ref()
                                .next()
                                .map(|(a, skip, _)| (a, skip + skip_a + 1));
                            items = a.zip(Some((b, skip_b)));
                        } else {
                            // skip_a == skip_b
                            if metric[skip_a] {
                                value.sub_assign_fallible(&a.mul_fallible(b).unwrap());
                            } else {
                                value.add_assign_fallible(&a.mul_fallible(b).unwrap());
                            }
                            let b = iter_other
                                .by_ref()
                                .next()
                                .map(|(b, skip, _)| (b, skip + skip_b + 1));
                            let a = iter_self
                                .by_ref()
                                .next()
                                .map(|(a, skip, _)| (a, skip + skip_a + 1));
                            items = a.zip(b);
                            nonzero = true;
                        }
                    }

                    if nonzero && !value.is_zero() {
                        result_data.insert(result_index, value);
                    }
                }
                other_fiber_class_iter.reset();
            }
        }
        let result = SparseTensor {
            zero,
            elements: result_data,
            structure: resulting_structure,
        };

        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use crate::contraction::Contract;
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::concrete_index::ConcreteIndex;
    use crate::structure::representation::{LibraryRep, LibrarySlot, REPS, RepName};
    use crate::structure::{Canonicalized, HasStructure, OrderedStructure, TensorStructure};
    use crate::tensors::data::DenseTensor;

    fn odd_is_negative(coordinate: ConcreteIndex) -> bool {
        coordinate % 2 == 1
    }

    fn alternating() -> LibraryRep {
        REPS.write()
            .unwrap()
            .new_inline_metric("single_contract::alternating", odd_is_negative)
            .unwrap()
    }

    /// A tensor whose components vanish unless the coordinate of its last slot,
    /// the contracted one, is 1 or 2.
    fn tensor(
        slots: impl IntoIterator<Item = LibrarySlot<AbstractIndex>>,
        first: i32,
    ) -> DenseTensor<i32, OrderedStructure<LibraryRep>> {
        let structure: OrderedStructure<LibraryRep> =
            Canonicalized::from_iter(slots).into_canonical();
        let data = (0..)
            .map(|position| match position % 4 {
                1 | 2 => first + position,
                _ => 0,
            })
            .take(structure.size().unwrap())
            .collect();
        DenseTensor::from_storage_data(data, structure).unwrap()
    }

    #[test]
    fn sparse_metric_signs_follow_absolute_coordinates() {
        let rep = alternating();
        let free = |index: usize| rep.new_slot(2, index);
        let contracted = rep.new_slot(4, 10);

        let vectors = [tensor([contracted], 2), tensor([contracted], 5)];
        // -(2 + 1) (5 + 1) + (2 + 2) (5 + 2)
        assert_eq!(vectors[0].contract(&vectors[1]).unwrap().scalar(), Some(10),);
        // Free slots before, after and around those of the other operand.
        for [lhs, rhs] in [
            vectors,
            [
                tensor([free(0), contracted], 2),
                tensor([free(2), contracted], 5),
            ],
            [
                tensor([free(2), contracted], 2),
                tensor([free(0), contracted], 5),
            ],
            [
                tensor([free(0), free(4), contracted], 2),
                tensor([free(2), contracted], 5),
            ],
        ] {
            let expected = lhs.contract(&rhs).unwrap();
            let (sparse_lhs, sparse_rhs) = (lhs.to_sparse(), rhs.to_sparse());
            assert_eq!(lhs.contract(&sparse_rhs).unwrap().data, expected.data);
            assert_eq!(sparse_lhs.contract(&rhs).unwrap().data, expected.data);
            let sparse = sparse_lhs.contract(&sparse_rhs).unwrap();
            assert_eq!(sparse.to_dense().data, expected.data);
        }
    }
}
