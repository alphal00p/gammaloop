//! Selector contractions.
//!
//! A selector has exactly one non-zero entry per contracted coordinate, so
//! contracting it with a target only copies (and possibly negates or scales)
//! target components. Rank-1 one-hot selectors pick a single coordinate;
//! rank-2 signed permutations relabel the contracted coordinates.

use std::collections::HashMap;

use eyre::eyre;
use linnet::half_edge::subgraph::SubSetLike;
use symbolica::atom::Atom;

use crate::algebra::algebraic_traits::IsZero;
use crate::algebra::upgrading_arithmetic::{FallibleAddAssign, FallibleSubAssign};
use crate::contraction::{ContractionError, check_matched_slots};
use crate::iterators::IteratableTensor;
use crate::structure::concrete_index::ConcreteIndex;
use crate::structure::slot::IsAbstractSlot;
use crate::structure::{HasStructure, MergeInfo, SlotIndex, StructureContract, TensorStructure};
use crate::tensors::data::{DataTensor, DenseTensor, SparseTensor};

use super::grouped_contract;
use super::grouped_contract::{AxisFibers, FiberCoordinate};

/// Contracts `left` with `right` through a selector shortcut, or returns
/// `None` when neither operand is a supported selector.
pub(super) fn selector_contract<I>(
    left: &DataTensor<Atom, I>,
    right: &DataTensor<Atom, I>,
) -> Result<Option<DataTensor<Atom, I>>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    let (resulting_structure, pos_left, pos_right, merge_info) =
        left.structure().merge(right.structure())?;
    check_matched_slots(left.structure(), pos_left.included_iter())?;

    if pos_left.n_included() != 1 || pos_right.n_included() != 1 {
        return Ok(None);
    }

    let left_axis = pos_left
        .included_iter()
        .next()
        .expect("one included left slot");
    let right_axis = pos_right
        .included_iter()
        .next()
        .expect("one included right slot");

    if grouped_contract::has_nonzero_sparse_default(left)
        || grouped_contract::has_nonzero_sparse_default(right)
    {
        return Ok(None);
    }

    if let Some(result) =
        contract_one_hot_selector_data(left, right, resulting_structure.clone(), right_axis.0)?
    {
        return Ok(Some(result));
    }
    if let Some(result) =
        contract_one_hot_selector_data(right, left, resulting_structure.clone(), left_axis.0)?
    {
        return Ok(Some(result));
    }
    let left = ContractedOperand {
        tensor: left,
        axis: left_axis,
    };
    let right = ContractedOperand {
        tensor: right,
        axis: right_axis,
    };
    for side in [SelectorSide::Left, SelectorSide::Right] {
        let (selector, target) = match side {
            SelectorSide::Left => (left, right),
            SelectorSide::Right => (right, left),
        };
        let Some(selector_output_axis) =
            selector_output_axis(&merge_info, side, left.free_count(), right.free_count())
        else {
            continue;
        };
        let plan = SignedPermutationPlan {
            selector,
            target,
            selector_output_axis,
            selector_role: selector_role(&merge_info, side),
        };
        if let Some(result) = plan.contract(&resulting_structure)? {
            return Ok(Some(result));
        }
    }
    Ok(None)
}

fn one_hot_component<I>(
    tensor: &DataTensor<Atom, I>,
) -> Result<Option<(ConcreteIndex, Atom)>, ContractionError>
where
    I: TensorStructure,
{
    if tensor.order() != 1 {
        return Ok(None);
    }
    let Some(dim_res) = tensor.structure().external_dims_iter().next() else {
        return Ok(None);
    };
    let dim = usize::try_from(dim_res)?;
    if dim == 0 {
        return Ok(None);
    }

    let mut found: Option<(ConcreteIndex, &Atom)> = None;
    match tensor {
        DataTensor::Dense(dense) => {
            if dense.data.len() != dim {
                return Err(eyre!(
                    "dense selector stores {} components for size {dim}",
                    dense.data.len()
                )
                .into());
            }
            for (index, value) in dense.data.iter().enumerate() {
                if grouped_contract::is_ordinary_exact_zero(value) {
                    continue;
                }
                if found.is_some() {
                    return Ok(None);
                }
                found = Some((index, value));
            }
        }
        DataTensor::Sparse(sparse) => {
            for (flat, value) in &sparse.elements {
                let index = usize::from(*flat);
                if index >= dim {
                    return Err(eyre!(
                        "sparse flat index {index} out of bounds for selector size {dim}"
                    )
                    .into());
                }
                if grouped_contract::is_ordinary_exact_zero(value) {
                    continue;
                }
                if found.is_some() {
                    return Ok(None);
                }
                found = Some((index, value));
            }
        }
    }

    let Some((index, value)) = found else {
        return Ok(None);
    };
    if !grouped_contract::is_safe_for_grouped_sum(value) {
        return Ok(None);
    }
    Ok(Some((index, value.clone())))
}

fn contract_one_hot_selector_data<I>(
    selector: &DataTensor<Atom, I>,
    target: &DataTensor<Atom, I>,
    resulting_structure: I,
    target_axis: usize,
) -> Result<Option<DataTensor<Atom, I>>, ContractionError>
where
    I: TensorStructure + Clone,
{
    let Some((selected_component, selector_value)) = one_hot_component(selector)? else {
        return Ok(None);
    };
    if let DataTensor::Sparse(sparse_target) = target {
        grouped_contract::validate_sparse_keys(sparse_target)?;
    }
    if !target_is_ordinary(target) {
        return Ok(None);
    }

    let target_slot = target
        .structure()
        .external_structure()
        .get(target_axis)
        .copied()
        .ok_or_else(|| eyre!("matched selector target axis out of bounds"))?;
    let target_dim = usize::try_from(target_slot.dim())?;
    if selected_component >= target_dim {
        return Err(eyre!("selector component out of target representation bounds").into());
    }
    let negative_metric_component = target_slot.rep().try_is_neg(selected_component)?;

    let mut result = SparseTensor::empty(resulting_structure, Atom::Zero);
    for (mut index, value) in target.iter_expanded() {
        if value.is_zero() || index.indices[target_axis] != selected_component {
            continue;
        }

        index.indices.remove(target_axis);
        let mut value = value.clone();
        if selector_value != Atom::num(1) {
            value *= selector_value.clone();
        }
        if negative_metric_component {
            value = -value;
        }
        result.smart_set(&index.indices, value)?;
    }

    Ok(Some(DataTensor::Sparse(result)))
}

/// One operand of a single-slot contraction with its contracted slot.
#[derive(Debug)]
struct ContractedOperand<'a, I> {
    tensor: &'a DataTensor<Atom, I>,
    axis: SlotIndex,
}

impl<I> Clone for ContractedOperand<'_, I> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<I> Copy for ContractedOperand<'_, I> {}

impl<I: TensorStructure> ContractedOperand<'_, I> {
    fn free_count(&self) -> usize {
        self.tensor.order().saturating_sub(1)
    }
}

/// The operand tried as a signed-permutation selector.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum SelectorSide {
    Left,
    Right,
}

/// Position of the selector in the generic contraction kernel. The first
/// kernel operand supplies the metric signs and the left factor of products.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum KernelRole {
    First,
    Second,
}

/// Mirrors `Contract::contract`: clean merges put the operand whose free slots
/// lead first, while interleaved merges keep `left` first.
fn selector_role(merge_info: &MergeInfo, side: SelectorSide) -> KernelRole {
    match (merge_info, side) {
        (MergeInfo::SecondBeforeFirst, SelectorSide::Left)
        | (MergeInfo::FirstBeforeSecond | MergeInfo::Interleaved(_), SelectorSide::Right) => {
            KernelRole::Second
        }
        _ => KernelRole::First,
    }
}

/// Output position of the selector's single surviving slot, or `None` when
/// the selector side does not own exactly one free slot.
fn selector_output_axis(
    merge_info: &MergeInfo,
    side: SelectorSide,
    left_free: usize,
    right_free: usize,
) -> Option<usize> {
    let selector_free = match side {
        SelectorSide::Left => left_free,
        SelectorSide::Right => right_free,
    };
    if selector_free != 1 {
        return None;
    }
    match (merge_info, side) {
        (MergeInfo::FirstBeforeSecond, SelectorSide::Left)
        | (MergeInfo::SecondBeforeFirst, SelectorSide::Right) => Some(0),
        (MergeInfo::FirstBeforeSecond, SelectorSide::Right) => Some(left_free),
        (MergeInfo::SecondBeforeFirst, SelectorSide::Left) => Some(right_free),
        (MergeInfo::Interleaved(partition), side) => {
            let left_owned = side == SelectorSide::Left;
            let mut owned = (0..left_free + right_free)
                .filter(|&slot| partition[SlotIndex(slot)] == left_owned);
            let axis = owned.next()?;
            owned.next().is_none().then_some(axis)
        }
    }
}

/// Image of one contracted coordinate under a signed permutation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct SignedImage {
    image: usize,
    negative: bool,
}

/// A rank-2 selector with exactly one unit entry in every row and column.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct SignedPermutation {
    /// `forward[c]` is the surviving coordinate selected by contracted `c`.
    forward: Vec<SignedImage>,
    /// `inverse[q]` is the contracted coordinate mapped to surviving `q`.
    inverse: Vec<usize>,
    /// Whether generic contraction multiplies stored zeros of the selector.
    explicit_zeros: bool,
}

/// Collects the entries of a candidate signed permutation.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct SignedPermutationBuilder {
    dim: usize,
    contracted: SlotIndex,
    forward: Vec<Option<SignedImage>>,
    inverse: Vec<Option<usize>>,
    explicit_zeros: bool,
    one: Atom,
    minus_one: Atom,
}

impl SignedPermutationBuilder {
    fn new(dim: usize, contracted: SlotIndex) -> Self {
        SignedPermutationBuilder {
            dim,
            contracted,
            forward: vec![None; dim],
            inverse: vec![None; dim],
            explicit_zeros: false,
            one: Atom::num(1),
            minus_one: Atom::num(-1),
        }
    }

    /// Records the entry at selector flat index `flat` (below `dim * dim`),
    /// returning `false` when the selector cannot be a signed permutation.
    fn add(&mut self, flat: usize, value: &Atom) -> bool {
        if grouped_contract::is_ordinary_exact_zero(value) {
            self.explicit_zeros = true;
            return true;
        }
        let negative = if *value == self.one {
            false
        } else if *value == self.minus_one {
            true
        } else {
            return false;
        };
        let (row, column) = (flat / self.dim, flat % self.dim);
        let (coordinate, image) = if self.contracted.0 == 0 {
            (row, column)
        } else {
            (column, row)
        };
        if self.forward[coordinate].is_some() || self.inverse[image].is_some() {
            return false;
        }
        self.forward[coordinate] = Some(SignedImage { image, negative });
        self.inverse[image] = Some(coordinate);
        true
    }

    fn finish(self) -> Option<SignedPermutation> {
        Some(SignedPermutation {
            forward: self.forward.into_iter().collect::<Option<_>>()?,
            inverse: self.inverse.into_iter().collect::<Option<_>>()?,
            explicit_zeros: self.explicit_zeros,
        })
    }
}

impl SignedPermutation {
    /// Recognises a square rank-2 selector whose stored non-zero entries are
    /// exact `±1` forming a bijection between its contracted and free slot.
    fn detect<I: TensorStructure>(
        selector: &DataTensor<Atom, I>,
        contracted: SlotIndex,
    ) -> Result<Option<Self>, ContractionError> {
        if selector.order() != 2 || contracted.0 > 1 {
            return Ok(None);
        }
        let mut dims = selector
            .structure()
            .external_dims_iter()
            .map(usize::try_from);
        let (Some(Ok(rows)), Some(Ok(columns))) = (dims.next(), dims.next()) else {
            return Ok(None);
        };
        if rows != columns || rows == 0 {
            return Ok(None);
        }
        let dim = rows;
        let stored = match selector {
            DataTensor::Dense(dense) => dense.data.len(),
            DataTensor::Sparse(sparse) => sparse.elements.len(),
        };
        // A bijection stores at least `dim` entries; checking this first keeps
        // huge sparse candidates from allocating per-coordinate tables.
        if stored < dim {
            return Ok(None);
        }
        let Some(size) = dim.checked_mul(dim) else {
            return Ok(None);
        };

        let mut builder = SignedPermutationBuilder::new(dim, contracted);
        match selector {
            DataTensor::Dense(dense) => {
                if dense.data.len() != size {
                    return Err(eyre!(
                        "dense selector stores {} components for size {size}",
                        dense.data.len()
                    )
                    .into());
                }
                for (flat, value) in dense.data.iter().enumerate() {
                    if !builder.add(flat, value) {
                        return Ok(None);
                    }
                }
            }
            DataTensor::Sparse(sparse) => {
                for (flat, value) in &sparse.elements {
                    let flat = usize::from(*flat);
                    if flat >= size {
                        return Err(eyre!(
                            "sparse flat index {flat} out of bounds for selector size {size}"
                        )
                        .into());
                    }
                    if !builder.add(flat, value) {
                        return Ok(None);
                    }
                }
            }
        }
        Ok(builder.finish())
    }

    fn dim(&self) -> usize {
        self.forward.len()
    }
}

/// Computes output components from single target components the way the
/// generic kernel accumulates the one surviving product.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct SignedTerm {
    forward: Vec<SignedImage>,
    /// Metric signs of the first kernel operand's contracted slot.
    metric: Vec<bool>,
    selector_role: KernelRole,
    one: Atom,
    minus_one: Atom,
}

impl SignedTerm {
    fn value(&self, coordinate: usize, target: &Atom) -> Atom {
        let SignedImage { negative, .. } = self.forward[coordinate];
        let metric_negative = self.metric[coordinate];
        if grouped_contract::is_safe_for_grouped_sum(target) {
            return if negative ^ metric_negative {
                -target
            } else {
                target.clone()
            };
        }
        // Finite-field, float, and exceptional coefficients replay the generic
        // arithmetic exactly, since `±1` products of them need not normalise.
        let unit = if negative { &self.minus_one } else { &self.one };
        let product = match self.selector_role {
            KernelRole::First => unit * target,
            KernelRole::Second => target * unit,
        };
        let mut value = Atom::Zero;
        if metric_negative {
            value.sub_assign_fallible(&product);
        } else {
            value.add_assign_fallible(&product);
        }
        value
    }
}

/// A candidate signed-permutation contraction of `target` by `selector`.
#[derive(Debug)]
struct SignedPermutationPlan<'a, I> {
    selector: ContractedOperand<'a, I>,
    target: ContractedOperand<'a, I>,
    /// Position of the selector's surviving slot in the merged structure.
    selector_output_axis: usize,
    selector_role: KernelRole,
}

impl<I> SignedPermutationPlan<'_, I>
where
    I: TensorStructure + Clone,
{
    /// Contracts in `O(output size)` for dense results and `O(nnz(target))`
    /// for sparse ones, or returns `None` when `selector` is not a signed
    /// permutation or generic zero products could not be skipped exactly.
    fn contract(
        &self,
        resulting_structure: &I,
    ) -> Result<Option<DataTensor<Atom, I>>, ContractionError> {
        let Some(permutation) =
            SignedPermutation::detect(self.selector.tensor, self.selector.axis)?
        else {
            return Ok(None);
        };
        let dim = permutation.dim();
        let target_structure = self.target.tensor.structure();
        let target_dim = target_structure
            .external_dims_iter()
            .nth(self.target.axis.0)
            .ok_or_else(|| eyre!("target contraction axis out of bounds"))?;
        let output_dim = resulting_structure
            .external_dims_iter()
            .nth(self.selector_output_axis)
            .ok_or_else(|| eyre!("selector output axis out of bounds"))?;
        if usize::try_from(target_dim)? != dim || usize::try_from(output_dim)? != dim {
            return Err(eyre!(
                "internal error (bug): signed permutation of dimension {dim} met target \
                 dimension {target_dim} and output dimension {output_dim}"
            )
            .into());
        }

        let target_count =
            grouped_contract::checked_free_fiber_count(target_structure, self.target.axis)?;
        let structure_size =
            grouped_contract::checked_dim_product(resulting_structure.external_dims_iter())?;
        let expected_size = if target_count == 0 {
            0
        } else {
            target_count
                .checked_mul(dim)
                .ok_or_else(|| eyre!("signed permutation output size overflows usize"))?
        };
        if expected_size != structure_size {
            return Err(eyre!(
                "internal error (bug): signed permutation produced {expected_size} components \
                 for a structure of size {structure_size}"
            )
            .into());
        }

        let sparse_output = matches!(
            (self.selector.tensor, self.target.tensor),
            (DataTensor::Sparse(_), DataTensor::Sparse(_))
        );
        if structure_size == 0 {
            if let DataTensor::Sparse(target) = self.target.tensor {
                grouped_contract::validate_sparse_keys(target)?;
            }
            return Ok(Some(if sparse_output {
                DataTensor::Sparse(SparseTensor::empty(resulting_structure.clone(), Atom::Zero))
            } else {
                DataTensor::Dense(DenseTensor {
                    data: Vec::new(),
                    structure: resulting_structure.clone(),
                })
            }));
        }
        if !sparse_output {
            grouped_contract::check_atom_allocation(structure_size)?;
        }
        // Generic contraction multiplies stored selector zeros with target
        // components; skipping those products is exact only for ordinary ones.
        if permutation.explicit_zeros && !target_is_ordinary(self.target.tensor) {
            return Ok(None);
        }

        let metric_operand = match self.selector_role {
            KernelRole::First => self.selector,
            KernelRole::Second => self.target,
        };
        let metric_rep = metric_operand
            .tensor
            .structure()
            .get_rep(metric_operand.axis)
            .ok_or_else(|| eyre!("first contraction axis out of bounds"))?;
        let term = SignedTerm {
            metric: (0..dim)
                .map(|coordinate| metric_rep.try_is_neg(coordinate))
                .collect::<Result<_, _>>()?,
            forward: permutation.forward,
            selector_role: self.selector_role,
            one: Atom::num(1),
            minus_one: Atom::num(-1),
        };
        let target_fibers = AxisFibers::new(target_structure, self.target.axis, dim, target_count)?;
        let output_fibers = AxisFibers::new(
            resulting_structure,
            SlotIndex(self.selector_output_axis),
            dim,
            target_count,
        )?;

        let target_size = target_fibers.total_size()?;
        let result = match self.target.tensor {
            DataTensor::Dense(target) => {
                if target.data.len() != target_size {
                    return Err(eyre!(
                        "dense target stores {} components for size {target_size}",
                        target.data.len()
                    )
                    .into());
                }
                let data = (0..structure_size)
                    .map(|output| {
                        let FiberCoordinate { fiber, position } = output_fibers.locate(output);
                        let coordinate = permutation.inverse[position];
                        term.value(
                            coordinate,
                            &target.data[target_fibers.flat_index(fiber, coordinate)],
                        )
                    })
                    .collect();
                DataTensor::Dense(DenseTensor {
                    data,
                    structure: resulting_structure.clone(),
                })
            }
            DataTensor::Sparse(target) => {
                let mut outputs = target.elements.iter().map(|(flat, value)| {
                    let FiberCoordinate { fiber, position } =
                        target_fibers.try_locate(*flat, target_size)?;
                    let image = term.forward[position].image;
                    Ok::<_, ContractionError>((
                        output_fibers.flat_index(fiber, image),
                        term.value(position, value),
                    ))
                });
                if sparse_output {
                    let mut elements = HashMap::with_capacity(target.elements.len());
                    for output in outputs {
                        let (index, value) = output?;
                        if !IsZero::is_zero(&value) {
                            elements.insert(index.into(), value);
                        }
                    }
                    DataTensor::Sparse(SparseTensor {
                        zero: Atom::Zero,
                        elements,
                        structure: resulting_structure.clone(),
                    })
                } else {
                    let mut data = vec![Atom::Zero; structure_size];
                    outputs.try_for_each(|output| {
                        let (index, value) = output?;
                        data[index] = value;
                        Ok::<_, ContractionError>(())
                    })?;
                    DataTensor::Dense(DenseTensor {
                        data,
                        structure: resulting_structure.clone(),
                    })
                }
            }
        };
        Ok(Some(result))
    }
}

/// Reports whether every stored component of `tensor` keeps `0 * value`
/// an exact ordinary zero that sums without reordering mixed domains.
fn target_is_ordinary<I>(tensor: &DataTensor<Atom, I>) -> bool {
    match tensor {
        DataTensor::Dense(dense) => dense
            .data
            .iter()
            .all(grouped_contract::is_safe_for_grouped_sum),
        DataTensor::Sparse(sparse) => sparse
            .elements
            .values()
            .all(grouped_contract::is_safe_for_grouped_sum),
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;
    use std::time::Instant;

    use symbolica::atom::{Atom, AtomCore};
    use symbolica::coefficient::Coefficient;
    use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
    use symbolica::domains::integer::Z;
    use symbolica::domains::rational::Q;
    use symbolica::{function, parse, symbol};

    use crate::contraction::Contract;
    use crate::structure::{HasStructure, OrderedStructure, TensorStructure};
    use crate::tensors::data::{DataTensor, DenseTensor, SetTensorData, SparseTensor};
    use crate::tensors::parametric::ParamTensor;
    use crate::tensors::parametric::contract_test_support;
    use crate::tensors::parametric::contract_test_support::{MergeOrder, TestSlot, TestTensor};

    use super::{SignedImage, grouped_contract};

    /// A 4-cycle with alternating signs.
    const CYCLE: [SignedImage; 4] = [
        SignedImage {
            image: 2,
            negative: false,
        },
        SignedImage {
            image: 0,
            negative: true,
        },
        SignedImage {
            image: 3,
            negative: false,
        },
        SignedImage {
            image: 1,
            negative: true,
        },
    ];
    /// Another 4-cycle with the opposite sign pattern.
    const CYCLE_FLIPPED: [SignedImage; 4] = [
        SignedImage {
            image: 1,
            negative: true,
        },
        SignedImage {
            image: 3,
            negative: false,
        },
        SignedImage {
            image: 0,
            negative: true,
        },
        SignedImage {
            image: 2,
            negative: false,
        },
    ];
    /// A transposition plus two fixed points.
    const TRANSPOSITION: [SignedImage; 4] = [
        SignedImage {
            image: 1,
            negative: true,
        },
        SignedImage {
            image: 0,
            negative: false,
        },
        SignedImage {
            image: 2,
            negative: true,
        },
        SignedImage {
            image: 3,
            negative: false,
        },
    ];

    /// Dense selector over `contracted` and `free` (same dimension) whose
    /// entry at (contracted `c`, free `images[c].image`) is `±1`.
    fn selector(
        contracted: TestSlot,
        free: TestSlot,
        images: &[SignedImage],
    ) -> DenseTensor<Atom, OrderedStructure> {
        let structure = contract_test_support::structure(&[contracted, free]);
        let contracted_first = structure.external_structure()[0] == contracted;
        let dim = images.len();
        let mut data = vec![Atom::Zero; dim * dim];
        for (coordinate, image) in images.iter().enumerate() {
            let flat = if contracted_first {
                coordinate * dim + image.image
            } else {
                image.image * dim + coordinate
            };
            data[flat] = Atom::num(if image.negative { -1 } else { 1 });
        }
        DenseTensor { data, structure }
    }

    /// Dense, sparse with an explicit zero, and sparse without stored zeros.
    fn selector_variants(dense: &DenseTensor<Atom, OrderedStructure>) -> [TestTensor; 3] {
        let [dense_variant, explicit_zero] = contract_test_support::storage_variants(dense);
        [
            dense_variant,
            explicit_zero,
            DataTensor::Sparse(dense.to_sparse()),
        ]
    }

    fn is_sparse_pair(left: &TestTensor, right: &TestTensor) -> bool {
        matches!(
            (left, right),
            (DataTensor::Sparse(_), DataTensor::Sparse(_))
        )
    }

    /// Requires the selector shortcut to apply and to reproduce generic
    /// contraction exactly in both operand orders, also through
    /// `ParamTensor::contract`.
    fn assert_selector_matches_generic(selector: &TestTensor, target: &TestTensor) -> MergeOrder {
        for (left, right) in [(selector, target), (target, selector)] {
            let reference = left.contract(right).unwrap();
            let shortcut = super::selector_contract(left, right)
                .unwrap()
                .expect("signed permutation selector applies");
            assert_eq!(shortcut, reference, "left {left:?}\nright {right:?}");
            let param = ParamTensor::composite(left.clone())
                .contract(&ParamTensor::composite(right.clone()))
                .unwrap();
            assert_eq!(param.tensor, reference);
        }
        contract_test_support::merge_order(selector, target)
    }

    /// Requires generic contraction, which the selector shortcut declined.
    fn assert_selector_declines(selector: &TestTensor, target: &TestTensor) {
        for (left, right) in [(selector, target), (target, selector)] {
            assert!(
                super::selector_contract(left, right).unwrap().is_none(),
                "left {left:?}\nright {right:?}"
            );
            let param = ParamTensor::composite(left.clone())
                .contract(&ParamTensor::composite(right.clone()))
                .unwrap();
            assert_eq!(param.tensor, left.contract(right).unwrap());
        }
    }

    fn target_cases() -> Vec<Vec<TestSlot>> {
        vec![
            // Contracted slot leading, middle, and trailing in the target.
            vec![
                contract_test_support::minkowski(4, 5),
                contract_test_support::minkowski(4, 7),
                contract_test_support::minkowski(4, 9),
            ],
            vec![
                contract_test_support::minkowski(4, 3),
                contract_test_support::minkowski(4, 5),
                contract_test_support::minkowski(4, 9),
            ],
            vec![
                contract_test_support::minkowski(4, 3),
                contract_test_support::minkowski(4, 4),
                contract_test_support::minkowski(4, 5),
            ],
            // Rank-one target.
            vec![contract_test_support::minkowski(4, 5)],
            // Free slots of other representations around the contraction.
            vec![
                contract_test_support::euclidean(2, 0),
                contract_test_support::minkowski(4, 5),
                contract_test_support::euclidean(3, 1),
            ],
        ]
    }

    /// Signed permutations through a Minkowski slot cover every pair of
    /// permutation and metric signs, both contracted slots of the selector,
    /// every target axis placement, and all three merge orders.
    #[test]
    fn signed_permutation_matches_generic_for_every_storage_pair_and_merge_order() {
        let mut orders = HashSet::new();
        let mut sign_pairs = HashSet::new();
        let mut contracted_slots = HashSet::new();
        for (case, target_slots) in target_cases().into_iter().enumerate() {
            let target = contract_test_support::dense_tensor(&target_slots, |flat| {
                contract_test_support::symbolic_component(case, flat)
            });
            for images in [&CYCLE[..], &CYCLE_FLIPPED[..], &TRANSPOSITION[..]] {
                for free in [
                    contract_test_support::minkowski(4, 1),
                    contract_test_support::minkowski(4, 6),
                    contract_test_support::minkowski(4, 8),
                    contract_test_support::minkowski(4, 12),
                    contract_test_support::euclidean(4, 2),
                ] {
                    let selector = selector(contract_test_support::minkowski(4, 5), free, images);
                    contracted_slots.insert(
                        selector.structure.external_structure()[0]
                            == contract_test_support::minkowski(4, 5),
                    );
                    for (coordinate, image) in images.iter().enumerate() {
                        sign_pairs.insert((image.negative, coordinate > 0));
                    }
                    for selector in &selector_variants(&selector) {
                        for target in &contract_test_support::storage_variants(&target) {
                            orders.insert(assert_selector_matches_generic(selector, target));
                        }
                    }
                }
            }
        }
        assert_eq!(orders.len(), 3, "missing merge orders in {orders:?}");
        assert_eq!(sign_pairs.len(), 4, "missing sign pairs in {sign_pairs:?}");
        assert_eq!(contracted_slots.len(), 2);
    }

    /// Gapped metric signs follow absolute contracted positions; the reference
    /// is generic dense--dense contraction of the densified operands, as the
    /// generic dense--sparse kernels mis-sign gapped metrics.
    #[test]
    fn signed_permutation_follows_custom_metric_positions() {
        let images = [
            SignedImage {
                image: 3,
                negative: true,
            },
            SignedImage {
                image: 0,
                negative: false,
            },
            SignedImage {
                image: 4,
                negative: true,
            },
            SignedImage {
                image: 1,
                negative: false,
            },
            SignedImage {
                image: 2,
                negative: false,
            },
        ];
        let target = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(2, 0),
                contract_test_support::custom_metric(5, 5),
                contract_test_support::euclidean(2, 9),
            ],
            |flat| {
                if flat % 3 == 0 {
                    Atom::Zero
                } else {
                    function!(symbol!("selector_q"), Atom::num(flat as i64))
                }
            },
        );
        for free in [
            contract_test_support::custom_metric(5, 2),
            contract_test_support::custom_metric(5, 7),
            contract_test_support::custom_metric(5, 11),
        ] {
            let selector = selector(contract_test_support::custom_metric(5, 5), free, &images);
            for selector in &selector_variants(&selector) {
                for target in &contract_test_support::storage_variants(&target) {
                    for (left, right) in [(selector, target), (target, selector)] {
                        let shortcut = super::selector_contract(left, right).unwrap().unwrap();
                        assert_eq!(
                            matches!(shortcut, DataTensor::Sparse(_)),
                            is_sparse_pair(left, right)
                        );
                        assert_eq!(
                            shortcut.structure(),
                            left.contract(right).unwrap().structure()
                        );
                        assert_eq!(
                            shortcut.to_bare_dense().data,
                            contract_test_support::dense_reference(left, right)
                        );
                    }
                }
            }
        }
    }

    fn rank_three_target() -> DenseTensor<Atom, OrderedStructure> {
        contract_test_support::dense_tensor(
            &[
                contract_test_support::minkowski(4, 5),
                contract_test_support::minkowski(4, 7),
                contract_test_support::minkowski(4, 9),
            ],
            |flat| contract_test_support::symbolic_component(11, flat),
        )
    }

    /// Selectors that are not genuine signed permutations stay generic.
    #[test]
    fn signed_permutation_rejects_non_bijections() {
        let target = rank_three_target();
        let valid = selector(
            contract_test_support::minkowski(4, 5),
            contract_test_support::minkowski(4, 8),
            &CYCLE,
        );
        let with_entry = |flat: usize, value: Atom| {
            let mut tensor = valid.clone();
            tensor.data[flat] = value;
            tensor
        };
        // The contracted slot leads, so (contracted c, free q) is at `4 * c + q`;
        // `CYCLE` maps 0 -> 2 and 1 -> 0.
        let duplicate_in_row = with_entry(1, Atom::num(1));
        let mut duplicate_in_column = with_entry(4, Atom::Zero);
        duplicate_in_column.data[6] = Atom::num(1);
        let zero_row = with_entry(2, Atom::Zero);
        let non_unit = with_entry(2, Atom::num(2));
        let symbolic = with_entry(2, parse!("x"));
        let non_square = contract_test_support::dense_tensor(
            &[
                contract_test_support::minkowski(4, 5),
                contract_test_support::euclidean(3, 8),
            ],
            |flat| {
                if flat % 4 == 0 {
                    Atom::num(1)
                } else {
                    Atom::Zero
                }
            },
        );
        for rejected in [
            duplicate_in_row,
            duplicate_in_column,
            zero_row,
            non_unit,
            symbolic,
            non_square,
        ] {
            for rejected in &selector_variants(&rejected) {
                for target in &contract_test_support::storage_variants(&target) {
                    assert_selector_declines(rejected, target);
                }
            }
        }

        let mut nonzero_default = SparseTensor::empty(valid.structure.clone(), parse!("z"));
        for (flat, value) in valid.data.iter().enumerate() {
            if !value.is_zero() {
                nonzero_default
                    .set_flat(flat.into(), value.clone())
                    .unwrap();
            }
        }
        let nonzero_default = DataTensor::Sparse(nonzero_default);
        for target in &contract_test_support::storage_variants(&target) {
            assert_selector_declines(&nonzero_default, target);
        }

        // A valid selector against a target with a non-zero sparse default.
        let mut target_default = SparseTensor::empty(target.structure.clone(), parse!("w"));
        target_default.set_flat(3.into(), parse!("v")).unwrap();
        let target_default = DataTensor::Sparse(target_default);
        for selector in &selector_variants(&valid) {
            assert_selector_declines(selector, &target_default);
        }
    }

    /// Stored selector zeros multiply every target component in generic
    /// contraction, so infinities and finite-field values stay generic there
    /// (keeping `Indeterminate` parity); a selector storing only its `±1`
    /// entries replays the generic single-term arithmetic exactly.
    #[test]
    fn signed_permutation_preserves_exceptional_products() {
        let field = Zp64::new(5);
        let two = field.to_element(2);
        let ff_two = Atom::num(Coefficient::from_finite_field(field, two));
        let indeterminate = Atom::num(Coefficient::indeterminate());
        // Each special with whether a stored zero turns its product Indeterminate.
        let specials = [
            (Atom::num(Coefficient::complex_infinity()), true),
            (indeterminate.clone(), true),
            (ff_two.clone(), true),
            (ff_two.clone() * parse!("x"), true),
            (parse!("x") + &ff_two, false),
            (Atom::num(Coefficient::from(1.5)), false),
        ];
        for (special, zero_product_indeterminate) in specials {
            let target = contract_test_support::dense_tensor(
                &[
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::euclidean(2, 0),
                ],
                |flat| match flat {
                    3 => special.clone(),
                    flat => function!(symbol!("selector_t"), Atom::num(flat as i64)),
                },
            );
            let valid = selector(
                contract_test_support::minkowski(4, 5),
                contract_test_support::minkowski(4, 8),
                &CYCLE,
            );
            let [dense, explicit_zero, implicit] = selector_variants(&valid);
            for target in &contract_test_support::storage_variants(&target) {
                assert_selector_declines(&dense, target);
                assert_selector_declines(&explicit_zero, target);
                assert_selector_matches_generic(&implicit, target);
            }
            let reference = DataTensor::Dense(valid.clone())
                .contract(&DataTensor::Dense(target.clone()))
                .unwrap();
            assert_eq!(
                reference.to_bare_dense().data.contains(&indeterminate),
                zero_product_indeterminate,
                "special {special}"
            );

            // A 1 × 1 dense selector stores no zeros.
            let unit = DataTensor::Dense(contract_test_support::dense_tensor(
                &[
                    contract_test_support::minkowski(1, 5),
                    contract_test_support::minkowski(1, 8),
                ],
                |_| Atom::num(-1),
            ));
            let single = contract_test_support::dense_tensor(
                &[
                    contract_test_support::minkowski(1, 5),
                    contract_test_support::euclidean(2, 0),
                ],
                |flat| match flat {
                    0 => special.clone(),
                    _ => parse!("y"),
                },
            );
            for single in &contract_test_support::storage_variants(&single) {
                assert_selector_matches_generic(&unit, single);
            }
        }
    }

    /// Zero free target dimensions yield empty storage of the generic kind
    /// without allocating, and malformed sparse keys are rejected.
    #[test]
    fn signed_permutation_handles_zero_dimensions_and_malformed_sparse() {
        let valid = selector(
            contract_test_support::minkowski(4, 5),
            contract_test_support::minkowski(4, 8),
            &CYCLE,
        );
        for target_slots in [
            vec![
                contract_test_support::euclidean(0, 0),
                contract_test_support::minkowski(4, 5),
            ],
            vec![
                contract_test_support::euclidean(0, 0),
                contract_test_support::euclidean(1usize << 62, 1),
                contract_test_support::minkowski(4, 5),
            ],
        ] {
            let structure = contract_test_support::structure(&target_slots);
            let targets = [
                DataTensor::Dense(DenseTensor {
                    data: Vec::new(),
                    structure: structure.clone(),
                }),
                DataTensor::Sparse(SparseTensor::empty(structure, Atom::Zero)),
            ];
            for selector in &selector_variants(&valid) {
                for target in &targets {
                    for (left, right) in [(selector, target), (target, selector)] {
                        let shortcut = super::selector_contract(left, right).unwrap().unwrap();
                        assert_eq!(
                            matches!(shortcut, DataTensor::Sparse(_)),
                            is_sparse_pair(left, right)
                        );
                        assert!(shortcut.to_bare_dense().data.is_empty());
                    }
                }
            }
        }

        let target = rank_three_target();
        let mut malformed_selector = valid.to_sparse();
        malformed_selector.elements.insert(99.into(), Atom::num(1));
        let malformed_selector = DataTensor::Sparse(malformed_selector);
        let mut malformed_target = target.to_sparse();
        malformed_target.elements.insert(999.into(), Atom::num(1));
        let malformed_target = DataTensor::Sparse(malformed_target);
        for target in &contract_test_support::storage_variants(&target) {
            assert!(super::selector_contract(&malformed_selector, target).is_err());
            assert!(super::selector_contract(target, &malformed_selector).is_err());
        }
        for selector in &selector_variants(&valid) {
            assert!(super::selector_contract(selector, &malformed_target).is_err());
            assert!(super::selector_contract(&malformed_target, selector).is_err());
        }

        // Malformed sparse key 0 in a zero-sized target [0, 4] must return an error.
        let mut malformed_zero_target = SparseTensor::empty(
            contract_test_support::structure(&[
                contract_test_support::euclidean(0, 0),
                contract_test_support::minkowski(4, 5),
            ]),
            Atom::Zero,
        );
        malformed_zero_target
            .elements
            .insert(0.into(), Atom::num(1));
        let malformed_zero_target = DataTensor::Sparse(malformed_zero_target);
        for selector in &selector_variants(&valid) {
            assert!(super::selector_contract(selector, &malformed_zero_target).is_err());
            assert!(super::selector_contract(&malformed_zero_target, selector).is_err());
        }
    }

    /// Rejects non-ordinary unit entries (`1.0`, `FF_5(1)`), covers rational-
    /// polynomial targets, and checks both `+1` and `-1` dimension-1 selectors.
    #[test]
    fn signed_permutation_rejects_non_ordinary_units_and_handles_dim_one_and_ratpoly() {
        let field = Zp64::new(5);
        let one_elem = field.to_element(1);
        let ff_one = Atom::num(Coefficient::from_finite_field(field.clone(), one_elem));
        let float_one = Atom::num(1.0);
        let sel_struct = contract_test_support::structure(&[
            contract_test_support::euclidean(2, 5),
            contract_test_support::euclidean(2, 8),
        ]);
        let target = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(2, 5),
                contract_test_support::euclidean(2, 9),
            ],
            |flat| parse!("x") + Atom::num(flat as i64),
        );
        for non_ordinary_unit in [float_one, ff_one] {
            let bad_selector = DenseTensor {
                data: vec![
                    non_ordinary_unit.clone(),
                    Atom::Zero,
                    Atom::Zero,
                    non_ordinary_unit,
                ],
                structure: sel_struct.clone(),
            };
            for sel in &selector_variants(&bad_selector) {
                for tgt in &contract_test_support::storage_variants(&target) {
                    assert!(super::selector_contract(sel, tgt).unwrap().is_none());
                    assert!(super::selector_contract(tgt, sel).unwrap().is_none());
                }
            }
        }

        // Rational-polynomial target paired with dense/sparse signed permutation.
        let rat_poly = Atom::num(Coefficient::RationalPolynomial(
            parse!("(x + 1) / (x + 2)").to_rational_polynomial(&Q, &Z, None),
        ));
        let valid = selector(
            contract_test_support::minkowski(4, 5),
            contract_test_support::minkowski(4, 8),
            &CYCLE,
        );
        let rat_target = contract_test_support::dense_tensor(
            &[
                contract_test_support::minkowski(4, 5),
                contract_test_support::euclidean(2, 9),
            ],
            |flat| {
                if flat == 0 {
                    rat_poly.clone()
                } else {
                    parse!("y") + Atom::num(flat as i64)
                }
            },
        );
        for sel in &selector_variants(&valid) {
            for tgt in &contract_test_support::storage_variants(&rat_target) {
                for (left, right) in [(sel, tgt), (tgt, sel)] {
                    let reference = left.contract(right).unwrap();
                    let param = ParamTensor::composite(left.clone())
                        .contract(&ParamTensor::composite(right.clone()))
                        .unwrap();
                    assert_eq!(param.tensor, reference);
                }
            }
        }

        // Dimension-1 selector with both `+1` and `-1`, including Minkowski and
        // non-ordinary targets (d = 1 has no stored zeros in dense storage).
        let elem = field.to_element(2);
        let ff_two = Atom::num(Coefficient::from_finite_field(field, elem));
        let pos_inf = Atom::num(Coefficient::positive_infinity());
        for negative in [false, true] {
            let dim1 = selector(
                contract_test_support::minkowski(1, 5),
                contract_test_support::minkowski(1, 8),
                &[SignedImage { image: 0, negative }],
            );
            for entry in [parse!("x + y"), ff_two.clone(), pos_inf.clone()] {
                let dim1_target = DenseTensor {
                    data: vec![entry.clone(), parse!("z")],
                    structure: contract_test_support::structure(&[
                        contract_test_support::minkowski(1, 5),
                        contract_test_support::euclidean(2, 9),
                    ]),
                };
                for sel in &selector_variants(&dim1) {
                    for tgt in &contract_test_support::storage_variants(&dim1_target) {
                        for (left, right) in [(sel, tgt), (tgt, sel)] {
                            let reference = left.contract(right).unwrap();
                            let shortcut = super::selector_contract(left, right).unwrap().unwrap();
                            assert_eq!(shortcut, reference);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn one_hot_selector_respects_non_ordinary_values_defaults_and_huge_sparse_metric() {
        // Dense 2x2 identity contracted with [+inf, 0] must yield [+inf, Indeterminate]
        // via fallback rather than dropping the `0 * +inf` term in one-hot shortcut.
        let identity = DataTensor::Dense(selector(
            contract_test_support::euclidean(2, 0),
            contract_test_support::euclidean(2, 5),
            &[
                SignedImage {
                    image: 0,
                    negative: false,
                },
                SignedImage {
                    image: 1,
                    negative: false,
                },
            ],
        ));
        let inf_vec = DataTensor::Dense(DenseTensor {
            data: vec![Atom::num(Coefficient::positive_infinity()), Atom::Zero],
            structure: contract_test_support::structure(&[contract_test_support::euclidean(2, 5)]),
        });
        for (left, right) in [(&identity, &inf_vec), (&inf_vec, &identity)] {
            assert!(super::selector_contract(left, right).unwrap().is_none());
            let reference = left.contract(right).unwrap();
            let param = ParamTensor::composite(left.clone())
                .contract(&ParamTensor::composite(right.clone()))
                .unwrap();
            assert_eq!(param.tensor, reference);
            let dense = param.tensor.to_bare_dense();
            assert_eq!(dense.data[0], Atom::num(Coefficient::positive_infinity()));
            assert_eq!(dense.data[1], Atom::num(Coefficient::indeterminate()));
        }

        // Dense [1, 0] contracted with dense [+inf, +inf] must also defer so 0 * +inf
        // produces Indeterminate rather than skipping the explicit zero entry.
        let unit_vec = DataTensor::Dense(DenseTensor {
            data: vec![Atom::num(1), Atom::Zero],
            structure: contract_test_support::structure(&[contract_test_support::euclidean(2, 5)]),
        });
        let inf_pair = DataTensor::Dense(DenseTensor {
            data: vec![
                Atom::num(Coefficient::positive_infinity()),
                Atom::num(Coefficient::positive_infinity()),
            ],
            structure: contract_test_support::structure(&[contract_test_support::euclidean(2, 5)]),
        });
        for (left, right) in [(&unit_vec, &inf_pair), (&inf_pair, &unit_vec)] {
            assert!(super::selector_contract(left, right).unwrap().is_none());
            let reference = left.contract(right).unwrap();
            let param = ParamTensor::composite(left.clone())
                .contract(&ParamTensor::composite(right.clone()))
                .unwrap();
            assert_eq!(param.tensor, reference);
        }

        // Nonzero sparse default with a one-hot selector must defer to generic contraction.
        let mut nonzero_default_target = SparseTensor::empty(
            contract_test_support::structure(&[
                contract_test_support::euclidean(2, 5),
                contract_test_support::euclidean(2, 9),
            ]),
            parse!("bg"),
        );
        nonzero_default_target.set(&[0, 0], parse!("a")).unwrap();
        let nonzero_default_target = DataTensor::Sparse(nonzero_default_target);
        for (left, right) in [
            (&unit_vec, &nonzero_default_target),
            (&nonzero_default_target, &unit_vec),
        ] {
            assert!(super::selector_contract(left, right).unwrap().is_none());
            let reference = left.contract(right).unwrap();
            let param = ParamTensor::composite(left.clone())
                .contract(&ParamTensor::composite(right.clone()))
                .unwrap();
            assert_eq!(param.tensor, reference);
        }

        // Huge sparse Minkowski one-hot vector must check `is_neg` in O(1) without
        // materializing a dimension-sized metric table.
        let huge_dim = 1usize << 60;
        let mut huge_selector = SparseTensor::empty(
            contract_test_support::structure(&[contract_test_support::minkowski(huge_dim, 5)]),
            Atom::Zero,
        );
        huge_selector.elements.insert(7usize.into(), parse!("c"));
        let mut huge_target = SparseTensor::empty(
            contract_test_support::structure(&[
                contract_test_support::minkowski(huge_dim, 5),
                contract_test_support::euclidean(2, 9),
            ]),
            Atom::Zero,
        );
        let target_coords = if huge_target.structure().external_structure()[0]
            == contract_test_support::minkowski(huge_dim, 5)
        {
            [7usize, 1usize]
        } else {
            [1usize, 7usize]
        };
        huge_target.set(&target_coords, parse!("v")).unwrap();
        let huge_selector = DataTensor::Sparse(huge_selector);
        let huge_target = DataTensor::Sparse(huge_target);
        let contracted = super::selector_contract(&huge_selector, &huge_target)
            .unwrap()
            .unwrap();
        let DataTensor::Sparse(contracted) = contracted else {
            panic!("sparse one-hot contraction should return sparse storage");
        };
        assert_eq!(contracted.elements.len(), 1);
        assert_eq!(
            contracted.elements.get(&1usize.into()),
            Some(&-(parse!("c") * parse!("v")))
        );
    }

    /// Kernel selected by the selector footprint measurement.
    #[derive(Clone, Copy, Debug)]
    enum SelectorKernel {
        Selector,
        Grouped,
        Generic,
    }

    /// Storage of the target in the selector footprint measurement.
    #[derive(Clone, Copy, Debug)]
    enum SelectorStorage {
        Dense,
        Sparse,
    }

    /// Times a dimension-32 dense signed permutation applied to a symbolic
    /// rank-3 tensor and reports the peak resident set. Run each kernel in its
    /// own process: `--run-ignored only -E 'test(/selector_footprint/)' --no-capture`.
    fn measure_selector_footprint(kernel: SelectorKernel, storage: SelectorStorage) {
        const DIM: usize = 32;
        let images = (0..DIM)
            .map(|coordinate| SignedImage {
                image: (coordinate * 5 + 3) % DIM,
                negative: coordinate % 3 == 0,
            })
            .collect::<Vec<_>>();
        let selector = DataTensor::Dense(selector(
            contract_test_support::euclidean(DIM, 5),
            contract_test_support::euclidean(DIM, 30),
            &images,
        ));
        let target = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(DIM, 5),
                contract_test_support::euclidean(8, 7),
                contract_test_support::euclidean(8, 9),
            ],
            |flat| match storage {
                SelectorStorage::Sparse if flat % 4 != 0 => Atom::Zero,
                _ => {
                    let tag = function!(symbol!("selector_bench"), Atom::num(flat as i64));
                    (parse!("x") + tag) * (parse!("y") + Atom::num(flat as i64))
                }
            },
        );
        let target = match storage {
            SelectorStorage::Dense => DataTensor::Dense(target),
            SelectorStorage::Sparse => DataTensor::Sparse(target.to_sparse()),
        };

        let baseline = contract_test_support::peak_resident_kib();
        let start = Instant::now();
        let result = match kernel {
            SelectorKernel::Selector => super::selector_contract(&selector, &target)
                .unwrap()
                .unwrap(),
            SelectorKernel::Grouped => grouped_contract::grouped_atom_contract(&selector, &target)
                .unwrap()
                .unwrap(),
            SelectorKernel::Generic => selector.contract(&target).unwrap(),
        };
        let elapsed = start.elapsed();
        let peak = contract_test_support::peak_resident_kib();
        println!(
            "selector_footprint kernel={kernel:?} storage={storage:?} components={} \
             elapsed={elapsed:?} peak_before={baseline} KiB peak_after={peak} KiB \
             growth={} KiB",
            result.to_bare_dense().data.len(),
            peak.saturating_sub(baseline)
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn selector_footprint_selector_dense() {
        measure_selector_footprint(SelectorKernel::Selector, SelectorStorage::Dense);
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn selector_footprint_grouped_dense() {
        measure_selector_footprint(SelectorKernel::Grouped, SelectorStorage::Dense);
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn selector_footprint_generic_dense() {
        measure_selector_footprint(SelectorKernel::Generic, SelectorStorage::Dense);
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn selector_footprint_selector_sparse() {
        measure_selector_footprint(SelectorKernel::Selector, SelectorStorage::Sparse);
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn selector_footprint_grouped_sparse() {
        measure_selector_footprint(SelectorKernel::Grouped, SelectorStorage::Sparse);
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn selector_footprint_generic_sparse() {
        measure_selector_footprint(SelectorKernel::Generic, SelectorStorage::Sparse);
    }
}
