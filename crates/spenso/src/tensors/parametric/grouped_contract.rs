//! Grouped Atom contractions.
//!
//! Summing many symbolic products one at a time rebuilds the partial sum for
//! every term. These kernels collect the products of one output component and
//! normalise them with a single [`Atom::sum`] instead.

use std::mem;

use eyre::eyre;
use linnet::half_edge::subgraph::SubSetLike;
use linnet::half_edge::subgraph::subset::SubSet;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use symbolica::atom::{Atom, AtomView};
use symbolica::coefficient::CoefficientView;

use crate::algebra::upgrading_arithmetic::FallibleMul;
use crate::contraction::multicontract;
use crate::contraction::{ContractionError, check_matched_slots};
use crate::iterators::IteratableTensor;
use crate::structure::concrete_index::FlatIndex;
use crate::structure::dimension::Dimension;
use crate::structure::slot::IsAbstractSlot;
use crate::structure::{HasStructure, MergeInfo, SlotIndex, StructureContract, TensorStructure};
use crate::symbolic_parallelism::SymbolicParallelism;
use crate::tensors::data::{DataTensor, DenseTensor, GetTensorData, SparseTensor};

fn grouped_atom_sum(mut terms: Vec<Atom>) -> Atom {
    take_grouped_atom_sum(&mut terms)
}

/// Sums the collected terms of one component and leaves `terms` empty with its
/// capacity intact, so callers can reuse it as scratch storage.
fn take_grouped_atom_sum(terms: &mut Vec<Atom>) -> Atom {
    match terms.len() {
        0 => Atom::Zero,
        1 => terms.pop().expect("single grouped atom exists"),
        _ => {
            let sum = Atom::sum(terms.iter());
            terms.clear();
            sum
        }
    }
}

/// The single contracted slot of each operand, in contraction-kernel order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ContractedAxes {
    first: SlotIndex,
    second: SlotIndex,
}

impl ContractedAxes {
    /// Reads the one contracted slot of each operand from merge positions.
    fn single(first: &SubSet<SlotIndex>, second: &SubSet<SlotIndex>) -> Self {
        ContractedAxes {
            first: first
                .included_iter()
                .next()
                .expect("single first contraction axis"),
            second: second
                .included_iter()
                .next()
                .expect("single second contraction axis"),
        }
    }
}

pub(super) fn grouped_atom_contract<I>(
    left: &DataTensor<Atom, I>,
    right: &DataTensor<Atom, I>,
) -> Result<Option<DataTensor<Atom, I>>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    if [left, right].into_iter().any(
        |tensor| matches!(tensor, DataTensor::Sparse(sparse) if !sparse.zero.as_view().is_zero()),
    ) {
        return Ok(None);
    }

    let (resulting_structure, pos_left, pos_right, merge_info) =
        left.structure().merge(right.structure())?;
    check_matched_slots(left.structure(), pos_left.included_iter())?;
    let common_count = pos_left.n_included();

    // Like `Contract::contract`, the operand whose free slots lead the merged
    // structure is the first kernel operand.
    match (common_count, merge_info) {
        (0, _) | (_, MergeInfo::Interleaved(_)) => Ok(None),
        (1, MergeInfo::FirstBeforeSecond) => grouped_atom_single_contract(
            left,
            right,
            resulting_structure,
            ContractedAxes::single(&pos_left, &pos_right),
        )
        .map(Some),
        (1, MergeInfo::SecondBeforeFirst) => grouped_atom_single_contract(
            right,
            left,
            resulting_structure,
            ContractedAxes::single(&pos_right, &pos_left),
        )
        .map(Some),
        (_, MergeInfo::FirstBeforeSecond) => {
            grouped_atom_multi_contract(left, right, resulting_structure).map(Some)
        }
        (_, MergeInfo::SecondBeforeFirst) => {
            grouped_atom_multi_contract(right, left, resulting_structure).map(Some)
        }
    }
}

/// Contracts one slot of `first` with one slot of `second` when the merged
/// structure lists the free slots of `first` before those of `second`.
///
/// Like `DataTensor::contract`, the result is sparse only for sparse--sparse
/// input and dense otherwise.
fn grouped_atom_single_contract<I>(
    first: &DataTensor<Atom, I>,
    second: &DataTensor<Atom, I>,
    final_structure: I,
    axes: ContractedAxes,
) -> Result<DataTensor<Atom, I>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    match (first, second) {
        (DataTensor::Sparse(first), DataTensor::Sparse(second)) => {
            grouped_sparse_atom_single_contract(
                first,
                second,
                final_structure,
                axes.first,
                axes.second,
            )
            .map(DataTensor::Sparse)
        }
        _ => grouped_dense_atom_single_contract(first, second, final_structure, axes)
            .map(DataTensor::Dense),
    }
}

// Finishing grouped Atom contractions has remained slower with Rayon in
// the measured sparse workload range. Adaptive mode therefore stays serial until
// a reproducible crossover is found; explicit Parallel still exercises the path.
const GROUPED_ATOM_SUM_AUTO_PARALLEL: bool = false;

fn grouped_sparse_atom_single_contract<I>(
    left: &SparseTensor<Atom, I>,
    right: &SparseTensor<Atom, I>,
    final_structure: I,
    left_axis: SlotIndex,
    right_axis: SlotIndex,
) -> Result<SparseTensor<Atom, I>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    let metric = left.external_structure()[left_axis.0].rep().negative()?;
    let mut grouped = Vec::<(FlatIndex, Vec<Atom>)>::new();
    let mut result_index = 0usize;

    let self_iter = left.fiber_class(left_axis.into()).iter();
    let mut other_iter = right.fiber_class(right_axis.into()).iter();

    for mut fiber_a in self_iter {
        for mut fiber_b in other_iter.by_ref() {
            let mut items = fiber_a
                .next()
                .map(|(a, skip, _)| (a, skip))
                .zip(fiber_b.next().map(|(b, skip, _)| (b, skip)));
            let mut terms = Vec::new();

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
                    let mut product = a.mul_fallible(b).unwrap();
                    if metric[skip_a] {
                        product = -product;
                    }
                    terms.push(product);
                    let b = fiber_b
                        .by_ref()
                        .next()
                        .map(|(b, skip, _)| (b, skip + skip_b + 1));
                    let a = fiber_a
                        .by_ref()
                        .next()
                        .map(|(a, skip, _)| (a, skip + skip_a + 1));
                    items = a.zip(b);
                }
            }

            if !terms.is_empty() {
                grouped.push((result_index.into(), terms));
            }
            result_index += 1;
            fiber_a.reset();
        }
        other_iter.reset();
    }

    let finish_group = |(index, terms)| {
        let value = grouped_atom_sum(terms);
        (!value.as_view().is_zero()).then_some((index, value))
    };
    let elements = if SymbolicParallelism::rayon_enabled_for(|| GROUPED_ATOM_SUM_AUTO_PARALLEL) {
        grouped.into_par_iter().filter_map(finish_group).collect()
    } else {
        grouped.into_iter().filter_map(finish_group).collect()
    };

    Ok(SparseTensor {
        zero: Atom::Zero,
        elements,
        structure: final_structure,
    })
}

/// Reports whether an atom is exact ordinary rational zero (`Natural(0, _, 0, _)`),
/// excluding finite-field zeros, floats, and rational-polynomial zeros.
fn is_ordinary_exact_zero(atom: &Atom) -> bool {
    matches!(
        atom.as_view(),
        AtomView::Num(num)
            if matches!(num.get_coeff_view(), CoefficientView::Natural(0, _, 0, _))
    )
}

/// Reports whether an atom's top-level numeric coefficient (if any) belongs to
/// the ordinary exact rational domain (`Natural` or `Large`), so multiplying it
/// by [`is_ordinary_exact_zero`] is guaranteed to produce exact zero rather
/// than `Indeterminate`, a finite-field value, or a float.
fn has_ordinary_rational_coeff(atom: AtomView<'_>) -> bool {
    let coeff = match atom {
        AtomView::Num(num) => num.get_coeff_view(),
        AtomView::Mul(mul) => match mul.get_coefficient() {
            Some(AtomView::Num(num)) => num.get_coeff_view(),
            _ => return true,
        },
        _ => return true,
    };
    matches!(
        coeff,
        CoefficientView::Natural(..) | CoefficientView::Large(..)
    )
}

/// Reports whether a summand can safely participate in batched `Atom::sum`
/// accumulation without changing mixed-domain cancellation order (for example,
/// `[1, -1, FF(4)]`, where sequential `+=` cancels `1 + (-1) = 0` before adding
/// `FF(4)` while `Atom::sum` merges all three numeric coefficients together).
fn is_safe_for_grouped_sum(atom: &Atom) -> bool {
    match atom.as_view() {
        AtomView::Add(add) => add.iter().all(has_ordinary_rational_coeff),
        view => has_ordinary_rational_coeff(view),
    }
}

/// Computes the checked product of concrete dimensions, returning zero without
/// spurious overflow when any dimension is zero.
fn checked_dim_product<I>(dims: I) -> Result<usize, ContractionError>
where
    I: IntoIterator<Item = Dimension>,
{
    let mut product = Some(1usize);
    let mut has_zero = false;
    for dim in dims {
        let dim = usize::try_from(dim)?;
        if dim == 0 {
            has_zero = true;
        } else if !has_zero {
            product = product.and_then(|acc| acc.checked_mul(dim));
        }
    }
    if has_zero {
        Ok(0)
    } else {
        product.ok_or_else(|| eyre!("tensor dimension product overflows usize").into())
    }
}

/// Counts fibers along `axis` (the product of all free dimensions).
fn checked_free_fiber_count<S: TensorStructure>(
    structure: &S,
    axis: SlotIndex,
) -> Result<usize, ContractionError> {
    checked_dim_product(
        structure
            .external_dims_iter()
            .enumerate()
            .filter_map(|(slot, dim)| (slot != axis.0).then_some(dim)),
    )
}

/// Row-major addressing of the fibers along one contracted slot.
///
/// Fibers are numbered by the flat order of their free coordinates, which is
/// the order in which `fiber_class(axis).iter()` visits them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct AxisFibers {
    /// Dimension of the contracted slot (always non-zero when constructed).
    dim: usize,
    /// Flat-index stride of the contracted slot (always non-zero when constructed).
    stride: usize,
    /// Product `stride * dim`, used for row-major fiber decomposition.
    block: usize,
    /// Number of fibers, i.e. the product of all free dimensions.
    count: usize,
}

/// Position of a flat index relative to [`AxisFibers`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct FiberCoordinate {
    fiber: usize,
    position: usize,
}

impl AxisFibers {
    fn new<S: TensorStructure>(
        structure: &S,
        axis: SlotIndex,
        dim: usize,
        count: usize,
    ) -> Result<Self, ContractionError> {
        let stride = checked_dim_product(structure.external_dims_iter().skip(axis.0 + 1))?;
        if dim == 0 || stride == 0 {
            return Err(eyre!(
                "internal error (bug): non-empty grouped contraction had zero contracted dim or stride"
            )
            .into());
        }
        let block = stride
            .checked_mul(dim)
            .ok_or_else(|| eyre!("axis stride block overflows usize"))?;
        Ok(AxisFibers {
            dim,
            stride,
            block,
            count,
        })
    }

    fn flat_index(self, fiber: usize, position: usize) -> usize {
        (fiber / self.stride) * self.block + fiber % self.stride + position * self.stride
    }

    fn locate(self, flat: usize) -> FiberCoordinate {
        FiberCoordinate {
            fiber: (flat / self.block) * self.stride + flat % self.stride,
            position: (flat / self.stride) % self.dim,
        }
    }
}

/// A stored sparse component addressed by its contracted-slot position.
#[derive(Clone, Copy, Debug)]
struct SparseFiberEntry<'a> {
    fiber: usize,
    position: usize,
    value: &'a Atom,
}

/// Stored components of a sparse operand grouped by fiber, so mixed
/// contractions visit only stored entries instead of every coordinate.
///
/// Explicitly stored zeros are preserved so products with infinities or
/// indeterminate values match generic sparse iteration semantics.
#[derive(Clone, Debug)]
struct SparseFibers<'a> {
    entries: Vec<SparseFiberEntry<'a>>,
    /// `entries[offsets[f]..offsets[f + 1]]` belong to fiber `f`.
    offsets: Vec<usize>,
}

impl<'a> SparseFibers<'a> {
    fn try_new<I>(
        tensor: &'a SparseTensor<Atom, I>,
        fibers: AxisFibers,
    ) -> Result<Self, ContractionError> {
        let total_size = fibers
            .count
            .checked_mul(fibers.dim)
            .ok_or_else(|| eyre!("sparse operand size overflows usize"))?;
        let mut entries = Vec::with_capacity(tensor.elements.len());
        for (flat, value) in &tensor.elements {
            let flat_index = usize::from(*flat);
            if flat_index >= total_size {
                return Err(eyre!(
                    "sparse flat index {flat_index} out of bounds for operand size {total_size}"
                )
                .into());
            }
            let FiberCoordinate { fiber, position } = fibers.locate(flat_index);
            if fiber >= fibers.count {
                return Err(eyre!(
                    "sparse fiber index {fiber} out of bounds for fiber count {}",
                    fibers.count
                )
                .into());
            }
            entries.push(SparseFiberEntry {
                fiber,
                position,
                value,
            });
        }
        entries.sort_unstable_by_key(|entry| (entry.fiber, entry.position));

        let mut offsets = vec![0; fibers.count + 1];
        for entry in &entries {
            offsets[entry.fiber + 1] += 1;
        }
        for fiber in 0..fibers.count {
            offsets[fiber + 1] += offsets[fiber];
        }
        Ok(SparseFibers { entries, offsets })
    }

    fn fiber(&self, fiber: usize) -> &[SparseFiberEntry<'a>] {
        &self.entries[self.offsets[fiber]..self.offsets[fiber + 1]]
    }
}

/// Storage pairs handled by [`GroupedSingleContraction`]; sparse--sparse
/// input keeps its dedicated sparse kernel.
#[derive(Clone, Debug)]
enum MixedFiberOperands<'a> {
    DenseDense {
        first: &'a [Atom],
        second: &'a [Atom],
    },
    DenseSparse {
        first: &'a [Atom],
        second: SparseFibers<'a>,
    },
    SparseDense {
        first: SparseFibers<'a>,
        second: &'a [Atom],
    },
}

/// Grouped single-slot contraction producing one dense component at a time.
#[derive(Clone, Debug)]
struct GroupedSingleContraction<'a> {
    operands: MixedFiberOperands<'a>,
    first: AxisFibers,
    second: AxisFibers,
    /// Contraction signs, taken from the first operand's contracted slot as in
    /// the generic dense kernels.
    metric: Vec<bool>,
}

impl GroupedSingleContraction<'_> {
    fn output_len(&self) -> usize {
        self.first.count * self.second.count
    }

    /// Computes the component at `output` (first-operand fiber major), using
    /// `terms` as reusable scratch storage.
    fn component(&self, output: usize, terms: &mut Vec<Atom>) -> Atom {
        let first_fiber = output / self.second.count;
        let second_fiber = output % self.second.count;
        let mut sequential = false;
        let mut push = |a: &Atom, b: &Atom, position: usize| {
            if (is_ordinary_exact_zero(a) && has_ordinary_rational_coeff(b.as_view()))
                || (is_ordinary_exact_zero(b) && has_ordinary_rational_coeff(a.as_view()))
            {
                return;
            }
            let product = a * b;
            if is_ordinary_exact_zero(&product) {
                return;
            }
            let signed = if self.metric[position] {
                -product
            } else {
                product
            };
            if !is_safe_for_grouped_sum(&signed) {
                sequential = true;
            }
            terms.push(signed);
        };

        match &self.operands {
            MixedFiberOperands::DenseDense { first, second } => {
                for position in 0..self.first.dim {
                    push(
                        &first[self.first.flat_index(first_fiber, position)],
                        &second[self.second.flat_index(second_fiber, position)],
                        position,
                    );
                }
            }
            MixedFiberOperands::DenseSparse { first, second } => {
                for entry in second.fiber(second_fiber) {
                    push(
                        &first[self.first.flat_index(first_fiber, entry.position)],
                        entry.value,
                        entry.position,
                    );
                }
            }
            MixedFiberOperands::SparseDense { first, second } => {
                for entry in first.fiber(first_fiber) {
                    push(
                        entry.value,
                        &second[self.second.flat_index(second_fiber, entry.position)],
                        entry.position,
                    );
                }
            }
        }
        if sequential {
            let mut sum = Atom::Zero;
            for term in terms.drain(..) {
                sum += term;
            }
            sum
        } else {
            take_grouped_atom_sum(terms)
        }
    }
}

/// Dense-result counterpart of [`grouped_sparse_atom_single_contract`].
///
/// Each output component is reduced as soon as its terms are collected, so
/// only one component's products are alive per worker.
fn grouped_dense_atom_single_contract<I>(
    first: &DataTensor<Atom, I>,
    second: &DataTensor<Atom, I>,
    final_structure: I,
    axes: ContractedAxes,
) -> Result<DenseTensor<Atom, I>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    let structure_size = checked_dim_product(final_structure.external_dims_iter())?;
    let first_count = checked_free_fiber_count(first.structure(), axes.first)?;
    let second_count = checked_free_fiber_count(second.structure(), axes.second)?;
    let output_len = if first_count == 0 || second_count == 0 {
        0
    } else {
        first_count
            .checked_mul(second_count)
            .ok_or_else(|| eyre!("grouped single contraction output size overflows usize"))?
    };
    if output_len != structure_size {
        return Err(eyre!(
            "internal error (bug): grouped single contraction produced {output_len} components \
             for a structure of size {structure_size}"
        )
        .into());
    }
    let first_dim = usize::try_from(
        first
            .structure()
            .external_dims_iter()
            .nth(axes.first.0)
            .ok_or_else(|| eyre!("first contraction axis out of bounds"))?,
    )?;
    if structure_size == 0 {
        return Ok(DenseTensor {
            data: Vec::new(),
            structure: final_structure,
        });
    }
    let max_elements = (isize::MAX as usize) / mem::size_of::<Atom>();
    if structure_size > max_elements {
        return Err(eyre!(
            "grouped single contraction output size {structure_size} exceeds allocation limit"
        )
        .into());
    }
    if first_dim == 0 {
        return Ok(DenseTensor {
            data: vec![Atom::Zero; structure_size],
            structure: final_structure,
        });
    }

    let metric = first
        .structure()
        .get_rep(axes.first)
        .ok_or_else(|| eyre!("first contraction axis out of bounds"))?
        .negative()?;
    if metric.len() != first_dim {
        return Err(eyre!(
            "internal error (bug): contracted metric length {} did not match dimension {first_dim}",
            metric.len()
        )
        .into());
    }

    let first_fibers = AxisFibers::new(first.structure(), axes.first, first_dim, first_count)?;
    let second_fibers = AxisFibers::new(second.structure(), axes.second, first_dim, second_count)?;

    let operands = match (first, second) {
        (DataTensor::Dense(first), DataTensor::Dense(second)) => MixedFiberOperands::DenseDense {
            first: &first.data,
            second: &second.data,
        },
        (DataTensor::Dense(first), DataTensor::Sparse(second)) => MixedFiberOperands::DenseSparse {
            first: &first.data,
            second: SparseFibers::try_new(second, second_fibers)?,
        },
        (DataTensor::Sparse(first), DataTensor::Dense(second)) => MixedFiberOperands::SparseDense {
            first: SparseFibers::try_new(first, first_fibers)?,
            second: &second.data,
        },
        (DataTensor::Sparse(_), DataTensor::Sparse(_)) => {
            return Err(eyre!(
                "internal error (bug): sparse--sparse input reached the dense grouped kernel"
            )
            .into());
        }
    };
    let contraction = GroupedSingleContraction {
        operands,
        first: first_fibers,
        second: second_fibers,
        metric,
    };

    let output_len = contraction.output_len();

    let data = if SymbolicParallelism::rayon_enabled_for(|| GROUPED_ATOM_SUM_AUTO_PARALLEL) {
        (0..output_len)
            .into_par_iter()
            .map_init(Vec::new, |terms, output| {
                contraction.component(output, terms)
            })
            .collect()
    } else {
        let mut terms = Vec::new();
        (0..output_len)
            .map(|output| contraction.component(output, &mut terms))
            .collect()
    };

    Ok(DenseTensor {
        data,
        structure: final_structure,
    })
}

fn grouped_atom_multi_contract<I>(
    left: &DataTensor<Atom, I>,
    right: &DataTensor<Atom, I>,
    final_structure: I,
) -> Result<DataTensor<Atom, I>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    let (permutation, self_matches, other_matches) =
        multicontract::matched_left_fibers(left.structure(), right.structure()).unwrap();
    let mut grouped = Vec::<(FlatIndex, Vec<Atom>)>::new();
    let mut result_index = 0usize;

    let self_iter = left
        .fiber_class(self_matches.as_slice().into())
        .iter_perm_metric(permutation);
    let mut other_iter = right.fiber_class(other_matches.as_slice().into()).iter();

    for mut fiber_a in self_iter {
        for mut fiber_b in other_iter.by_ref() {
            // Batch each component sum without expanding its factorized products.
            let terms = fiber_a
                .iter
                .by_ref()
                .zip(fiber_b.iter.by_ref())
                .filter_map(|(left_index, right_index)| {
                    let a = left.get_ref_linear(left_index.item)?;
                    let b = right.get_ref_linear(right_index)?;
                    if a.is_zero() || b.is_zero() {
                        return None;
                    }
                    let product = a.mul_fallible(b).unwrap();
                    Some(if left_index.neg { -product } else { product })
                })
                .collect::<Vec<_>>();

            if !terms.is_empty() {
                grouped.push((result_index.into(), terms));
            }
            result_index += 1;
            fiber_a.reset();
        }
        other_iter.reset();
    }

    let finish_group = |(index, terms)| {
        let value = grouped_atom_sum(terms);
        (!value.as_view().is_zero()).then_some((index, value))
    };
    let elements = if SymbolicParallelism::rayon_enabled_for(|| GROUPED_ATOM_SUM_AUTO_PARALLEL) {
        grouped.into_par_iter().filter_map(finish_group).collect()
    } else {
        grouped.into_iter().filter_map(finish_group).collect()
    };

    let result = SparseTensor {
        zero: Atom::Zero,
        elements,
        structure: final_structure,
    };
    Ok(match (left, right) {
        (DataTensor::Sparse(_), DataTensor::Sparse(_)) => DataTensor::Sparse(result),
        _ => DataTensor::Dense(result.to_dense()),
    })
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;
    use std::fs;
    use std::time::Instant;

    use symbolica::atom::{Atom, AtomCore, AtomView};
    use symbolica::coefficient::Coefficient;
    use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
    use symbolica::{function, parse, symbol};

    use crate::contraction::{Contract, ContractionError};
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation;
    use crate::structure::representation::{
        Euclidean, LibraryRep, LibrarySlot, Lorentz, Minkowski, REPS, RepName,
    };
    use crate::structure::slot::{DualSlotTo, IsAbstractSlot};
    use crate::structure::{
        Canonicalized, HasStructure, MergeInfo, OrderedStructure, StructureContract,
        TensorStructure,
    };
    use crate::symbolic_parallelism;
    use crate::symbolic_parallelism::SymbolicParallelism;
    use crate::tensors::data::{DataTensor, DenseTensor, SetTensorData, SparseTensor};
    use crate::tensors::parametric::ParamTensor;

    use super::ContractedAxes;

    type TestSlot = LibrarySlot<AbstractIndex>;
    type TestTensor = DataTensor<Atom, OrderedStructure>;

    fn euclidean(dim: usize, label: usize) -> TestSlot {
        Euclidean {}.new_slot(dim, label).to_lib()
    }

    fn minkowski(dim: usize, label: usize) -> TestSlot {
        Minkowski {}.new_slot(dim, label).to_lib()
    }

    fn lorentz(dim: usize, label: usize) -> TestSlot {
        Lorentz {}.new_slot(dim, label).to_lib()
    }

    fn structure(slots: &[TestSlot]) -> OrderedStructure {
        Canonicalized::from_iter(slots.iter().copied()).into_canonical()
    }

    /// Factorised symbolic component that vanishes on a sparse pattern.
    fn symbolic_component(seed: usize, flat: usize) -> Atom {
        if (flat * 7 + seed * 3).is_multiple_of(5) {
            return Atom::Zero;
        }
        let tag = function!(
            symbol!("grouped_single_a"),
            Atom::num(seed as i64),
            Atom::num(flat as i64)
        );
        (parse!("x") + tag) * (parse!("y") + Atom::num((flat % 3) as i64 + 1))
    }

    fn dense_tensor(
        slots: &[TestSlot],
        component: impl Fn(usize) -> Atom,
    ) -> DenseTensor<Atom, OrderedStructure> {
        let structure = structure(slots);
        let data = (0..structure.size().unwrap()).map(component).collect();
        DenseTensor { data, structure }
    }

    /// Dense and sparse storage of the same components; the sparse copy also
    /// keeps an explicitly stored zero next to absent entries.
    fn storage_variants(dense: &DenseTensor<Atom, OrderedStructure>) -> [TestTensor; 2] {
        let mut sparse = dense.to_sparse();
        if let Some(flat) = dense.data.iter().position(|value| *value == Atom::Zero) {
            sparse.set_flat(flat.into(), Atom::Zero).unwrap();
        }
        [DataTensor::Dense(dense.clone()), DataTensor::Sparse(sparse)]
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
    enum AxisPlacement {
        Only,
        Leading,
        Middle,
        Trailing,
    }

    impl AxisPlacement {
        fn of(axis: usize, order: usize) -> Self {
            match axis {
                _ if order == 1 => AxisPlacement::Only,
                0 => AxisPlacement::Leading,
                axis if axis + 1 == order => AxisPlacement::Trailing,
                _ => AxisPlacement::Middle,
            }
        }
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
    enum MergeOrder {
        FirstBeforeSecond,
        SecondBeforeFirst,
    }

    /// Merge layout of one ordered operand pair.
    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
    struct ContractionShape {
        order: MergeOrder,
        left: AxisPlacement,
        right: AxisPlacement,
    }

    fn contraction_shape(left: &TestTensor, right: &TestTensor) -> ContractionShape {
        let (_, pos_left, pos_right, merge_info) =
            left.structure().merge(right.structure()).unwrap();
        let order = match merge_info {
            MergeInfo::FirstBeforeSecond => MergeOrder::FirstBeforeSecond,
            MergeInfo::SecondBeforeFirst => MergeOrder::SecondBeforeFirst,
            MergeInfo::Interleaved(_) => panic!("test operands must not interleave"),
        };
        let axes = ContractedAxes::single(&pos_left, &pos_right);
        ContractionShape {
            order,
            left: AxisPlacement::of(axes.first.0, left.order()),
            right: AxisPlacement::of(axes.second.0, right.order()),
        }
    }

    /// Requires the grouped kernel, and `ParamTensor::contract`, to reproduce
    /// the generic `DataTensor::contract` exactly (storage kind, structure and
    /// every component) for all storage pairs in both operand orders.
    fn assert_matches_generic(
        left: &DenseTensor<Atom, OrderedStructure>,
        right: &DenseTensor<Atom, OrderedStructure>,
    ) -> HashSet<ContractionShape> {
        let mut shapes = HashSet::new();
        for left in &storage_variants(left) {
            for right in &storage_variants(right) {
                for (left, right) in [(left, right), (right, left)] {
                    shapes.insert(contraction_shape(left, right));
                    let reference = left.contract(right).unwrap();
                    let grouped = super::grouped_atom_contract(left, right)
                        .unwrap()
                        .expect("single-slot contraction uses the grouped kernel");
                    assert_eq!(grouped, reference, "left {left:?}\nright {right:?}");
                    let param = ParamTensor::composite(left.clone())
                        .contract(&ParamTensor::composite(right.clone()))
                        .unwrap();
                    assert_eq!(param.tensor, reference);
                }
            }
        }
        shapes
    }

    fn single_contraction_cases() -> Vec<[Vec<TestSlot>; 2]> {
        vec![
            // Euclidean slot in the middle of the left operand, distinct dims.
            [
                vec![euclidean(2, 0), euclidean(3, 5), euclidean(4, 9)],
                vec![euclidean(3, 5), euclidean(5, 20)],
            ],
            // Minkowski slot trailing in both operands.
            [
                vec![euclidean(2, 0), euclidean(3, 1), minkowski(4, 5)],
                vec![euclidean(3, 9), minkowski(4, 5)],
            ],
            // Minkowski slot trailing on the left and in the middle on the right.
            [
                vec![euclidean(2, 0), minkowski(4, 5)],
                vec![euclidean(3, 9), minkowski(4, 5), lorentz(2, 7)],
            ],
            // Minkowski slot in the middle on the left and leading on the right.
            [
                vec![euclidean(2, 0), minkowski(4, 5), lorentz(2, 6)],
                vec![minkowski(4, 5), lorentz(3, 8)],
            ],
            // Minkowski slot leading in both operands.
            [
                vec![minkowski(4, 5), lorentz(2, 6)],
                vec![minkowski(4, 5), lorentz(3, 8)],
            ],
            // Contracted Lorentz dual pair (contravariant × covariant).
            [
                vec![euclidean(2, 0), lorentz(4, 5)],
                vec![lorentz(4, 5).dual(), euclidean(3, 9)],
            ],
            // Higher-rank contraction (rank 4 × rank 3 -> rank 5).
            [
                vec![
                    euclidean(2, 0),
                    euclidean(2, 1),
                    minkowski(4, 5),
                    euclidean(2, 2),
                ],
                vec![euclidean(2, 8), minkowski(4, 5), euclidean(2, 9)],
            ],
            // Vector times matrix.
            [vec![minkowski(4, 5)], vec![minkowski(4, 5), lorentz(3, 8)]],
            // Rank-zero results.
            [vec![minkowski(4, 5)], vec![minkowski(4, 5)]],
            [vec![euclidean(3, 5)], vec![euclidean(3, 5)]],
        ]
    }

    fn assert_all_cases_match_generic() {
        let mut shapes = HashSet::new();
        for (case, [left, right]) in single_contraction_cases().into_iter().enumerate() {
            let left = dense_tensor(&left, |flat| symbolic_component(2 * case, flat));
            let right = dense_tensor(&right, |flat| symbolic_component(2 * case + 1, flat));
            shapes.extend(assert_matches_generic(&left, &right));
        }

        for order in [MergeOrder::FirstBeforeSecond, MergeOrder::SecondBeforeFirst] {
            for placement in [
                AxisPlacement::Only,
                AxisPlacement::Leading,
                AxisPlacement::Middle,
                AxisPlacement::Trailing,
            ] {
                assert!(
                    shapes.iter().any(|shape| shape.order == order
                        && (shape.left == placement || shape.right == placement)),
                    "missing {order:?} with a {placement:?} axis in {shapes:?}"
                );
            }
        }
    }

    #[test]
    fn grouped_single_contraction_matches_generic_for_every_storage_pair() {
        assert_all_cases_match_generic();
    }

    #[test]
    fn grouped_single_contraction_matches_generic_with_explicit_parallelism() {
        let _parallel = symbolic_parallelism::scoped_symbolica_rayon_setting_for_test(
            SymbolicParallelism::Parallel,
            || true,
        );
        assert_all_cases_match_generic();
    }

    /// Components cancel exactly to `Atom::Zero` through the Minkowski signs,
    /// leaving a single surviving component.
    #[test]
    fn grouped_single_contraction_cancels_exactly() {
        let t = |i: usize| parse!("t") + Atom::num(i as i64 + 1);
        let s = |j: usize| function!(symbol!("grouped_single_s"), Atom::num(j as i64));
        // left[i, mu] and right[mu, j] in row-major order with dim(mu) = 4.
        let left = dense_tensor(&[euclidean(2, 0), minkowski(4, 5)], |flat| {
            let (i, mu) = (flat / 4, flat % 4);
            match mu {
                0 | 1 => t(i),
                2 if i == 1 => parse!("u"),
                _ => Atom::Zero,
            }
        });
        let right = dense_tensor(&[euclidean(3, 9), minkowski(4, 5)], |flat| {
            let (j, mu) = (flat / 4, flat % 4);
            match mu {
                0 | 1 => s(j),
                2 if j == 2 => parse!("w"),
                _ => Atom::Zero,
            }
        });
        assert_matches_generic(&left, &right);

        let contracted =
            super::grouped_atom_contract(&DataTensor::Dense(left), &DataTensor::Dense(right))
                .unwrap()
                .unwrap();
        let mut expected = vec![Atom::Zero; 6];
        expected[5] = -(parse!("u") * parse!("w"));
        assert_eq!(contracted.to_bare_dense().data, expected);
    }

    fn custom_metric_sign(index: usize) -> bool {
        index == 1 || index == 3
    }

    /// A metric whose negative components are separated by gaps. Sparse
    /// fibers holding only components 1 and 3 check that signs follow the
    /// absolute contracted position. The reference is computed independently:
    /// the generic dense--sparse kernels index the metric by `k + skip`, where
    /// `skip` counts only the entries skipped since the previous stored one,
    /// so they disagree here, unlike the generic dense--dense and
    /// sparse--sparse kernels.
    #[test]
    fn grouped_single_contraction_follows_custom_metric_positions() {
        representation::initialize();
        let metric: LibraryRep = REPS
            .write()
            .unwrap()
            .new_inline_metric("grouped_single_custom::metric", custom_metric_sign)
            .unwrap();
        let metric_slot = |label: usize| -> TestSlot { metric.new_slot(5, label) };
        let left = dense_tensor(&[euclidean(2, 0), metric_slot(5)], |flat| {
            let (i, mu) = (flat / 5, flat % 5);
            if mu % 2 == 1 {
                parse!("p") + Atom::num((i * 5 + mu) as i64)
            } else {
                Atom::Zero
            }
        });
        let right = dense_tensor(&[euclidean(3, 9), metric_slot(5)], |flat| {
            let (j, mu) = (flat / 5, flat % 5);
            function!(symbol!("grouped_single_q"), Atom::num((j * 5 + mu) as i64))
        });

        let expected = (0..2)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| {
                [1, 3].into_iter().fold(Atom::Zero, |sum, mu| {
                    let product = left.data[i * 5 + mu].clone() * &right.data[j * 5 + mu];
                    if custom_metric_sign(mu) {
                        sum - product
                    } else {
                        sum + product
                    }
                })
            })
            .collect::<Vec<_>>();

        for left in &storage_variants(&left) {
            for right in &storage_variants(&right) {
                for (left, right) in [(left, right), (right, left)] {
                    // The merged structure lists i before j for both operand orders.
                    let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                    assert_eq!(grouped.to_bare_dense().data, expected);
                }
            }
        }
    }

    /// Sparse operands with a non-zero default fall back to the generic path.
    #[test]
    fn grouped_single_contraction_defers_nonzero_sparse_defaults() {
        let left = dense_tensor(&[euclidean(2, 0), euclidean(3, 5)], |flat| {
            symbolic_component(1, flat)
        });
        let mut right =
            SparseTensor::empty(structure(&[euclidean(3, 5), euclidean(4, 9)]), parse!("z"));
        right.set_flat(4.into(), parse!("v")).unwrap();
        let left = DataTensor::Dense(left);
        let right = DataTensor::Sparse(right);

        for (left, right) in [(&left, &right), (&right, &left)] {
            assert!(super::grouped_atom_contract(left, right).unwrap().is_none());
            let param = ParamTensor::composite(left.clone())
                .contract(&ParamTensor::composite(right.clone()))
                .unwrap();
            assert_eq!(param.tensor, left.contract(right).unwrap());
        }
    }

    /// Explicitly stored zeros (dense or sparse) must preserve Symbolica's
    /// `0 * infinity = Indeterminate`, `0 * Indeterminate = Indeterminate`,
    /// and mixed-domain `0 * FiniteField = Indeterminate`, while implicit
    /// (absent) sparse zeros follow generic sparse iteration.
    #[test]
    fn grouped_single_contraction_preserves_exceptional_zero_products() {
        let inf = Atom::num(Coefficient::complex_infinity());
        let pos_inf = Atom::num(Coefficient::positive_infinity());
        let indet = Atom::num(Coefficient::indeterminate());
        let scaled_inf = pos_inf.clone() * parse!("x");
        assert!(matches!(scaled_inf.as_view(), AtomView::Mul(_)));

        let field = Zp64::new(5);
        let elem = field.to_element(2);
        let ff_two = Atom::num(Coefficient::from_finite_field(field, elem));
        let scaled_ff = ff_two.clone() * parse!("x");
        assert!(matches!(scaled_ff.as_view(), AtomView::Mul(_)));

        let slot = vec![euclidean(3, 5)];
        let with_zero = DenseTensor {
            data: vec![Atom::Zero, Atom::num(1), Atom::num(1)],
            structure: structure(&slot),
        };
        for exceptional in [
            inf.clone(),
            pos_inf,
            scaled_inf,
            indet.clone(),
            ff_two.clone(),
            scaled_ff.clone(),
        ] {
            let other = DenseTensor {
                data: vec![exceptional, Atom::num(2), Atom::num(3)],
                structure: structure(&slot),
            };
            let dense_zero = DataTensor::Dense(with_zero.clone());
            let dense_exc = DataTensor::Dense(other.clone());
            for (left, right) in [(&dense_zero, &dense_exc), (&dense_exc, &dense_zero)] {
                let reference = left.contract(right).unwrap();
                let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                assert_eq!(grouped, reference);
                assert_eq!(grouped.to_bare_dense().data, vec![indet.clone()]);
            }
        }

        // Explicitly stored sparse zero paired with dense infinity or finite field -> Indeterminate.
        let mut explicit_zero_sparse = SparseTensor::empty(structure(&slot), Atom::Zero);
        explicit_zero_sparse.set_flat(0.into(), Atom::Zero).unwrap();
        explicit_zero_sparse
            .set_flat(1.into(), Atom::num(1))
            .unwrap();
        explicit_zero_sparse
            .set_flat(2.into(), Atom::num(1))
            .unwrap();
        let explicit_sparse = DataTensor::Sparse(explicit_zero_sparse);
        for special in [inf.clone(), ff_two.clone(), scaled_ff] {
            let dense_special = DataTensor::Dense(DenseTensor {
                data: vec![special, Atom::num(2), Atom::num(3)],
                structure: structure(&slot),
            });
            for (left, right) in [
                (&explicit_sparse, &dense_special),
                (&dense_special, &explicit_sparse),
            ] {
                let reference = left.contract(right).unwrap();
                let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                assert_eq!(grouped, reference);
                assert_eq!(grouped.to_bare_dense().data, vec![indet.clone()]);
            }
        }

        // Mixed-domain accumulation order: [1, -1, FF(2)] · [1, 1, FF(2)] cancels
        // 1 + (-1) = 0 sequentially before adding FF(4), avoiding Indeterminate.
        let ff_four = ff_two.clone() * &ff_two;
        let cancel_left = DenseTensor {
            data: vec![Atom::num(1), Atom::num(-1), ff_two.clone()],
            structure: structure(&slot),
        };
        let cancel_right = DenseTensor {
            data: vec![Atom::num(1), Atom::num(1), ff_two.clone()],
            structure: structure(&slot),
        };
        for left in &storage_variants(&cancel_left) {
            for right in &storage_variants(&cancel_right) {
                if matches!(
                    (left, right),
                    (DataTensor::Sparse(_), DataTensor::Sparse(_))
                ) {
                    continue;
                }
                for (left, right) in [(left, right), (right, left)] {
                    let reference = left.contract(right).unwrap();
                    let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                    assert_eq!(grouped, reference);
                    assert_eq!(grouped.to_bare_dense().data, vec![ff_four.clone()]);
                }
            }
        }

        // Also cover a finite-field summand nested inside an Add: [1, -1, x + FF(2)] · [1, 1, 1].
        let add_ff = parse!("x") + &ff_two;
        let add_left = DenseTensor {
            data: vec![Atom::num(1), Atom::num(-1), add_ff.clone()],
            structure: structure(&slot),
        };
        let ones = DenseTensor {
            data: vec![Atom::num(1), Atom::num(1), Atom::num(1)],
            structure: structure(&slot),
        };
        for left in &storage_variants(&add_left) {
            for right in &storage_variants(&ones) {
                if matches!(
                    (left, right),
                    (DataTensor::Sparse(_), DataTensor::Sparse(_))
                ) {
                    continue;
                }
                for (left, right) in [(left, right), (right, left)] {
                    let reference = left.contract(right).unwrap();
                    let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                    assert_eq!(grouped, reference);
                    assert_eq!(grouped.to_bare_dense().data, vec![add_ff.clone()]);
                }
            }
        }

        // Implicit (absent) sparse zero skips position 0 -> 1*2 + 1*3 = 5.
        let dense_inf = DataTensor::Dense(DenseTensor {
            data: vec![inf, Atom::num(2), Atom::num(3)],
            structure: structure(&slot),
        });
        let implicit_sparse = DataTensor::Sparse(with_zero.to_sparse());
        for (left, right) in [
            (&implicit_sparse, &dense_inf),
            (&dense_inf, &implicit_sparse),
        ] {
            let reference = left.contract(right).unwrap();
            let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
            assert_eq!(grouped, reference);
            assert_eq!(grouped.to_bare_dense().data, vec![Atom::num(5)]);
        }
    }

    /// Zero-sized output dimensions must return an empty dense tensor before
    /// allocating sparse fiber offsets or metric buffers, zero contracted
    /// dimensions must be rejected like the generic contraction, completely
    /// empty sparse operands must match generic, and malformed sparse indices
    /// must return an error.
    #[test]
    fn grouped_single_contraction_handles_zero_dimensions_and_empty_sparse() {
        // Dense [0, 2] contracted with empty sparse [2, 2^62] has zero output
        // components and must not attempt a 2^62-entry offsets allocation.
        let zero_free_dense = DataTensor::Dense(DenseTensor {
            data: Vec::new(),
            structure: structure(&[euclidean(0, 0), euclidean(2, 5)]),
        });
        let huge_empty_sparse = DataTensor::Sparse(SparseTensor::empty(
            structure(&[euclidean(2, 5), euclidean(1usize << 62, 9)]),
            Atom::Zero,
        ));
        for (left, right) in [
            (&zero_free_dense, &huge_empty_sparse),
            (&huge_empty_sparse, &zero_free_dense),
        ] {
            let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
            let DataTensor::Dense(dense) = grouped else {
                panic!("dense--sparse contraction must return dense storage");
            };
            assert!(dense.data.is_empty());
        }

        // Dense [0, 2^62] contracted with empty sparse [2^62, 1] has zero
        // output components and must not materialize a 2^62-entry metric.
        let huge_contracted_dense = DataTensor::Dense(DenseTensor {
            data: Vec::new(),
            structure: structure(&[euclidean(0, 0), euclidean(1usize << 62, 5)]),
        });
        let huge_contracted_sparse = DataTensor::Sparse(SparseTensor::empty(
            structure(&[euclidean(1usize << 62, 5), euclidean(1, 9)]),
            Atom::Zero,
        ));
        for (left, right) in [
            (&huge_contracted_dense, &huge_contracted_sparse),
            (&huge_contracted_sparse, &huge_contracted_dense),
        ] {
            let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
            let DataTensor::Dense(dense) = grouped else {
                panic!("dense--sparse contraction must return dense storage");
            };
            assert!(dense.data.is_empty());
        }

        // A zero contracted dimension [2, 0] × [0, 3] has no coordinate to sum
        // over, which the generic contraction rejects (`check_matched_slots`).
        let zero_contract_left = DenseTensor {
            data: Vec::new(),
            structure: structure(&[euclidean(2, 0), euclidean(0, 5)]),
        };
        let zero_contract_right = DenseTensor {
            data: Vec::new(),
            structure: structure(&[euclidean(0, 5), euclidean(3, 9)]),
        };
        let left_variants = [
            DataTensor::Dense(zero_contract_left.clone()),
            DataTensor::Sparse(SparseTensor::empty(
                zero_contract_left.structure.clone(),
                Atom::Zero,
            )),
        ];
        let right_variants = [
            DataTensor::Dense(zero_contract_right.clone()),
            DataTensor::Sparse(SparseTensor::empty(
                zero_contract_right.structure.clone(),
                Atom::Zero,
            )),
        ];
        for left in &left_variants {
            for right in &right_variants {
                if matches!(
                    (left, right),
                    (DataTensor::Sparse(_), DataTensor::Sparse(_))
                ) {
                    continue;
                }
                for (left, right) in [(left, right), (right, left)] {
                    assert!(matches!(
                        left.contract(right),
                        Err(ContractionError::NoComponents)
                    ));
                    assert!(matches!(
                        super::grouped_atom_contract(left, right),
                        Err(ContractionError::NoComponents)
                    ));
                }
            }
        }

        // Completely empty sparse operand against a populated dense operand.
        let dense = DataTensor::Dense(dense_tensor(&[euclidean(2, 0), minkowski(4, 5)], |flat| {
            symbolic_component(7, flat)
        }));
        let empty_sparse = DataTensor::Sparse(SparseTensor::empty(
            structure(&[minkowski(4, 5), euclidean(3, 9)]),
            Atom::Zero,
        ));
        for (left, right) in [(&dense, &empty_sparse), (&empty_sparse, &dense)] {
            let reference = left.contract(right).unwrap();
            let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
            assert_eq!(grouped, reference);
            assert_eq!(grouped.to_bare_dense().data, vec![Atom::Zero; 6]);
        }

        // Malformed out-of-range flat key in sparse storage returns an error.
        let mut malformed =
            SparseTensor::empty(structure(&[minkowski(4, 5), euclidean(3, 9)]), Atom::Zero);
        malformed.elements.insert(99.into(), Atom::num(1));
        let malformed = DataTensor::Sparse(malformed);
        assert!(super::grouped_atom_contract(&dense, &malformed).is_err());
        assert!(super::grouped_atom_contract(&malformed, &dense).is_err());
    }

    /// Repeated additive summands plus a compensating factored term flatten
    /// consistently across all grouped storage combinations and vanish upon
    /// expansion (`Atom::sum` flattens top-level sums without expanding
    /// factored products, matching the existing sparse--sparse grouped kernel).
    #[test]
    fn grouped_single_contraction_cancels_repeated_additive_and_factored_terms() {
        let sum_term = parse!("a") + parse!("b");
        let factored_cancel = -(Atom::num(2) * sum_term.clone());
        let left = DenseTensor {
            data: vec![sum_term.clone(), sum_term, factored_cancel],
            structure: structure(&[euclidean(3, 5)]),
        };
        let right = DenseTensor {
            data: vec![Atom::num(1), Atom::num(1), Atom::num(1)],
            structure: structure(&[euclidean(3, 5)]),
        };
        let sparse_ref = super::grouped_atom_contract(
            &DataTensor::Sparse(left.to_sparse()),
            &DataTensor::Sparse(right.to_sparse()),
        )
        .unwrap()
        .unwrap()
        .to_bare_dense()
        .data;
        assert!(sparse_ref[0].expand().is_zero());

        for left in &storage_variants(&left) {
            for right in &storage_variants(&right) {
                for (left, right) in [(left, right), (right, left)] {
                    let grouped = super::grouped_atom_contract(left, right)
                        .unwrap()
                        .unwrap()
                        .to_bare_dense()
                        .data;
                    assert_eq!(grouped, sparse_ref);
                    assert!(grouped[0].expand().is_zero());
                }
            }
        }
    }

    /// Kernel selected by the footprint measurement.
    #[derive(Clone, Copy, Debug)]
    enum FootprintKernel {
        Grouped,
        Generic,
    }

    /// Storage of the second operand in the footprint measurement.
    #[derive(Clone, Copy, Debug)]
    enum FootprintStorage {
        Dense,
        Sparse,
    }

    fn peak_resident_kib() -> u64 {
        let status = fs::read_to_string("/proc/self/status").unwrap_or_default();
        status
            .lines()
            .find_map(|line| line.strip_prefix("VmHWM:"))
            .and_then(|value| value.trim().trim_end_matches("kB").trim().parse().ok())
            .unwrap_or(0)
    }

    /// Times one large symbolic single-slot contraction and reports the peak
    /// resident set before and after it. Run each kernel in its own process:
    /// `--run-ignored only -E 'test(/grouped_single_footprint/)' --no-capture`.
    fn measure_footprint(kernel: FootprintKernel, storage: FootprintStorage) {
        const FREE: usize = 6;
        const CONTRACTED: usize = 2048;
        let component = |seed: usize| {
            move |flat: usize| {
                let tag = function!(
                    symbol!("grouped_single_bench"),
                    Atom::num(seed as i64),
                    Atom::num(flat as i64)
                );
                (parse!("x") + tag) * (parse!("y") + Atom::num(flat as i64))
            }
        };
        let left = DataTensor::Dense(dense_tensor(
            &[euclidean(FREE, 0), euclidean(CONTRACTED, 5)],
            component(0),
        ));
        let right = dense_tensor(
            &[euclidean(CONTRACTED, 5), euclidean(FREE + 1, 9)],
            |flat| match storage {
                FootprintStorage::Sparse if flat % 4 != 0 => Atom::Zero,
                _ => component(1)(flat),
            },
        );
        let right = match storage {
            FootprintStorage::Dense => DataTensor::Dense(right),
            FootprintStorage::Sparse => DataTensor::Sparse(right.to_sparse()),
        };

        let baseline = peak_resident_kib();
        let start = Instant::now();
        let result = match kernel {
            FootprintKernel::Grouped => super::grouped_atom_contract(&left, &right)
                .unwrap()
                .unwrap(),
            FootprintKernel::Generic => left.contract(&right).unwrap(),
        };
        let elapsed = start.elapsed();
        let peak = peak_resident_kib();
        println!(
            "grouped_single_footprint kernel={kernel:?} storage={storage:?} \
             components={} elapsed={elapsed:?} peak_before={baseline} KiB \
             peak_after={peak} KiB growth={} KiB",
            result.to_bare_dense().data.len(),
            peak.saturating_sub(baseline)
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_single_footprint_grouped_dense() {
        measure_footprint(FootprintKernel::Grouped, FootprintStorage::Dense);
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_single_footprint_generic_dense() {
        measure_footprint(FootprintKernel::Generic, FootprintStorage::Dense);
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_single_footprint_grouped_sparse() {
        measure_footprint(FootprintKernel::Grouped, FootprintStorage::Sparse);
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_single_footprint_generic_sparse() {
        measure_footprint(FootprintKernel::Generic, FootprintStorage::Sparse);
    }
}
