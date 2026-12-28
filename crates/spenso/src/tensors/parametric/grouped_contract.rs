//! Grouped Atom contractions.
//!
//! Summing many symbolic products one at a time rebuilds the partial sum for
//! every term. These kernels collect the products of one output component and
//! normalise them with a single [`Atom::sum`] instead.
//!
//! Single-slot kernels address output components through an [`OutputLayout`],
//! so merges whose free slots interleave need no per-component index
//! expansion or allocation.

use std::mem;

use eyre::eyre;
use linnet::half_edge::subgraph::SubSetLike;
use linnet::half_edge::subgraph::subset::SubSet;
use linnet::half_edge::swap::Swap;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use symbolica::atom::{Atom, AtomView};
use symbolica::coefficient::CoefficientView;

use crate::algebra::algebraic_traits::IsZero;
use crate::algebra::upgrading_arithmetic::{FallibleAddAssign, FallibleMul, FallibleSubAssign};
use crate::contraction::multicontract;
use crate::contraction::{ContractionError, check_matched_slots};
use crate::iterators::IteratableTensor;
use crate::structure::concrete_index::FlatIndex;
use crate::structure::dimension::Dimension;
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

/// Reports whether a sparse operand has a default other than zero, which the
/// specialised kernels do not model.
pub(super) fn has_nonzero_sparse_default<I>(tensor: &DataTensor<Atom, I>) -> bool {
    matches!(tensor, DataTensor::Sparse(sparse) if !sparse.zero.as_view().is_zero())
}

pub(super) fn grouped_atom_contract<I>(
    left: &DataTensor<Atom, I>,
    right: &DataTensor<Atom, I>,
) -> Result<Option<DataTensor<Atom, I>>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    if has_nonzero_sparse_default(left) || has_nonzero_sparse_default(right) {
        return Ok(None);
    }

    let (resulting_structure, pos_left, pos_right, merge_info) =
        left.structure().merge(right.structure())?;
    check_matched_slots(left.structure(), pos_left.included_iter())?;
    let common_count = pos_left.n_included();

    // Like `Contract::contract`, the operand whose free slots lead the merged
    // structure is the first kernel operand. Interleaved merges keep `left`
    // first and place the free slots through the merge partition.
    match (common_count, merge_info) {
        (0, _) => Ok(None),
        (1, MergeInfo::FirstBeforeSecond) => grouped_atom_single_contract(
            left,
            right,
            resulting_structure,
            ContractedAxes::single(&pos_left, &pos_right),
            FreeSlotOrder::FirstThenSecond,
        )
        .map(Some),
        (1, MergeInfo::SecondBeforeFirst) => grouped_atom_single_contract(
            right,
            left,
            resulting_structure,
            ContractedAxes::single(&pos_right, &pos_left),
            FreeSlotOrder::FirstThenSecond,
        )
        .map(Some),
        (1, MergeInfo::Interleaved(partition)) => grouped_atom_single_contract(
            left,
            right,
            resulting_structure,
            ContractedAxes::single(&pos_left, &pos_right),
            FreeSlotOrder::Interleaved(partition),
        )
        .map(Some),
        // The generic interleaved multi-slot kernels align or permute the
        // matched slots differently from `matched_left_fibers`, so they stay
        // on the generic path.
        (_, MergeInfo::Interleaved(_)) => Ok(None),
        (_, MergeInfo::FirstBeforeSecond) => {
            grouped_atom_multi_contract(left, right, resulting_structure).map(Some)
        }
        (_, MergeInfo::SecondBeforeFirst) => {
            grouped_atom_multi_contract(right, left, resulting_structure).map(Some)
        }
    }
}

/// Arrangement of the free slots of both kernel operands in the merged
/// structure. Each operand's free slots keep their relative order.
#[derive(Clone, Debug)]
enum FreeSlotOrder {
    /// All free slots of the first operand precede those of the second.
    FirstThenSecond,
    /// Free slots interleave; `partition[slot]` holds for first-operand slots.
    Interleaved(SubSet<SlotIndex>),
}

/// One of the two operands of a contraction kernel.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum KernelOperand {
    First,
    Second,
}

/// Fiber numbers of both operands that meet in one output component.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
struct FiberPair {
    first: usize,
    second: usize,
}

impl FiberPair {
    fn of(self, operand: KernelOperand) -> usize {
        match operand {
            KernelOperand::First => self.first,
            KernelOperand::Second => self.second,
        }
    }

    fn of_mut(&mut self, operand: KernelOperand) -> &mut usize {
        match operand {
            KernelOperand::First => &mut self.first,
            KernelOperand::Second => &mut self.second,
        }
    }
}

/// One free slot of the merged structure with its row-major strides.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct OutputAxis {
    dim: usize,
    owner: KernelOperand,
    /// Stride of the slot in the merged structure.
    output_stride: usize,
    /// Stride of the slot among the free slots of its owner, which is the
    /// fiber numbering of [`AxisFibers`].
    fiber_stride: usize,
}

/// Allocation-free mapping between output components and operand fibers.
#[derive(Clone, Debug, PartialEq, Eq)]
enum OutputLayout {
    /// First-operand fibers are major, as for clean merges.
    FirstMajor { second_count: usize },
    /// Free slots interleave; each output coordinate belongs to one operand.
    Interleaved { axes: Vec<OutputAxis> },
}

impl OutputLayout {
    /// Builds the layout of a non-empty output, whose free dimensions are
    /// therefore all non-zero.
    fn new<S: TensorStructure>(
        order: &FreeSlotOrder,
        structure: &S,
        sizes: SingleContractionSizes,
    ) -> Result<Self, ContractionError> {
        let partition = match order {
            FreeSlotOrder::FirstThenSecond => {
                return Ok(OutputLayout::FirstMajor {
                    second_count: sizes.second_count,
                });
            }
            FreeSlotOrder::Interleaved(partition) => partition,
        };
        let dims = structure
            .external_dims_iter()
            .map(usize::try_from)
            .collect::<Result<Vec<_>, _>>()?;
        if partition.len().0 != dims.len() {
            return Err(eyre!(
                "internal error (bug): merge partition of length {} for {} output slots",
                partition.len().0,
                dims.len()
            )
            .into());
        }

        let mut axes = Vec::with_capacity(dims.len());
        let mut output_stride = 1usize;
        let mut fiber_strides = FiberPair {
            first: 1,
            second: 1,
        };
        for (slot, &dim) in dims.iter().enumerate().rev() {
            let owner = if partition[SlotIndex(slot)] {
                KernelOperand::First
            } else {
                KernelOperand::Second
            };
            let fiber_stride = fiber_strides.of_mut(owner);
            axes.push(OutputAxis {
                dim,
                owner,
                output_stride,
                fiber_stride: *fiber_stride,
            });
            output_stride = output_stride
                .checked_mul(dim)
                .ok_or_else(|| eyre!("interleaved output stride overflows usize"))?;
            *fiber_stride = fiber_stride
                .checked_mul(dim)
                .ok_or_else(|| eyre!("interleaved fiber stride overflows usize"))?;
        }
        if output_stride != sizes.output_len
            || fiber_strides.first != sizes.first_count
            || fiber_strides.second != sizes.second_count
        {
            return Err(eyre!(
                "internal error (bug): interleaved layout of size {output_stride} with fiber \
                 counts {fiber_strides:?} does not match {sizes:?}"
            )
            .into());
        }
        Ok(OutputLayout::Interleaved { axes })
    }

    fn fibers(&self, output: usize) -> FiberPair {
        match self {
            OutputLayout::FirstMajor { second_count } => FiberPair {
                first: output / second_count,
                second: output % second_count,
            },
            OutputLayout::Interleaved { axes } => {
                let mut fibers = FiberPair::default();
                for axis in axes {
                    let coordinate = (output / axis.output_stride) % axis.dim;
                    *fibers.of_mut(axis.owner) += coordinate * axis.fiber_stride;
                }
                fibers
            }
        }
    }

    fn output_index(&self, fibers: FiberPair) -> usize {
        match self {
            OutputLayout::FirstMajor { second_count } => {
                fibers.first * second_count + fibers.second
            }
            OutputLayout::Interleaved { axes } => axes
                .iter()
                .map(|axis| {
                    (fibers.of(axis.owner) / axis.fiber_stride) % axis.dim * axis.output_stride
                })
                .sum(),
        }
    }
}

/// Validated sizes of a single-slot contraction, computed before any metric,
/// fiber table, or output buffer is allocated.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct SingleContractionSizes {
    output_len: usize,
    contracted_dim: usize,
    first_count: usize,
    second_count: usize,
}

impl SingleContractionSizes {
    fn new<S: TensorStructure>(
        first: &S,
        second: &S,
        final_structure: &S,
        axes: ContractedAxes,
    ) -> Result<Self, ContractionError> {
        let structure_size = checked_dim_product(final_structure.external_dims_iter())?;
        let first_count = checked_free_fiber_count(first, axes.first)?;
        let second_count = checked_free_fiber_count(second, axes.second)?;
        let output_len = if first_count == 0 || second_count == 0 {
            0
        } else {
            first_count
                .checked_mul(second_count)
                .ok_or_else(|| eyre!("grouped single contraction output size overflows usize"))?
        };
        if output_len != structure_size {
            return Err(eyre!(
                "internal error (bug): grouped single contraction produced {output_len} \
                 components for a structure of size {structure_size}"
            )
            .into());
        }
        let contracted_dim = usize::try_from(
            first
                .external_dims_iter()
                .nth(axes.first.0)
                .ok_or_else(|| eyre!("first contraction axis out of bounds"))?,
        )?;
        Ok(SingleContractionSizes {
            output_len,
            contracted_dim,
            first_count,
            second_count,
        })
    }
}

/// Contracts one slot of `first` with one slot of `second`, placing the free
/// slots in the merged structure according to `order`.
///
/// Like `DataTensor::contract`, the result is sparse only for sparse--sparse
/// input and dense otherwise.
fn grouped_atom_single_contract<I>(
    first: &DataTensor<Atom, I>,
    second: &DataTensor<Atom, I>,
    final_structure: I,
    axes: ContractedAxes,
    order: FreeSlotOrder,
) -> Result<DataTensor<Atom, I>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    let sizes = SingleContractionSizes::new(
        first.structure(),
        second.structure(),
        &final_structure,
        axes,
    )?;
    match (first, second) {
        (DataTensor::Sparse(first), DataTensor::Sparse(second)) => {
            grouped_sparse_atom_single_contract(first, second, final_structure, axes, sizes, order)
                .map(DataTensor::Sparse)
        }
        _ => grouped_dense_atom_single_contract(first, second, final_structure, axes, sizes, order)
            .map(DataTensor::Dense),
    }
}

// Finishing grouped Atom contractions has remained slower with Rayon in
// the measured sparse workload range. Adaptive mode therefore stays serial until
// a reproducible crossover is found; explicit Parallel still exercises the path.
const GROUPED_ATOM_SUM_AUTO_PARALLEL: bool = false;

/// Contraction signs of the first operand's contracted slot, which the generic
/// kernels use for every storage pair.
fn contracted_metric<S: TensorStructure>(
    structure: &S,
    axis: SlotIndex,
    dim: usize,
) -> Result<Vec<bool>, ContractionError> {
    let metric = structure
        .get_rep(axis)
        .ok_or_else(|| eyre!("first contraction axis out of bounds"))?
        .negative()?;
    if metric.len() != dim {
        return Err(eyre!(
            "internal error (bug): contracted metric length {} did not match dimension {dim}",
            metric.len()
        )
        .into());
    }
    Ok(metric)
}

/// Rejects sparse tensors containing any out-of-range flat key without
/// allocating fiber or metric buffers.
pub(super) fn validate_sparse_keys<I: TensorStructure>(
    tensor: &SparseTensor<Atom, I>,
) -> Result<(), ContractionError> {
    let total_size = checked_dim_product(tensor.structure().external_dims_iter())?;
    for flat in tensor.elements.keys() {
        let flat_index = usize::from(*flat);
        if flat_index >= total_size {
            return Err(eyre!(
                "sparse flat index {flat_index} out of bounds for operand size {total_size}"
            )
            .into());
        }
    }
    Ok(())
}

/// Rejects dense outputs whose `Atom` buffer cannot be allocated.
pub(super) fn check_atom_allocation(len: usize) -> Result<(), ContractionError> {
    let max_elements = (isize::MAX as usize) / mem::size_of::<Atom>();
    if len > max_elements {
        return Err(eyre!("contraction output size {len} exceeds allocation limit").into());
    }
    Ok(())
}

/// One unnegated product and its contraction metric sign.
#[derive(Clone, Debug)]
struct PendingProduct {
    product: Atom,
    negative: bool,
}

/// Products of one output component, summed in a single batch unless a
/// summand could change mixed-domain cancellation or subtraction semantics.
#[derive(Clone, Debug, Default)]
struct ComponentTerms {
    pending: Vec<PendingProduct>,
    batch: Vec<Atom>,
    sequential: bool,
}

impl ComponentTerms {
    /// Records `a * b` together with its metric sign `negative`.
    ///
    /// Exact ordinary zeros are skipped on the fast grouped-sum path, where
    /// every term is ordinary rational and adding or subtracting zero is a
    /// no-op. Once a non-ordinary term triggers sequential replay, subsequent
    /// zero products are preserved so `add_assign_fallible` /
    /// `sub_assign_fallible` (and any Symbolica re-normalization they perform)
    /// replay identically to generic contraction.
    fn push(&mut self, a: &Atom, b: &Atom, negative: bool) {
        if (is_ordinary_exact_zero(a) && has_ordinary_rational_coeff(b.as_view()))
            || (is_ordinary_exact_zero(b) && has_ordinary_rational_coeff(a.as_view()))
        {
            if self.sequential {
                self.pending.push(PendingProduct {
                    product: Atom::Zero,
                    negative,
                });
            }
            return;
        }
        let product = a * b;
        if is_ordinary_exact_zero(&product) {
            if self.sequential {
                self.pending.push(PendingProduct {
                    product: Atom::Zero,
                    negative,
                });
            }
            return;
        }
        if !self.sequential && !can_batch_product(&product, negative, !self.pending.is_empty()) {
            self.sequential = true;
        }
        self.pending.push(PendingProduct { product, negative });
    }

    /// Sums the recorded products and resets the accumulator for reuse.
    ///
    /// When any term carries a non-ordinary coefficient domain (finite field,
    /// infinity, indeterminate, float, or rational polynomial), replays the
    /// exact `add_assign_fallible` / `sub_assign_fallible` sequence of generic
    /// contraction so subtraction and cancellation match identically.
    fn take_sum(&mut self) -> Atom {
        if mem::take(&mut self.sequential) {
            let mut sum = Atom::Zero;
            for entry in self.pending.drain(..) {
                if entry.negative {
                    sum.sub_assign_fallible(&entry.product);
                } else {
                    sum.add_assign_fallible(&entry.product);
                }
            }
            return sum;
        }
        match self.pending.len() {
            0 => Atom::Zero,
            1 => {
                let entry = self.pending.pop().expect("single grouped product exists");
                if entry.negative {
                    -entry.product
                } else {
                    entry.product
                }
            }
            _ => {
                self.batch.clear();
                for entry in self.pending.drain(..) {
                    self.batch.push(if entry.negative {
                        -entry.product
                    } else {
                        entry.product
                    });
                }
                take_grouped_atom_sum(&mut self.batch)
            }
        }
    }
}

/// Sparse--sparse contraction that only visits pairs of stored fibers.
#[derive(Clone, Debug)]
struct SparseSingleContraction<'s, 'a> {
    second_runs: Vec<FiberRun<'s, 'a>>,
    layout: OutputLayout,
}

impl SparseSingleContraction<'_, '_> {
    /// Non-zero output components formed by one stored first-operand fiber.
    fn run_components(
        &self,
        first: FiberRun<'_, '_>,
        terms: &mut ComponentTerms,
    ) -> Vec<(FlatIndex, Atom)> {
        let mut components = Vec::new();
        for second in &self.second_runs {
            let (mut i, mut j) = (0, 0);
            while let (Some(a), Some(b)) = (first.entries.get(i), second.entries.get(j)) {
                if a.position < b.position {
                    i += 1;
                } else if b.position < a.position {
                    j += 1;
                } else {
                    terms.push(a.value, b.value, a.negative);
                    i += 1;
                    j += 1;
                }
            }
            let value = terms.take_sum();
            if !IsZero::is_zero(&value) {
                let output = self.layout.output_index(FiberPair {
                    first: first.fiber,
                    second: second.fiber,
                });
                components.push((output.into(), value));
            }
        }
        components
    }
}

fn grouped_sparse_atom_single_contract<I>(
    first: &SparseTensor<Atom, I>,
    second: &SparseTensor<Atom, I>,
    final_structure: I,
    axes: ContractedAxes,
    sizes: SingleContractionSizes,
    order: FreeSlotOrder,
) -> Result<SparseTensor<Atom, I>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    if sizes.output_len == 0 || sizes.contracted_dim == 0 {
        validate_sparse_keys(first)?;
        validate_sparse_keys(second)?;
        return Ok(SparseTensor::empty(final_structure, Atom::Zero));
    }
    let first_fibers = AxisFibers::new(
        first.structure(),
        axes.first,
        sizes.contracted_dim,
        sizes.first_count,
    )?;
    let second_fibers = AxisFibers::new(
        second.structure(),
        axes.second,
        sizes.contracted_dim,
        sizes.second_count,
    )?;
    let first_rep = first
        .structure()
        .get_rep(axes.first)
        .ok_or_else(|| eyre!("first contraction axis out of bounds"))?;
    let first_entries =
        SparseEntries::try_new_with_metric(first, first_fibers, |pos| first_rep.is_neg(pos))?;
    let second_entries = SparseEntries::try_new(second, second_fibers)?;
    if first_entries.entries.is_empty() || second_entries.entries.is_empty() {
        return Ok(SparseTensor::empty(final_structure, Atom::Zero));
    }

    let contraction = SparseSingleContraction {
        second_runs: second_entries.runs().collect(),
        layout: OutputLayout::new(&order, &final_structure, sizes)?,
    };
    let first_runs = first_entries.runs().collect::<Vec<_>>();
    let elements = if SymbolicParallelism::rayon_enabled_for(|| GROUPED_ATOM_SUM_AUTO_PARALLEL) {
        first_runs
            .into_par_iter()
            .map_init(ComponentTerms::default, |terms, run| {
                contraction.run_components(run, terms)
            })
            .flatten_iter()
            .collect()
    } else {
        let mut terms = ComponentTerms::default();
        first_runs
            .into_iter()
            .flat_map(|run| contraction.run_components(run, &mut terms))
            .collect()
    };

    Ok(SparseTensor {
        zero: Atom::Zero,
        elements,
        structure: final_structure,
    })
}

/// Reports whether an atom is exact ordinary rational zero (`Natural(0, _, 0, _)`),
/// excluding finite-field zeros, floats, and rational-polynomial zeros.
pub(super) fn is_ordinary_exact_zero(atom: &Atom) -> bool {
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
pub(super) fn is_safe_for_grouped_sum(atom: &Atom) -> bool {
    match atom.as_view() {
        AtomView::Add(add) => add.iter().all(has_ordinary_rational_coeff),
        view => has_ordinary_rational_coeff(view),
    }
}

/// Reports whether an atom is `c * (sum)` (a two-factor `Mul` of a numeric
/// coefficient and an `Add`), whose repeated addition can collapse to a bare
/// `Add` and flatten differently under sequential `+=` than under `Atom::sum`.
fn is_scalar_multiple_of_add(view: AtomView<'_>) -> bool {
    let AtomView::Mul(mul) = view else {
        return false;
    };
    if mul.get_nargs() != 2 {
        return false;
    }
    let mut has_num = false;
    let mut has_add = false;
    for factor in mul.iter() {
        match factor {
            AtomView::Num(_) => has_num = true,
            AtomView::Add(_) => has_add = true,
            _ => return false,
        }
    }
    has_num && has_add
}

/// Reports whether `product` (with contraction sign `negative`) can stay on the
/// batched `Atom::sum` path while remaining syntactically identical to
/// sequential `add_assign_fallible` / `sub_assign_fallible`.
fn can_batch_product(product: &Atom, negative: bool, has_earlier_terms: bool) -> bool {
    if !is_safe_for_grouped_sum(product) {
        return false;
    }
    match product.as_view() {
        AtomView::Add(add) => {
            !negative && !has_earlier_terms && !add.iter().any(is_scalar_multiple_of_add)
        }
        view => !is_scalar_multiple_of_add(view),
    }
}

/// Computes the checked product of concrete dimensions, returning zero without
/// spurious overflow when any dimension is zero.
pub(super) fn checked_dim_product<I>(dims: I) -> Result<usize, ContractionError>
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
pub(super) fn checked_free_fiber_count<S: TensorStructure>(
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

/// Row-major addressing of the fibers along one slot.
///
/// Fibers are numbered by the flat order of their free coordinates, which is
/// the order in which `fiber_class(axis).iter()` visits them.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) struct AxisFibers {
    /// Dimension of the slot (always non-zero when constructed).
    dim: usize,
    /// Flat-index stride of the slot (always non-zero when constructed).
    stride: usize,
    /// Product `stride * dim`, used for row-major fiber decomposition.
    block: usize,
    /// Number of fibers, i.e. the product of all free dimensions.
    count: usize,
}

/// Position of a flat index relative to [`AxisFibers`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) struct FiberCoordinate {
    pub(super) fiber: usize,
    pub(super) position: usize,
}

impl AxisFibers {
    pub(super) fn new<S: TensorStructure>(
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

    /// Number of components addressed by the fibers.
    pub(super) fn total_size(self) -> Result<usize, ContractionError> {
        self.count
            .checked_mul(self.dim)
            .ok_or_else(|| eyre!("tensor size overflows usize").into())
    }

    pub(super) fn flat_index(self, fiber: usize, position: usize) -> usize {
        (fiber / self.stride) * self.block + fiber % self.stride + position * self.stride
    }

    pub(super) fn locate(self, flat: usize) -> FiberCoordinate {
        FiberCoordinate {
            fiber: (flat / self.block) * self.stride + flat % self.stride,
            position: (flat / self.stride) % self.dim,
        }
    }

    /// Locates a stored sparse key, rejecting keys outside the tensor.
    pub(super) fn try_locate(
        self,
        flat: FlatIndex,
        total_size: usize,
    ) -> Result<FiberCoordinate, ContractionError> {
        let flat = usize::from(flat);
        if flat >= total_size {
            return Err(eyre!(
                "sparse flat index {flat} out of bounds for operand size {total_size}"
            )
            .into());
        }
        let coordinate = self.locate(flat);
        if coordinate.fiber >= self.count {
            return Err(eyre!(
                "sparse fiber index {} out of bounds for fiber count {}",
                coordinate.fiber,
                self.count
            )
            .into());
        }
        Ok(coordinate)
    }
}

/// A stored sparse component addressed by its contracted-slot position.
#[derive(Clone, Copy, Debug)]
struct SparseFiberEntry<'a> {
    fiber: usize,
    position: usize,
    value: &'a Atom,
    negative: bool,
}

/// Stored components of a sparse operand sorted by fiber and contracted
/// position.
///
/// Explicitly stored zeros are preserved so products with infinities or
/// indeterminate values match generic sparse iteration semantics.
#[derive(Clone, Debug)]
struct SparseEntries<'a> {
    entries: Vec<SparseFiberEntry<'a>>,
}

/// The stored components of one fiber, in contracted-position order.
#[derive(Clone, Copy, Debug)]
struct FiberRun<'s, 'a> {
    fiber: usize,
    entries: &'s [SparseFiberEntry<'a>],
}

impl<'a> SparseEntries<'a> {
    fn try_new<I>(
        tensor: &'a SparseTensor<Atom, I>,
        fibers: AxisFibers,
    ) -> Result<Self, ContractionError> {
        Self::try_new_with_metric(tensor, fibers, |_| false)
    }

    fn try_new_with_metric<I>(
        tensor: &'a SparseTensor<Atom, I>,
        fibers: AxisFibers,
        is_neg: impl Fn(usize) -> bool,
    ) -> Result<Self, ContractionError> {
        let total_size = fibers.total_size()?;
        let mut entries = tensor
            .elements
            .iter()
            .map(|(flat, value)| {
                let FiberCoordinate { fiber, position } = fibers.try_locate(*flat, total_size)?;
                Ok(SparseFiberEntry {
                    fiber,
                    position,
                    value,
                    negative: is_neg(position),
                })
            })
            .collect::<Result<Vec<_>, ContractionError>>()?;
        entries.sort_unstable_by_key(|entry| (entry.fiber, entry.position));
        Ok(SparseEntries { entries })
    }

    /// Stored fibers in increasing fiber order.
    fn runs(&self) -> impl Iterator<Item = FiberRun<'_, 'a>> {
        self.entries
            .chunk_by(|a, b| a.fiber == b.fiber)
            .map(|entries| FiberRun {
                fiber: entries[0].fiber,
                entries,
            })
    }
}

/// [`SparseEntries`] indexed by fiber, so mixed contractions visit only stored
/// entries instead of every coordinate.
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
        let SparseEntries { entries } = SparseEntries::try_new(tensor, fibers)?;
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
    layout: OutputLayout,
    /// Contraction signs, taken from the first operand's contracted slot as in
    /// the generic dense kernels.
    metric: Vec<bool>,
}

impl GroupedSingleContraction<'_> {
    /// Computes the component at flat `output`, using `terms` as reusable
    /// scratch storage.
    fn component(&self, output: usize, terms: &mut ComponentTerms) -> Atom {
        let FiberPair {
            first: first_fiber,
            second: second_fiber,
        } = self.layout.fibers(output);
        match &self.operands {
            MixedFiberOperands::DenseDense { first, second } => {
                for position in 0..self.first.dim {
                    terms.push(
                        &first[self.first.flat_index(first_fiber, position)],
                        &second[self.second.flat_index(second_fiber, position)],
                        self.metric[position],
                    );
                }
            }
            MixedFiberOperands::DenseSparse { first, second } => {
                for entry in second.fiber(second_fiber) {
                    terms.push(
                        &first[self.first.flat_index(first_fiber, entry.position)],
                        entry.value,
                        self.metric[entry.position],
                    );
                }
            }
            MixedFiberOperands::SparseDense { first, second } => {
                for entry in first.fiber(first_fiber) {
                    terms.push(
                        entry.value,
                        &second[self.second.flat_index(second_fiber, entry.position)],
                        self.metric[entry.position],
                    );
                }
            }
        }
        terms.take_sum()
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
    sizes: SingleContractionSizes,
    order: FreeSlotOrder,
) -> Result<DenseTensor<Atom, I>, ContractionError>
where
    I: TensorStructure + Clone + StructureContract,
{
    let output_len = sizes.output_len;
    if output_len == 0 {
        if let DataTensor::Sparse(sparse) = first {
            validate_sparse_keys(sparse)?;
        }
        if let DataTensor::Sparse(sparse) = second {
            validate_sparse_keys(sparse)?;
        }
        return Ok(DenseTensor {
            data: Vec::new(),
            structure: final_structure,
        });
    }
    check_atom_allocation(output_len)?;
    if sizes.contracted_dim == 0 {
        if let DataTensor::Sparse(sparse) = first {
            validate_sparse_keys(sparse)?;
        }
        if let DataTensor::Sparse(sparse) = second {
            validate_sparse_keys(sparse)?;
        }
        return Ok(DenseTensor {
            data: vec![Atom::Zero; output_len],
            structure: final_structure,
        });
    }

    let metric = contracted_metric(first.structure(), axes.first, sizes.contracted_dim)?;
    let first_fibers = AxisFibers::new(
        first.structure(),
        axes.first,
        sizes.contracted_dim,
        sizes.first_count,
    )?;
    let second_fibers = AxisFibers::new(
        second.structure(),
        axes.second,
        sizes.contracted_dim,
        sizes.second_count,
    )?;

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
        layout: OutputLayout::new(&order, &final_structure, sizes)?,
        metric,
    };

    let data = if SymbolicParallelism::rayon_enabled_for(|| GROUPED_ATOM_SUM_AUTO_PARALLEL) {
        (0..output_len)
            .into_par_iter()
            .map_init(ComponentTerms::default, |terms, output| {
                contraction.component(output, terms)
            })
            .collect()
    } else {
        let mut terms = ComponentTerms::default();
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
    use std::time::Instant;

    use symbolica::atom::{Atom, AtomView};
    use symbolica::coefficient::Coefficient;
    use symbolica::domains::finite_field::{FiniteFieldCore, Zp64};
    use symbolica::{function, parse, symbol};

    use crate::contraction::{Contract, ContractionError};
    use crate::structure::slot::DualSlotTo;
    use crate::structure::{HasStructure, OrderedStructure, StructureContract, TensorStructure};
    use crate::symbolic_parallelism;
    use crate::symbolic_parallelism::SymbolicParallelism;
    use crate::tensors::data::{DataTensor, DenseTensor, SetTensorData, SparseTensor};
    use crate::tensors::parametric::ParamTensor;
    use crate::tensors::parametric::contract_test_support;
    use crate::tensors::parametric::contract_test_support::{MergeOrder, TestSlot, TestTensor};

    use super::ContractedAxes;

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

    /// Merge layout of one ordered operand pair.
    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
    struct ContractionShape {
        order: MergeOrder,
        left: AxisPlacement,
        right: AxisPlacement,
    }

    fn contraction_shape(left: &TestTensor, right: &TestTensor) -> ContractionShape {
        let (_, pos_left, pos_right, _) = left.structure().merge(right.structure()).unwrap();
        let axes = ContractedAxes::single(&pos_left, &pos_right);
        ContractionShape {
            order: contract_test_support::merge_order(left, right),
            left: AxisPlacement::of(axes.first.0, left.order()),
            right: AxisPlacement::of(axes.second.0, right.order()),
        }
    }

    fn is_sparse_pair(left: &TestTensor, right: &TestTensor) -> bool {
        matches!(
            (left, right),
            (DataTensor::Sparse(_), DataTensor::Sparse(_))
        )
    }

    /// Requires the grouped kernel, and `ParamTensor::contract`, to reproduce
    /// the generic `DataTensor::contract` exactly (storage kind, structure and
    /// every component) for all storage pairs in both operand orders.
    fn assert_matches_generic(
        left: &DenseTensor<Atom, OrderedStructure>,
        right: &DenseTensor<Atom, OrderedStructure>,
    ) -> HashSet<ContractionShape> {
        let mut shapes = HashSet::new();
        for left in &contract_test_support::storage_variants(left) {
            for right in &contract_test_support::storage_variants(right) {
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
                vec![
                    contract_test_support::euclidean(2, 0),
                    contract_test_support::euclidean(3, 5),
                    contract_test_support::euclidean(4, 9),
                ],
                vec![
                    contract_test_support::euclidean(3, 5),
                    contract_test_support::euclidean(5, 20),
                ],
            ],
            // Minkowski slot trailing in both operands.
            [
                vec![
                    contract_test_support::euclidean(2, 0),
                    contract_test_support::euclidean(3, 1),
                    contract_test_support::minkowski(4, 5),
                ],
                vec![
                    contract_test_support::euclidean(3, 9),
                    contract_test_support::minkowski(4, 5),
                ],
            ],
            // Minkowski slot trailing on the left and in the middle on the right.
            [
                vec![
                    contract_test_support::euclidean(2, 0),
                    contract_test_support::minkowski(4, 5),
                ],
                vec![
                    contract_test_support::euclidean(3, 9),
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::lorentz(2, 7),
                ],
            ],
            // Minkowski slot in the middle on the left and leading on the right.
            [
                vec![
                    contract_test_support::euclidean(2, 0),
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::lorentz(2, 6),
                ],
                vec![
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::lorentz(3, 8),
                ],
            ],
            // Minkowski slot leading in both operands.
            [
                vec![
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::lorentz(2, 6),
                ],
                vec![
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::lorentz(3, 8),
                ],
            ],
            // Contracted Lorentz dual pair (contravariant × covariant).
            [
                vec![
                    contract_test_support::euclidean(2, 0),
                    contract_test_support::lorentz(4, 5),
                ],
                vec![
                    contract_test_support::lorentz(4, 5).dual(),
                    contract_test_support::euclidean(3, 9),
                ],
            ],
            // Higher-rank contraction (rank 4 × rank 3 -> rank 5).
            [
                vec![
                    contract_test_support::euclidean(2, 0),
                    contract_test_support::euclidean(2, 1),
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::euclidean(2, 2),
                ],
                vec![
                    contract_test_support::euclidean(2, 8),
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::euclidean(2, 9),
                ],
            ],
            // Vector times matrix.
            [
                vec![contract_test_support::minkowski(4, 5)],
                vec![
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::lorentz(3, 8),
                ],
            ],
            // Rank-zero results.
            [
                vec![contract_test_support::minkowski(4, 5)],
                vec![contract_test_support::minkowski(4, 5)],
            ],
            [
                vec![contract_test_support::euclidean(3, 5)],
                vec![contract_test_support::euclidean(3, 5)],
            ],
        ]
    }

    /// Single-slot contractions whose merged free slots interleave.
    fn interleaved_contraction_cases() -> Vec<[Vec<TestSlot>; 2]> {
        vec![
            // Middle contracted slot on the left, leading on the right.
            [
                vec![
                    contract_test_support::euclidean(2, 0),
                    contract_test_support::euclidean(3, 5),
                    contract_test_support::euclidean(4, 9),
                ],
                vec![
                    contract_test_support::euclidean(3, 5),
                    contract_test_support::euclidean(3, 7),
                ],
            ],
            // Leading contracted slot in both operands.
            [
                vec![
                    contract_test_support::euclidean(2, 9),
                    contract_test_support::euclidean(3, 0),
                    contract_test_support::euclidean(3, 4),
                ],
                vec![
                    contract_test_support::euclidean(2, 9),
                    contract_test_support::euclidean(3, 2),
                ],
            ],
            // Trailing contracted slot in both operands.
            [
                vec![
                    contract_test_support::euclidean(3, 0),
                    contract_test_support::euclidean(3, 4),
                    contract_test_support::euclidean(5, 9),
                ],
                vec![
                    contract_test_support::euclidean(3, 2),
                    contract_test_support::euclidean(5, 9),
                ],
            ],
            // Several alternating free slots on both sides with a Minkowski slot.
            [
                vec![
                    contract_test_support::euclidean(2, 1),
                    contract_test_support::euclidean(2, 3),
                    contract_test_support::euclidean(2, 5),
                    contract_test_support::minkowski(4, 9),
                ],
                vec![
                    contract_test_support::euclidean(2, 2),
                    contract_test_support::euclidean(2, 4),
                    contract_test_support::minkowski(4, 9),
                ],
            ],
            // The right operand owns the outer free slots.
            [
                vec![
                    contract_test_support::euclidean(2, 2),
                    contract_test_support::minkowski(4, 9),
                ],
                vec![
                    contract_test_support::euclidean(2, 1),
                    contract_test_support::euclidean(2, 3),
                    contract_test_support::minkowski(4, 9),
                ],
            ],
            // Middle contracted Minkowski slot.
            [
                vec![
                    contract_test_support::euclidean(2, 0),
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::lorentz(3, 9),
                ],
                vec![
                    contract_test_support::euclidean(3, 1),
                    contract_test_support::minkowski(4, 5),
                    contract_test_support::lorentz(3, 8),
                ],
            ],
            // Contracted Lorentz dual pair.
            [
                vec![
                    contract_test_support::euclidean(2, 0),
                    contract_test_support::euclidean(2, 4),
                    contract_test_support::lorentz(4, 5),
                ],
                vec![
                    contract_test_support::lorentz(4, 5).dual(),
                    contract_test_support::euclidean(2, 2),
                ],
            ],
        ]
    }

    fn assert_cases_match_generic(cases: Vec<[Vec<TestSlot>; 2]>) -> HashSet<ContractionShape> {
        let mut shapes = HashSet::new();
        for (case, [left, right]) in cases.into_iter().enumerate() {
            let left = contract_test_support::dense_tensor(&left, |flat| {
                contract_test_support::symbolic_component(2 * case, flat)
            });
            let right = contract_test_support::dense_tensor(&right, |flat| {
                contract_test_support::symbolic_component(2 * case + 1, flat)
            });
            shapes.extend(assert_matches_generic(&left, &right));
        }
        shapes
    }

    fn assert_all_cases_match_generic() {
        let shapes = assert_cases_match_generic(single_contraction_cases());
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

    fn assert_interleaved_cases_match_generic() {
        let shapes = assert_cases_match_generic(interleaved_contraction_cases());
        assert!(
            shapes
                .iter()
                .all(|shape| shape.order == MergeOrder::Interleaved),
            "interleaved cases must interleave: {shapes:?}"
        );
        for placement in [
            AxisPlacement::Leading,
            AxisPlacement::Middle,
            AxisPlacement::Trailing,
        ] {
            assert!(
                shapes
                    .iter()
                    .any(|shape| shape.left == placement || shape.right == placement),
                "missing interleaved {placement:?} axis in {shapes:?}"
            );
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

    #[test]
    fn grouped_interleaved_contraction_matches_generic_for_every_storage_pair() {
        assert_interleaved_cases_match_generic();
    }

    #[test]
    fn grouped_interleaved_contraction_matches_generic_with_explicit_parallelism() {
        let _parallel = symbolic_parallelism::scoped_symbolica_rayon_setting_for_test(
            SymbolicParallelism::Parallel,
            || true,
        );
        assert_interleaved_cases_match_generic();
    }

    /// Components cancel exactly to `Atom::Zero` through the Minkowski signs,
    /// leaving a single surviving component.
    #[test]
    fn grouped_single_contraction_cancels_exactly() {
        let t = |i: usize| parse!("t") + Atom::num(i as i64 + 1);
        let s = |j: usize| function!(symbol!("grouped_single_s"), Atom::num(j as i64));
        // left[i, mu] and right[mu, j] in row-major order with dim(mu) = 4.
        let left = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(2, 0),
                contract_test_support::minkowski(4, 5),
            ],
            |flat| {
                let (i, mu) = (flat / 4, flat % 4);
                match mu {
                    0 | 1 => t(i),
                    2 if i == 1 => parse!("u"),
                    _ => Atom::Zero,
                }
            },
        );
        let right = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(3, 9),
                contract_test_support::minkowski(4, 5),
            ],
            |flat| {
                let (j, mu) = (flat / 4, flat % 4);
                match mu {
                    0 | 1 => s(j),
                    2 if j == 2 => parse!("w"),
                    _ => Atom::Zero,
                }
            },
        );
        assert_matches_generic(&left, &right);

        let contracted =
            super::grouped_atom_contract(&DataTensor::Dense(left), &DataTensor::Dense(right))
                .unwrap()
                .unwrap();
        let mut expected = vec![Atom::Zero; 6];
        expected[5] = -(parse!("u") * parse!("w"));
        assert_eq!(contracted.to_bare_dense().data, expected);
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
        let left = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(2, 0),
                contract_test_support::custom_metric(5, 5),
            ],
            |flat| {
                let (i, mu) = (flat / 5, flat % 5);
                if mu % 2 == 1 {
                    parse!("p") + Atom::num((i * 5 + mu) as i64)
                } else {
                    Atom::Zero
                }
            },
        );
        let right = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(3, 9),
                contract_test_support::custom_metric(5, 5),
            ],
            |flat| {
                let (j, mu) = (flat / 5, flat % 5);
                function!(symbol!("grouped_single_q"), Atom::num((j * 5 + mu) as i64))
            },
        );

        let expected = (0..2)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| {
                [1, 3].into_iter().fold(Atom::Zero, |sum, mu| {
                    let product = left.data[i * 5 + mu].clone() * &right.data[j * 5 + mu];
                    if contract_test_support::custom_metric_sign(mu) {
                        sum - product
                    } else {
                        sum + product
                    }
                })
            })
            .collect::<Vec<_>>();

        for left in &contract_test_support::storage_variants(&left) {
            for right in &contract_test_support::storage_variants(&right) {
                for (left, right) in [(left, right), (right, left)] {
                    // The merged structure lists i before j for both operand orders.
                    let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                    assert_eq!(grouped.to_bare_dense().data, expected);
                }
            }
        }
    }

    /// Interleaved counterpart of the gapped-metric check, against generic
    /// dense--dense contraction of the densified operands.
    #[test]
    fn grouped_interleaved_contraction_follows_custom_metric_positions() {
        let left = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(2, 0),
                contract_test_support::euclidean(2, 4),
                contract_test_support::custom_metric(5, 5),
            ],
            |flat| {
                if flat % 5 % 2 == 1 {
                    parse!("p") + Atom::num(flat as i64)
                } else {
                    Atom::Zero
                }
            },
        );
        let right = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(2, 2),
                contract_test_support::custom_metric(5, 5),
            ],
            |flat| function!(symbol!("grouped_single_q"), Atom::num(flat as i64)),
        );

        for left in &contract_test_support::storage_variants(&left) {
            for right in &contract_test_support::storage_variants(&right) {
                for (left, right) in [(left, right), (right, left)] {
                    assert_eq!(
                        contract_test_support::merge_order(left, right),
                        MergeOrder::Interleaved
                    );
                    let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                    assert_eq!(
                        matches!(grouped, DataTensor::Sparse(_)),
                        is_sparse_pair(left, right)
                    );
                    assert_eq!(
                        grouped.to_bare_dense().data,
                        contract_test_support::dense_reference(left, right)
                    );
                }
            }
        }
    }

    /// Sparse operands with a non-zero default fall back to the generic path.
    #[test]
    fn grouped_single_contraction_defers_nonzero_sparse_defaults() {
        let left = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(2, 0),
                contract_test_support::euclidean(3, 5),
            ],
            |flat| contract_test_support::symbolic_component(1, flat),
        );
        let mut right = SparseTensor::empty(
            contract_test_support::structure(&[
                contract_test_support::euclidean(3, 5),
                contract_test_support::euclidean(4, 9),
            ]),
            parse!("z"),
        );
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

    /// Exceptional coefficients used to probe zero products.
    struct ExceptionalAtoms {
        indeterminate: Atom,
        values: Vec<Atom>,
        ff_two: Atom,
        scaled_ff: Atom,
        infinity: Atom,
    }

    fn exceptional_atoms() -> ExceptionalAtoms {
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
        ExceptionalAtoms {
            indeterminate: indet.clone(),
            values: vec![
                inf.clone(),
                pos_inf,
                scaled_inf,
                indet,
                ff_two.clone(),
                scaled_ff.clone(),
            ],
            ff_two,
            scaled_ff,
            infinity: inf,
        }
    }

    /// Checks the zero-product and mixed-domain semantics for operands whose
    /// contracted slot has dimension three and whose output has one component.
    fn assert_exceptional_zero_products(left_slots: &[TestSlot], right_slots: &[TestSlot]) {
        let atoms = exceptional_atoms();
        let indet = atoms.indeterminate.clone();
        let tensor = |slots: &[TestSlot], data: Vec<Atom>| DenseTensor {
            data,
            structure: contract_test_support::structure(slots),
        };
        let with_zero = tensor(left_slots, vec![Atom::Zero, Atom::num(1), Atom::num(1)]);
        for exceptional in atoms.values {
            let other = tensor(right_slots, vec![exceptional, Atom::num(2), Atom::num(3)]);
            let dense_zero = DataTensor::Dense(with_zero.clone());
            let dense_exc = DataTensor::Dense(other.clone());
            for (left, right) in [(&dense_zero, &dense_exc), (&dense_exc, &dense_zero)] {
                let reference = left.contract(right).unwrap();
                let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                assert_eq!(grouped, reference);
                assert_eq!(grouped.to_bare_dense().data, vec![indet.clone()]);
            }
        }

        // Explicitly stored sparse zero paired with infinity or finite field -> Indeterminate.
        let mut explicit_zero_sparse =
            SparseTensor::empty(contract_test_support::structure(left_slots), Atom::Zero);
        explicit_zero_sparse.set_flat(0.into(), Atom::Zero).unwrap();
        explicit_zero_sparse
            .set_flat(1.into(), Atom::num(1))
            .unwrap();
        explicit_zero_sparse
            .set_flat(2.into(), Atom::num(1))
            .unwrap();
        let explicit_sparse = DataTensor::Sparse(explicit_zero_sparse);
        for special in [
            atoms.infinity.clone(),
            atoms.ff_two.clone(),
            atoms.scaled_ff,
        ] {
            let special = tensor(right_slots, vec![special, Atom::num(2), Atom::num(3)]);
            for special in contract_test_support::storage_variants(&special) {
                for (left, right) in [(&explicit_sparse, &special), (&special, &explicit_sparse)] {
                    let reference = left.contract(right).unwrap();
                    let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                    assert_eq!(grouped, reference);
                    assert_eq!(grouped.to_bare_dense().data, vec![indet.clone()]);
                }
            }
        }

        // Mixed-domain accumulation order: [1, -1, FF(2)] · [1, 1, FF(2)] cancels
        // 1 + (-1) = 0 sequentially before adding FF(4), avoiding Indeterminate.
        let ff_two = atoms.ff_two;
        let ff_four = ff_two.clone() * &ff_two;
        let cancel_left = tensor(
            left_slots,
            vec![Atom::num(1), Atom::num(-1), ff_two.clone()],
        );
        let cancel_right = tensor(
            right_slots,
            vec![Atom::num(1), Atom::num(1), ff_two.clone()],
        );
        // A finite-field summand nested inside an Add: [1, -1, x + FF(2)] · [1, 1, 1].
        let add_ff = parse!("x") + &ff_two;
        let add_left = tensor(
            left_slots,
            vec![Atom::num(1), Atom::num(-1), add_ff.clone()],
        );
        let ones = tensor(right_slots, vec![Atom::num(1), Atom::num(1), Atom::num(1)]);
        for (left, right, expected) in [
            (&cancel_left, &cancel_right, ff_four),
            (&add_left, &ones, add_ff),
        ] {
            for left in &contract_test_support::storage_variants(left) {
                for right in &contract_test_support::storage_variants(right) {
                    for (left, right) in [(left, right), (right, left)] {
                        let reference = left.contract(right).unwrap();
                        let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                        assert_eq!(grouped, reference);
                        assert_eq!(grouped.to_bare_dense().data, vec![expected.clone()]);
                    }
                }
            }
        }

        // Implicit (absent) sparse zero skips position 0 -> 1*2 + 1*3 = 5.
        let infinite = tensor(
            right_slots,
            vec![atoms.infinity, Atom::num(2), Atom::num(3)],
        );
        let dense_inf = DataTensor::Dense(infinite.clone());
        let sparse_inf = DataTensor::Sparse(infinite.to_sparse());
        let implicit_sparse = DataTensor::Sparse(with_zero.to_sparse());
        for other in [&dense_inf, &sparse_inf] {
            for (left, right) in [(&implicit_sparse, other), (other, &implicit_sparse)] {
                let reference = left.contract(right).unwrap();
                let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                assert_eq!(grouped, reference);
                assert_eq!(grouped.to_bare_dense().data, vec![Atom::num(5)]);
            }
        }
    }

    /// Explicitly stored zeros (dense or sparse) must preserve Symbolica's
    /// `0 * infinity = Indeterminate`, `0 * Indeterminate = Indeterminate`,
    /// and mixed-domain `0 * FiniteField = Indeterminate`, while implicit
    /// (absent) sparse zeros follow generic sparse iteration.
    #[test]
    fn grouped_single_contraction_preserves_exceptional_zero_products() {
        assert_exceptional_zero_products(
            &[contract_test_support::euclidean(3, 5)],
            &[contract_test_support::euclidean(3, 5)],
        );
    }

    #[test]
    fn grouped_interleaved_contraction_preserves_exceptional_zero_products() {
        let left = [
            contract_test_support::euclidean(1, 0),
            contract_test_support::euclidean(3, 5),
            contract_test_support::euclidean(1, 9),
        ];
        let right = [
            contract_test_support::euclidean(3, 5),
            contract_test_support::euclidean(1, 7),
        ];
        let probe = DataTensor::Dense(contract_test_support::dense_tensor(&left, |_| Atom::num(1)));
        let other = DataTensor::Dense(contract_test_support::dense_tensor(&right, |_| {
            Atom::num(1)
        }));
        assert_eq!(
            contract_test_support::merge_order(&probe, &other),
            MergeOrder::Interleaved
        );
        assert_exceptional_zero_products(&left, &right);
    }

    /// Asserts that every storage pair of two operands with zero output
    /// components yields empty storage of the generic kind without allocating.
    fn assert_empty_output(left: &TestTensor, right: &TestTensor) {
        let sparse_twin = |tensor: &TestTensor| {
            DataTensor::Sparse(SparseTensor::empty(tensor.structure().clone(), Atom::Zero))
        };
        let lefts = [left.clone(), sparse_twin(left)];
        let rights = [right.clone(), sparse_twin(right)];
        for left in &lefts {
            for right in &rights {
                for (left, right) in [(left, right), (right, left)] {
                    let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                    assert_eq!(
                        matches!(grouped, DataTensor::Sparse(_)),
                        is_sparse_pair(left, right)
                    );
                    assert!(grouped.to_bare_dense().data.is_empty());
                }
            }
        }
    }

    fn empty_dense(slots: &[TestSlot]) -> TestTensor {
        DataTensor::Dense(DenseTensor {
            data: Vec::new(),
            structure: contract_test_support::structure(slots),
        })
    }

    fn empty_sparse(slots: &[TestSlot]) -> TestTensor {
        DataTensor::Sparse(SparseTensor::empty(
            contract_test_support::structure(slots),
            Atom::Zero,
        ))
    }

    /// Zero-sized output dimensions must return empty storage before
    /// allocating sparse fiber offsets or metric buffers, zero contracted
    /// dimensions must be rejected like the generic contraction, completely
    /// empty sparse operands must match generic, and malformed sparse indices
    /// must return an error.
    #[test]
    fn grouped_single_contraction_handles_zero_dimensions_and_empty_sparse() {
        // [0, 2] × [2, 2^62] has zero output components and must not attempt
        // a 2^62-entry offsets allocation.
        assert_empty_output(
            &empty_dense(&[
                contract_test_support::euclidean(0, 0),
                contract_test_support::euclidean(2, 5),
            ]),
            &empty_sparse(&[
                contract_test_support::euclidean(2, 5),
                contract_test_support::euclidean(1usize << 62, 9),
            ]),
        );
        // [0, 2^62] × [2^62, 1] must not materialize a 2^62-entry metric.
        assert_empty_output(
            &empty_dense(&[
                contract_test_support::euclidean(0, 0),
                contract_test_support::euclidean(1usize << 62, 5),
            ]),
            &empty_sparse(&[
                contract_test_support::euclidean(1usize << 62, 5),
                contract_test_support::euclidean(1, 9),
            ]),
        );

        // A zero contracted dimension [2, 0] × [0, 3] has no coordinate to sum
        // over, which the generic contraction rejects (`check_matched_slots`).
        let left_slots = [
            contract_test_support::euclidean(2, 0),
            contract_test_support::euclidean(0, 5),
        ];
        let right_slots = [
            contract_test_support::euclidean(0, 5),
            contract_test_support::euclidean(3, 9),
        ];
        for left in [empty_dense(&left_slots), empty_sparse(&left_slots)] {
            for right in [empty_dense(&right_slots), empty_sparse(&right_slots)] {
                for (left, right) in [(&left, &right), (&right, &left)] {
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

        assert_empty_and_malformed_sparse(
            &[
                contract_test_support::euclidean(2, 0),
                contract_test_support::minkowski(4, 5),
            ],
            &[
                contract_test_support::minkowski(4, 5),
                contract_test_support::euclidean(3, 9),
            ],
        );
    }

    /// Completely empty sparse operands match generic and malformed sparse
    /// keys are rejected.
    fn assert_empty_and_malformed_sparse(left_slots: &[TestSlot], right_slots: &[TestSlot]) {
        let dense = contract_test_support::dense_tensor(left_slots, |flat| {
            contract_test_support::symbolic_component(7, flat)
        });
        let sparse = DataTensor::Sparse(dense.to_sparse());
        let dense = DataTensor::Dense(dense);
        let empty = empty_sparse(right_slots);
        for (left, right) in [(&dense, &empty), (&empty, &dense)] {
            let reference = left.contract(right).unwrap();
            let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
            assert_eq!(grouped, reference);
            let data = grouped.to_bare_dense().data;
            assert!(!data.is_empty() && data.iter().all(|value| *value == Atom::Zero));
        }

        let mut malformed =
            SparseTensor::empty(contract_test_support::structure(right_slots), Atom::Zero);
        malformed.elements.insert(99.into(), Atom::num(1));
        let malformed = DataTensor::Sparse(malformed);
        for other in [&dense, &sparse] {
            assert!(super::grouped_atom_contract(other, &malformed).is_err());
            assert!(super::grouped_atom_contract(&malformed, other).is_err());
        }
    }

    #[test]
    fn grouped_interleaved_contraction_handles_zero_dimensions_and_empty_sparse() {
        // Interleaved [0, 2, 2^62] × [2, 2^62]: zero output components.
        let left = empty_dense(&[
            contract_test_support::euclidean(0, 0),
            contract_test_support::euclidean(2, 5),
            contract_test_support::euclidean(1usize << 62, 9),
        ]);
        let right = empty_sparse(&[
            contract_test_support::euclidean(2, 5),
            contract_test_support::euclidean(1usize << 62, 3),
        ]);
        assert_eq!(
            contract_test_support::merge_order(&left, &right),
            MergeOrder::Interleaved
        );
        assert_empty_output(&left, &right);

        // Interleaved [0, 1, 2^62] × [1, 2^62] with a 2^62-dimensional contraction.
        let left = empty_dense(&[
            contract_test_support::euclidean(0, 0),
            contract_test_support::euclidean(1, 8),
            contract_test_support::euclidean(1usize << 62, 5),
        ]);
        let right = empty_sparse(&[
            contract_test_support::euclidean(1, 7),
            contract_test_support::euclidean(1usize << 62, 5),
        ]);
        assert_eq!(
            contract_test_support::merge_order(&left, &right),
            MergeOrder::Interleaved
        );
        assert_empty_output(&left, &right);

        let left_slots = [
            contract_test_support::euclidean(2, 0),
            contract_test_support::euclidean(3, 4),
            contract_test_support::euclidean(2, 9),
        ];
        let right_slots = [
            contract_test_support::euclidean(3, 4),
            contract_test_support::euclidean(2, 5),
        ];
        let probe = contract_test_support::dense_tensor(&left_slots, |_| Atom::num(1));
        let other = contract_test_support::dense_tensor(&right_slots, |_| Atom::num(1));
        assert_eq!(
            contract_test_support::merge_order(
                &DataTensor::Dense(probe),
                &DataTensor::Dense(other)
            ),
            MergeOrder::Interleaved
        );
        assert_empty_and_malformed_sparse(&left_slots, &right_slots);

        // Sparse--sparse [1, 2^62] × [2^62, 1] with only component 0 stored
        // must not attempt a 2^62-entry metric allocation.
        let mut huge_left = SparseTensor::empty(
            contract_test_support::structure(&[
                contract_test_support::euclidean(1, 0),
                contract_test_support::minkowski(1usize << 62, 5),
            ]),
            Atom::Zero,
        );
        huge_left.set_flat(0.into(), parse!("x")).unwrap();
        let mut huge_right = SparseTensor::empty(
            contract_test_support::structure(&[
                contract_test_support::minkowski(1usize << 62, 5),
                contract_test_support::euclidean(1, 9),
            ]),
            Atom::Zero,
        );
        huge_right.set_flat(0.into(), parse!("y")).unwrap();
        let huge_contracted = super::grouped_atom_contract(
            &DataTensor::Sparse(huge_left),
            &DataTensor::Sparse(huge_right),
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            huge_contracted.to_bare_dense().data,
            vec![parse!("x") * parse!("y")]
        );

        // Malformed sparse key 0 in a zero-sized operand [0, 4] must still
        // return an error rather than short-circuiting to empty storage.
        let mut malformed_zero_free = SparseTensor::empty(
            contract_test_support::structure(&[
                contract_test_support::euclidean(0, 0),
                contract_test_support::euclidean(4, 5),
            ]),
            Atom::Zero,
        );
        malformed_zero_free.elements.insert(0.into(), Atom::num(1));
        let malformed_zero_free = DataTensor::Sparse(malformed_zero_free);
        let valid_other = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(4, 5),
                contract_test_support::euclidean(2, 9),
            ],
            |_| Atom::num(1),
        );
        for other in &contract_test_support::storage_variants(&valid_other) {
            assert!(super::grouped_atom_contract(&malformed_zero_free, other).is_err());
            assert!(super::grouped_atom_contract(other, &malformed_zero_free).is_err());
        }

        // Malformed sparse key 0 with zero contracted dimension [2, 0] × [0, 3].
        let mut malformed_zero_contract = SparseTensor::empty(
            contract_test_support::structure(&[
                contract_test_support::euclidean(2, 0),
                contract_test_support::euclidean(0, 5),
            ]),
            Atom::Zero,
        );
        malformed_zero_contract
            .elements
            .insert(0.into(), Atom::num(1));
        let malformed_zero_contract = DataTensor::Sparse(malformed_zero_contract);
        let empty_zero_contract_dense = empty_dense(&[
            contract_test_support::euclidean(0, 5),
            contract_test_support::euclidean(3, 9),
        ]);
        let empty_zero_contract_sparse = empty_sparse(&[
            contract_test_support::euclidean(0, 5),
            contract_test_support::euclidean(3, 9),
        ]);
        for other in [&empty_zero_contract_dense, &empty_zero_contract_sparse] {
            assert!(super::grouped_atom_contract(&malformed_zero_contract, other).is_err());
            assert!(super::grouped_atom_contract(other, &malformed_zero_contract).is_err());
        }
    }

    /// Negative Minkowski metric components paired with mixed-domain sums or
    /// positive infinity must replay `sub_assign_fallible` identically to
    /// generic contraction (including interleaved storage combinations).
    #[test]
    fn grouped_single_and_interleaved_replay_negative_metric_mixed_domains() {
        let field = Zp64::new(5);
        let elem = field.to_element(2);
        let ff_two = Atom::num(Coefficient::from_finite_field(field, elem));
        let pos_inf = Atom::num(Coefficient::positive_infinity());

        // Rank-1 Minkowski vectors: [x + FF_5(2), 1] · [1, 1] and [x + y, +inf] · [1, 1].
        let mink_slot = [contract_test_support::minkowski(2, 5)];
        for (a0, a1) in [
            (parse!("x") + &ff_two, Atom::num(1)),
            (parse!("x") + parse!("y"), pos_inf.clone()),
        ] {
            let left = DenseTensor {
                data: vec![a0, a1],
                structure: contract_test_support::structure(&mink_slot),
            };
            let right = DenseTensor {
                data: vec![Atom::num(1), Atom::num(1)],
                structure: contract_test_support::structure(&mink_slot),
            };
            for left in &contract_test_support::storage_variants(&left) {
                for right in &contract_test_support::storage_variants(&right) {
                    for (left, right) in [(left, right), (right, left)] {
                        let reference = left.contract(right).unwrap();
                        let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                        assert_eq!(grouped, reference);
                    }
                }
            }
        }

        // Interleaved Minkowski contraction: [2, 2, 2] × [2, 2] with negative metric on index 1.
        let contracted_slot = contract_test_support::minkowski(2, 5);
        let left_slots = [
            contract_test_support::euclidean(2, 0),
            contracted_slot,
            contract_test_support::euclidean(2, 9),
        ];
        let right_slots = [contracted_slot, contract_test_support::euclidean(2, 4)];
        let left_structure = contract_test_support::structure(&left_slots);
        let contracted_axis = left_structure
            .external_structure_iter()
            .position(|slot| slot == contracted_slot)
            .expect("contracted Minkowski slot exists in canonical structure");
        for (a0, a1) in [
            (parse!("x") + &ff_two, Atom::num(1)),
            (parse!("x") + parse!("y"), pos_inf.clone()),
        ] {
            let left = contract_test_support::dense_tensor(&left_slots, |flat| {
                let coords = left_structure.expanded_index(flat.into()).unwrap();
                if coords[contracted_axis] == 0 {
                    a0.clone()
                } else {
                    a1.clone()
                }
            });
            let right = contract_test_support::dense_tensor(&right_slots, |_| Atom::num(1));
            assert_eq!(
                contract_test_support::merge_order(
                    &DataTensor::Dense(left.clone()),
                    &DataTensor::Dense(right.clone()),
                ),
                MergeOrder::Interleaved
            );
            for left in &contract_test_support::storage_variants(&left) {
                for right in &contract_test_support::storage_variants(&right) {
                    for (left, right) in [(left, right), (right, left)] {
                        let reference = left.contract(right).unwrap();
                        let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                        assert_eq!(grouped, reference);
                    }
                }
            }
        }

        // Trailing zero under a negative metric after `+∞`: generic contraction
        // runs `sub_assign_fallible(&Atom::Zero)`, which re-normalizes the sum.
        let custom_slot = [contract_test_support::custom_metric(4, 5)];
        let custom_left = DenseTensor {
            data: vec![
                parse!("x") + parse!("y"),
                parse!("z"),
                pos_inf.clone(),
                Atom::Zero,
            ],
            structure: contract_test_support::structure(&custom_slot),
        };
        let custom_right = DenseTensor {
            data: vec![Atom::num(1); 4],
            structure: contract_test_support::structure(&custom_slot),
        };
        for (left, right) in [
            (
                DataTensor::Dense(custom_left.clone()),
                DataTensor::Dense(custom_right.clone()),
            ),
            (
                DataTensor::Dense(custom_right),
                DataTensor::Dense(custom_left),
            ),
        ] {
            let reference = left.contract(&right).unwrap();
            let grouped = super::grouped_atom_contract(&left, &right)
                .unwrap()
                .unwrap();
            assert_eq!(grouped, reference);
        }

        // Minkowski (+,-,-,-) trailing zero across dense and explicit-zero sparse.
        let mink4 = [contract_test_support::minkowski(4, 5)];
        let mink_left = DenseTensor {
            data: vec![pos_inf, Atom::Zero, parse!("x") + parse!("y"), Atom::Zero],
            structure: contract_test_support::structure(&mink4),
        };
        let mink_right = DenseTensor {
            data: vec![Atom::num(1); 4],
            structure: contract_test_support::structure(&mink4),
        };
        let mut explicit_zero_sparse = SparseTensor::empty(mink_left.structure.clone(), Atom::Zero);
        for (idx, atom) in mink_left.data.iter().enumerate() {
            explicit_zero_sparse
                .elements
                .insert(idx.into(), atom.clone());
        }
        let left_variants = [
            DataTensor::Dense(mink_left),
            DataTensor::Sparse(explicit_zero_sparse),
        ];
        for left in &left_variants {
            for right in &contract_test_support::storage_variants(&mink_right) {
                for (left, right) in [(left, right), (right, left)] {
                    let reference = left.contract(right).unwrap();
                    let grouped = super::grouped_atom_contract(left, right).unwrap().unwrap();
                    assert_eq!(grouped, reference);
                }
            }
        }
    }

    /// Repeated additive summands plus a compensating factored term preserve
    /// exact cancellation (matching generic `add_assign_fallible`, including
    /// leaving zero sparse entries) across concatenated and interleaved shapes.
    #[test]
    fn grouped_single_contraction_cancels_repeated_additive_and_factored_terms() {
        let sum_term = parse!("a") + parse!("b");
        let factored_cancel = -(Atom::num(2) * sum_term.clone());

        // Concatenated rank-1 · rank-1 -> scalar 0.
        let left = DenseTensor {
            data: vec![sum_term.clone(), sum_term.clone(), factored_cancel.clone()],
            structure: contract_test_support::structure(&[contract_test_support::euclidean(3, 5)]),
        };
        let right = DenseTensor {
            data: vec![Atom::num(1), Atom::num(1), Atom::num(1)],
            structure: contract_test_support::structure(&[contract_test_support::euclidean(3, 5)]),
        };
        assert_matches_generic(&left, &right);
        let sparse_scalar = super::grouped_atom_contract(
            &DataTensor::Sparse(left.to_sparse()),
            &DataTensor::Sparse(right.to_sparse()),
        )
        .unwrap()
        .unwrap();
        let DataTensor::Sparse(sparse_scalar) = sparse_scalar else {
            panic!("sparse-sparse contraction should return sparse storage");
        };
        assert!(sparse_scalar.elements.is_empty());

        // Interleaved shape: free slots (0, 9) × (7) around contracted dim-3 slot 5.
        let left_interleaved_structure = contract_test_support::structure(&[
            contract_test_support::euclidean(2, 0),
            contract_test_support::euclidean(3, 5),
            contract_test_support::euclidean(2, 9),
        ]);
        let right_interleaved = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(3, 5),
                contract_test_support::euclidean(2, 7),
            ],
            |_| Atom::num(1),
        );
        let (_, pos_left, pos_right, _) = left_interleaved_structure
            .merge(right_interleaved.structure())
            .unwrap();
        let contracted_axis = ContractedAxes::single(&pos_left, &pos_right).first.0;
        let left_interleaved = DenseTensor {
            data: (0..left_interleaved_structure.size().unwrap())
                .map(|flat| {
                    let coord = left_interleaved_structure
                        .expanded_index(flat.into())
                        .unwrap()[contracted_axis];
                    match coord {
                        0 | 1 => sum_term.clone(),
                        _ => factored_cancel.clone(),
                    }
                })
                .collect(),
            structure: left_interleaved_structure,
        };
        let shapes = assert_matches_generic(&left_interleaved, &right_interleaved);
        assert!(
            shapes
                .iter()
                .any(|shape| shape.order == MergeOrder::Interleaved)
        );
        let sparse_interleaved = super::grouped_atom_contract(
            &DataTensor::Sparse(left_interleaved.to_sparse()),
            &DataTensor::Sparse(right_interleaved.to_sparse()),
        )
        .unwrap()
        .unwrap();
        let DataTensor::Sparse(sparse_interleaved) = sparse_interleaved else {
            panic!("sparse-sparse interleaved contraction should return sparse storage");
        };
        assert!(sparse_interleaved.elements.is_empty());

        // Prefix sum assembling `a + b` before adding another `a + b` and `-2*(a + b)`.
        let prefix_left = DenseTensor {
            data: vec![
                parse!("a"),
                parse!("b"),
                sum_term.clone(),
                factored_cancel.clone(),
            ],
            structure: contract_test_support::structure(&[contract_test_support::euclidean(4, 5)]),
        };
        let prefix_right = DenseTensor {
            data: vec![Atom::num(1), Atom::num(1), Atom::num(1), Atom::num(1)],
            structure: contract_test_support::structure(&[contract_test_support::euclidean(4, 5)]),
        };
        assert_matches_generic(&prefix_left, &prefix_right);

        // Repeated scalar-multiples-of-Add blocks `[2*S, -S, -a, -b, 2*S, -S, -a, -b]`
        // where `2*S - S` exposes `S = a + b` mid-accumulation and cancels `-a - b`
        // to exact zero under sequential `+=`.
        let two_s = Atom::num(2) * sum_term.clone();
        let neg_s = -sum_term;
        let neg_a = -parse!("a");
        let neg_b = -parse!("b");
        let block = [
            two_s.clone(),
            neg_s.clone(),
            neg_a.clone(),
            neg_b.clone(),
            two_s,
            neg_s,
            neg_a,
            neg_b,
        ];
        let block_left = DenseTensor {
            data: block.to_vec(),
            structure: contract_test_support::structure(&[contract_test_support::euclidean(8, 5)]),
        };
        let block_right = DenseTensor {
            data: vec![Atom::num(1); 8],
            structure: contract_test_support::structure(&[contract_test_support::euclidean(8, 5)]),
        };
        assert_matches_generic(&block_left, &block_right);
        let sparse_block_scalar = super::grouped_atom_contract(
            &DataTensor::Sparse(block_left.to_sparse()),
            &DataTensor::Sparse(block_right.to_sparse()),
        )
        .unwrap()
        .unwrap();
        let DataTensor::Sparse(sparse_block_scalar) = sparse_block_scalar else {
            panic!("sparse-sparse block contraction should return sparse storage");
        };
        assert!(sparse_block_scalar.elements.is_empty());

        // Same 8-term block on an interleaved shape.
        let block_interleaved_structure = contract_test_support::structure(&[
            contract_test_support::euclidean(2, 0),
            contract_test_support::euclidean(8, 5),
            contract_test_support::euclidean(2, 9),
        ]);
        let block_interleaved_right = contract_test_support::dense_tensor(
            &[
                contract_test_support::euclidean(8, 5),
                contract_test_support::euclidean(2, 7),
            ],
            |_| Atom::num(1),
        );
        let (_, pos_left, pos_right, _) = block_interleaved_structure
            .merge(block_interleaved_right.structure())
            .unwrap();
        let block_axis = ContractedAxes::single(&pos_left, &pos_right).first.0;
        let block_interleaved_left = DenseTensor {
            data: (0..block_interleaved_structure.size().unwrap())
                .map(|flat| {
                    let coord = block_interleaved_structure
                        .expanded_index(flat.into())
                        .unwrap()[block_axis];
                    block[coord].clone()
                })
                .collect(),
            structure: block_interleaved_structure,
        };
        let block_shapes =
            assert_matches_generic(&block_interleaved_left, &block_interleaved_right);
        assert!(
            block_shapes
                .iter()
                .any(|shape| shape.order == MergeOrder::Interleaved)
        );
        let sparse_block_interleaved = super::grouped_atom_contract(
            &DataTensor::Sparse(block_interleaved_left.to_sparse()),
            &DataTensor::Sparse(block_interleaved_right.to_sparse()),
        )
        .unwrap()
        .unwrap();
        let DataTensor::Sparse(sparse_block_interleaved) = sparse_block_interleaved else {
            panic!("sparse-sparse interleaved block contraction should return sparse storage");
        };
        assert!(sparse_block_interleaved.elements.is_empty());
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

    /// Free-slot arrangement of the footprint measurement.
    #[derive(Clone, Copy, Debug)]
    enum FootprintLayout {
        /// `[6, 2048] × [2048, 7]`.
        Concatenated,
        /// `[4, 4, 1024] × [4, 1024]` whose free slots interleave.
        Interleaved,
    }

    /// Times one large symbolic single-slot contraction and reports the peak
    /// resident set before and after it. Run each kernel in its own process:
    /// `--run-ignored only -E 'test(/grouped_(single|interleaved)_footprint/)' --no-capture`.
    fn measure_footprint(
        kernel: FootprintKernel,
        storage: FootprintStorage,
        layout: FootprintLayout,
    ) {
        let (left_slots, right_slots) = match layout {
            FootprintLayout::Concatenated => (
                vec![
                    contract_test_support::euclidean(6, 0),
                    contract_test_support::euclidean(2048, 5),
                ],
                vec![
                    contract_test_support::euclidean(2048, 5),
                    contract_test_support::euclidean(7, 9),
                ],
            ),
            FootprintLayout::Interleaved => (
                vec![
                    contract_test_support::euclidean(4, 0),
                    contract_test_support::euclidean(4, 9),
                    contract_test_support::euclidean(1024, 5),
                ],
                vec![
                    contract_test_support::euclidean(4, 7),
                    contract_test_support::euclidean(1024, 5),
                ],
            ),
        };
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
        let left = DataTensor::Dense(contract_test_support::dense_tensor(
            &left_slots,
            component(0),
        ));
        let right = contract_test_support::dense_tensor(&right_slots, |flat| match storage {
            FootprintStorage::Sparse if flat % 4 != 0 => Atom::Zero,
            _ => component(1)(flat),
        });
        let right = match storage {
            FootprintStorage::Dense => DataTensor::Dense(right),
            FootprintStorage::Sparse => DataTensor::Sparse(right.to_sparse()),
        };

        let baseline = contract_test_support::peak_resident_kib();
        let start = Instant::now();
        let result = match kernel {
            FootprintKernel::Grouped => super::grouped_atom_contract(&left, &right)
                .unwrap()
                .unwrap(),
            FootprintKernel::Generic => left.contract(&right).unwrap(),
        };
        let elapsed = start.elapsed();
        let peak = contract_test_support::peak_resident_kib();
        println!(
            "grouped_footprint layout={layout:?} kernel={kernel:?} storage={storage:?} \
             components={} elapsed={elapsed:?} peak_before={baseline} KiB \
             peak_after={peak} KiB growth={} KiB",
            result.to_bare_dense().data.len(),
            peak.saturating_sub(baseline)
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_single_footprint_grouped_dense() {
        measure_footprint(
            FootprintKernel::Grouped,
            FootprintStorage::Dense,
            FootprintLayout::Concatenated,
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_single_footprint_generic_dense() {
        measure_footprint(
            FootprintKernel::Generic,
            FootprintStorage::Dense,
            FootprintLayout::Concatenated,
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_single_footprint_grouped_sparse() {
        measure_footprint(
            FootprintKernel::Grouped,
            FootprintStorage::Sparse,
            FootprintLayout::Concatenated,
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_single_footprint_generic_sparse() {
        measure_footprint(
            FootprintKernel::Generic,
            FootprintStorage::Sparse,
            FootprintLayout::Concatenated,
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_interleaved_footprint_grouped_dense() {
        measure_footprint(
            FootprintKernel::Grouped,
            FootprintStorage::Dense,
            FootprintLayout::Interleaved,
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_interleaved_footprint_generic_dense() {
        measure_footprint(
            FootprintKernel::Generic,
            FootprintStorage::Dense,
            FootprintLayout::Interleaved,
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_interleaved_footprint_grouped_sparse() {
        measure_footprint(
            FootprintKernel::Grouped,
            FootprintStorage::Sparse,
            FootprintLayout::Interleaved,
        );
    }

    #[test]
    #[ignore = "measurement; run in release with --no-capture"]
    fn grouped_interleaved_footprint_generic_sparse() {
        measure_footprint(
            FootprintKernel::Generic,
            FootprintStorage::Sparse,
            FootprintLayout::Interleaved,
        );
    }
}
