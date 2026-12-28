//! Shared fixtures for the specialised `Atom` contraction kernels.

use std::fs;
use std::sync::OnceLock;

use symbolica::atom::Atom;
use symbolica::{function, parse, symbol};

use crate::contraction::Contract;
use crate::structure::abstract_index::AbstractIndex;
use crate::structure::representation;
use crate::structure::representation::{
    Euclidean, LibraryRep, LibrarySlot, Lorentz, Minkowski, REPS, RepName,
};
use crate::structure::slot::IsAbstractSlot;
use crate::structure::{
    Canonicalized, HasStructure, MergeInfo, OrderedStructure, StructureContract, TensorStructure,
};
use crate::tensors::data::{DataTensor, DenseTensor, SetTensorData};

pub(super) type TestSlot = LibrarySlot<AbstractIndex>;
pub(super) type TestTensor = DataTensor<Atom, OrderedStructure>;

pub(super) fn euclidean(dim: usize, label: usize) -> TestSlot {
    Euclidean {}.new_slot(dim, label).to_lib()
}

pub(super) fn minkowski(dim: usize, label: usize) -> TestSlot {
    representation::initialize();
    Minkowski {}.new_slot(dim, label).to_lib()
}

pub(super) fn lorentz(dim: usize, label: usize) -> TestSlot {
    Lorentz {}.new_slot(dim, label).to_lib()
}

/// Contraction signs of [`custom_gapped_metric`]: negative components are
/// separated by gaps, so signs must follow absolute positions.
pub(super) fn custom_metric_sign(index: usize) -> bool {
    index == 1 || index == 3
}

/// A self-dual representation with the signs of [`custom_metric_sign`].
pub(super) fn custom_gapped_metric() -> LibraryRep {
    static METRIC: OnceLock<LibraryRep> = OnceLock::new();
    *METRIC.get_or_init(|| {
        representation::initialize();
        REPS.write()
            .unwrap()
            .new_inline_metric("grouped_single_custom::metric", custom_metric_sign)
            .unwrap()
    })
}

pub(super) fn custom_metric(dim: usize, label: usize) -> TestSlot {
    custom_gapped_metric().new_slot(dim, label)
}

pub(super) fn structure(slots: &[TestSlot]) -> OrderedStructure {
    Canonicalized::from_iter(slots.iter().copied()).into_canonical()
}

/// Factorised symbolic component that vanishes on a sparse pattern.
pub(super) fn symbolic_component(seed: usize, flat: usize) -> Atom {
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

pub(super) fn dense_tensor(
    slots: &[TestSlot],
    component: impl Fn(usize) -> Atom,
) -> DenseTensor<Atom, OrderedStructure> {
    let structure = structure(slots);
    let data = (0..structure.size().unwrap()).map(component).collect();
    DenseTensor { data, structure }
}

/// Dense and sparse storage of the same components; the sparse copy also
/// keeps an explicitly stored zero next to absent entries.
pub(super) fn storage_variants(dense: &DenseTensor<Atom, OrderedStructure>) -> [TestTensor; 2] {
    let mut sparse = dense.to_sparse();
    if let Some(flat) = dense.data.iter().position(|value| *value == Atom::Zero) {
        sparse.set_flat(flat.into(), Atom::Zero).unwrap();
    }
    [DataTensor::Dense(dense.clone()), DataTensor::Sparse(sparse)]
}

/// Converts any storage to dense storage with explicit zeros.
pub(super) fn densified(tensor: &TestTensor) -> TestTensor {
    match tensor {
        DataTensor::Dense(dense) => DataTensor::Dense(dense.clone()),
        DataTensor::Sparse(sparse) => DataTensor::Dense(sparse.to_dense()),
    }
}

/// Generic dense--dense contraction of the densified operands, whose metric
/// signs follow absolute positions for every representation.
pub(super) fn dense_reference(left: &TestTensor, right: &TestTensor) -> Vec<Atom> {
    densified(left)
        .contract(&densified(right))
        .unwrap()
        .to_bare_dense()
        .data
}

/// Merge order of two operands without the partition payload.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum MergeOrder {
    FirstBeforeSecond,
    SecondBeforeFirst,
    Interleaved,
}

pub(super) fn merge_order(left: &TestTensor, right: &TestTensor) -> MergeOrder {
    match left.structure().merge(right.structure()).unwrap().3 {
        MergeInfo::FirstBeforeSecond => MergeOrder::FirstBeforeSecond,
        MergeInfo::SecondBeforeFirst => MergeOrder::SecondBeforeFirst,
        MergeInfo::Interleaved(_) => MergeOrder::Interleaved,
    }
}

pub(super) fn peak_resident_kib() -> u64 {
    let status = fs::read_to_string("/proc/self/status").unwrap_or_default();
    status
        .lines()
        .find_map(|line| line.strip_prefix("VmHWM:"))
        .and_then(|value| value.trim().trim_end_matches("kB").trim().parse().ok())
        .unwrap_or(0)
}
