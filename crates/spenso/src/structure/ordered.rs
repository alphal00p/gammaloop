use linnet::{
    half_edge::{
        subgraph::{ModifySubSet, SubSetLike, subset::SubSet},
        swap::Swap,
    },
    permutation::Permutation,
};
use std::cmp::Ordering;
use std::hash::Hash;
use tabled::{builder::Builder, settings::Style};

use crate::structure::SlotIndex;
#[cfg(feature = "symbolica")]
use crate::{
    structure::{ExpandedCoefficent, FlatIndex, ToSymbolic, slot::ParseableAind},
    tensors::{data::DenseTensor, parametric::TensorCoefficient},
};
#[cfg(feature = "symbolica")]
use symbolica_utils::IntoSymbol;

#[cfg(feature = "symbolica")]
use eyre::Result;

#[cfg(feature = "symbolica")]
use symbolica::atom::{Atom, FunctionBuilder, Symbol};

use super::{
    CanonicalLayout, Canonicalized, MergeInfo, NamedStructure, PendingIndexPermutation, Reindexed,
    ScalarStructure, SmartShadowStructure, StructureContract, StructureError, TensorIdentity,
    TensorStructure,
    abstract_index::AbstractIndex,
    dimension::Dimension,
    representation::{LibraryRep, RepName, Representation},
    slot::{AbsInd, DualSlotTo, DummyAind, IsAbstractSlot, Slot},
};
#[cfg(not(feature = "symbolica"))]
use serde::{Deserialize, Serialize};

#[derive(Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
#[cfg_attr(not(feature = "symbolica"), derive(Serialize, Deserialize))]
#[cfg_attr(
    feature = "symbolica",
    trait_decode(trait = symbolica::state::HasStateMap),
)]
pub struct OrderedStructure<R: RepName = LibraryRep, Aind = AbstractIndex> {
    pub(crate) structure: Vec<Slot<R, Aind>>,
    dual_start: usize,
    base_start: usize,
    // permutation: Option<Permutation>,
}

impl<R: Hash + RepName, Aind: Hash> Hash for OrderedStructure<R, Aind> {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.structure.hash(state);
    }
}

impl<R: PartialEq + RepName, Aind: PartialEq> PartialEq for OrderedStructure<R, Aind> {
    fn eq(&self, other: &Self) -> bool {
        let len = self.structure.len();

        self.structure == other.structure
            && ((self.dual_start >= len && other.dual_start >= len)
                || (self.dual_start == other.dual_start))
            && ((self.base_start >= len && other.base_start >= len)
                || (self.base_start == other.base_start))
    }
}
impl<R: Eq + RepName, Aind: Eq> Eq for OrderedStructure<R, Aind> {}

impl super::IndexedStructure {
    /// Return the explicitly indexed slots in their declared logical order.
    pub fn logical_slots(&self) -> Vec<Slot<LibraryRep, AbstractIndex>> {
        self.layout()
            .canonical_to_logical(&self.canonical().structure)
    }

    /// Project index metadata to the partial interface without changing storage order.
    /// This neither allocates indices nor rewrites any symbolic payload.
    pub fn into_partial(self) -> super::partial::PartialStructure {
        self.map_canonical(|structure| OrderedStructure {
            structure: structure
                .structure
                .into_iter()
                .map(|slot| {
                    slot.rep()
                        .slot(super::partial::PartialIndex::Explicit(slot.aind))
                })
                .collect(),
            dual_start: structure.dual_start,
            base_start: structure.base_start,
        })
    }
}

impl TryFrom<super::partial::PartialStructure> for super::IndexedStructure {
    type Error = StructureError;

    fn try_from(value: super::partial::PartialStructure) -> Result<Self, Self::Error> {
        use super::partial::PartialIndex;

        let mut slots = Vec::with_capacity(value.canonical().order());
        for (axis, slot) in value.canonical().external_structure_iter().enumerate() {
            let PartialIndex::Explicit(index) = slot.aind else {
                return Err(StructureError::ExpectedExplicitSlot { axis });
            };
            let unscoped = index;
            #[cfg(feature = "symbolica")]
            let unscoped = {
                let mut index = unscoped;
                while let AbstractIndex::Scoped(scope) = index {
                    index = scope.index();
                }
                index
            };
            if matches!(unscoped, AbstractIndex::Open { .. }) {
                return Err(StructureError::ExpectedExplicitSlot { axis });
            }
            slots.push(slot.rep().slot(index));
        }
        // Removing the Explicit enum wrapper does not change the established
        // canonical order. Keep both ordering stages verbatim; do not sort an
        // admitted layout again.
        Ok(value.map_canonical(|structure| OrderedStructure {
            structure: slots,
            dual_start: structure.dual_start,
            base_start: structure.base_start,
        }))
    }
}

impl<R: RepName, Aind> super::ApplyPendingIndexPermutation for OrderedStructure<R, Aind> {
    type Output = Self;

    fn apply_pending_index_permutation(self, _pending: &PendingIndexPermutation) -> Self::Output {
        // The former structure-level path printed original and dummy slots while
        // building identity bridges. Target metadata is now already canonical;
        // payload-specific implementations own any bridge construction.
        // Representation-order changes remain input-boundary history in CanonicalLayout.
        self
    }
}

impl<R: RepName<Dual = R>, Aind: AbsInd + DummyAind> TensorIdentity for OrderedStructure<R, Aind> {
    type Id = Self;
    type IdSlot = Slot<R, Aind>;

    fn id(i: Slot<R, Aind>, j: Slot<R, Aind>) -> Self::Id {
        if i.dim() == j.dim() {
            OrderedStructure::new(vec![i, j]).into_canonical()
        } else {
            panic!("Not same dimension for ID")
        }
    }
}

impl<R: RepName<Dual = R>, Aind: AbsInd> TensorStructure for OrderedStructure<R, Aind> {
    type Slot = Slot<R, Aind>;
    type Indexed = Self;
    // type R = PhysicalReps;
    //
    // fn id(i: Self::Slot, j: Self::Slot) -> Self::Indexed {
    //     if i.dim() == j.dim() {
    //         OrderedStructure::new(vec![i, j]).into_canonical()
    //     } else {
    //         panic!("Not same dimension for ID")
    //     }
    // }
    //
    fn is_fully_self_dual(&self) -> bool {
        self.base_start >= self.structure.len()
    }

    fn reindex_storage(self, indices: &[Aind]) -> Result<Reindexed<Self::Indexed>, StructureError> {
        if self.structure.len() != indices.len() {
            return Err(StructureError::WrongNumberOfArguments(
                self.structure.len(),
                indices.len(),
            ));
        }

        let source = self.structure.clone();
        let canonicalized = self
            .into_iter()
            .zip(indices)
            .map(|(s, index)| s.reindex(*index))
            .collect::<Canonicalized<Self>>();
        let (target, layout) = canonicalized.into_parts();
        if !layout.representation_is_identity() {
            return Err(StructureError::InvalidIndexPermutation(
                "reindexing changed representation order".to_string(),
            ));
        }
        let pending = PendingIndexPermutation::checked(
            &source,
            &target.structure,
            layout.into_index_permutation(),
        )?;
        Ok(Reindexed::from_parts(target, pending))
    }

    fn dual(self) -> Self {
        self.into_iter()
            .map(|s| s.dual())
            .collect::<Canonicalized<_>>()
            .into_canonical()
    }
    fn external_reps_iter(
        &self,
    ) -> impl Iterator<Item = Representation<<Self::Slot as IsAbstractSlot>::R>> {
        self.structure.iter().map(|s| s.rep())
    }

    fn external_indices_iter(&self) -> impl Iterator<Item = Aind> {
        self.structure.iter().map(|s| s.aind())
    }

    fn external_structure_iter(&self) -> impl Iterator<Item = Self::Slot> {
        self.structure.iter().cloned()
    }

    fn external_dims_iter(&self) -> impl Iterator<Item = Dimension> {
        self.structure.iter().map(|s| s.dim())
    }

    fn order(&self) -> usize {
        self.structure.len()
    }

    fn get_slot(&self, i: impl Into<SlotIndex>) -> Option<Slot<R, Aind>> {
        self.structure.get(i.into().0).cloned()
    }

    fn get_rep(
        &self,
        i: impl Into<SlotIndex>,
    ) -> Option<Representation<<Self::Slot as IsAbstractSlot>::R>> {
        self.structure.get(i.into().0).map(|s| s.rep())
    }

    fn get_dim(&self, i: impl Into<SlotIndex>) -> Option<Dimension> {
        self.structure.get(i.into().0).map(|s| s.dim())
    }

    fn get_aind(&self, i: impl Into<SlotIndex>) -> Option<Aind> {
        self.structure.get(i.into().0).map(|s| s.aind())
    }
}

impl<R: RepName, Aind> Default for OrderedStructure<R, Aind> {
    fn default() -> Self {
        Self {
            structure: vec![],
            base_start: usize::MAX,
            dual_start: usize::MAX,
        }
    }
}

impl<R: RepName, Aind> OrderedStructure<R, Aind> {
    /// Collects canonically ordered slots without sorting or recording axis history.
    ///
    /// The producer must supply slots in nondecreasing canonical [`Slot`] order:
    /// representation kind and orientation, then dimension, then abstract index.
    /// Self-dual representations must precede base representations, which must
    /// precede dual representations, as in [`LibraryRep`]'s order. This constructor
    /// relies on the producer's structural algorithm to establish that order;
    /// it does not validate it. Every supplied occurrence is retained, including
    /// duplicates. Partition boundaries are established while appending slots.
    ///
    /// ```
    /// use spenso::structure::OrderedStructure;
    /// use spenso::structure::representation::{Euclidean, RepName};
    ///
    /// let i = Euclidean {}.new_slot(3, 1);
    /// let j = Euclidean {}.new_slot(3, 2);
    /// let structure = OrderedStructure::<Euclidean>::from_sorted_slots([i, i, j]);
    /// assert_eq!(structure.self_dual_slice(), [i, i, j]);
    /// assert!(structure.base_slice().is_empty());
    /// assert!(structure.dual_slice().is_empty());
    /// ```
    #[must_use]
    pub fn from_sorted_slots(slots: impl IntoIterator<Item = Slot<R, Aind>>) -> Self {
        let slots = slots.into_iter();
        let mut result = Self {
            structure: Vec::with_capacity(slots.size_hint().0),
            ..Self::default()
        };
        for slot in slots {
            if !slot.rep.rep.is_self_dual() {
                if result.base_start == usize::MAX {
                    result.base_start = result.structure.len();
                }
                if result.dual_start == usize::MAX && slot.rep.rep.is_dual() {
                    result.dual_start = result.structure.len();
                }
            }
            result.structure.push(slot);
        }
        result
    }
}

// impl From<Vec<PhysicalSlots>> for VecStructure {
//     fn from(value: Vec<PhysicalSlots>) -> Self {
//         VecStructure { structure: value }
//     }
// }

impl<R: RepName, Aind: AbsInd> OrderedStructure<R, Aind> {
    // Keep representation and index ordering separate so admission records both
    // axis mappings. Scratch orders become history only when constructing a layout.
    fn canonicalize(&mut self) -> (Vec<usize>, Vec<usize>) {
        let mut representation_order: Vec<_> = (0..self.structure.len()).collect();
        representation_order.sort_by_key(|&position| self.structure[position].rep);
        self.reorder_slots(&representation_order);
        self.update_partitions();

        let mut index_order: Vec<_> = (0..self.structure.len()).collect();
        index_order.sort_by_key(|&position| &self.structure[position]);
        self.reorder_slots(&index_order);
        (representation_order, index_order)
    }

    // The position list is a sorted permutation of 0..len produced above, with
    // source positions indexed by destination. Swapping consecutive positions
    // around each cycle applies it without constructing its inverse mapping.
    fn reorder_slots(&mut self, positions: &[usize]) {
        let Some(first_moved) = positions
            .iter()
            .enumerate()
            .position(|(position, &source)| position != source)
        else {
            return;
        };
        let mut visited = vec![false; positions.len()];
        for start in first_moved..positions.len() {
            if visited[start] {
                continue;
            }
            let mut current = start;
            visited[current] = true;
            let mut next = positions[current];
            while next != start {
                self.structure.swap(current, next);
                current = next;
                visited[current] = true;
                next = positions[current];
            }
        }
    }

    fn update_partitions(&mut self) {
        self.base_start = self
            .structure
            .iter()
            .position(|slot| !slot.rep.rep.is_self_dual())
            .unwrap_or(usize::MAX);
        self.dual_start = self
            .structure
            .iter()
            .position(|slot| slot.rep.rep.is_dual() && !slot.rep.rep.is_self_dual())
            .unwrap_or(usize::MAX);
    }

    pub fn dual_slice(&self) -> &[Slot<R, Aind>] {
        if self.dual_start >= self.structure.len() {
            &self.structure[0..0]
        } else {
            &self.structure[self.dual_start..]
        }
    }

    pub fn base_slice(&self) -> &[Slot<R, Aind>] {
        if self.base_start >= self.structure.len() {
            &self.structure[0..0]
        } else if self.dual_start >= self.structure.len() {
            &self.structure[self.base_start..]
        } else {
            &self.structure[self.base_start..self.dual_start]
        }
    }

    pub fn self_dual_slice(&self) -> &[Slot<R, Aind>] {
        &self.structure[..self.n_self_dual()]
    }

    pub fn n_self_dual(&self) -> usize {
        if self.base_start >= self.structure.len() {
            self.structure.len()
        } else {
            self.base_start
        }
    }

    pub fn n_base(&self) -> usize {
        if self.base_start >= self.structure.len() {
            0
        } else if self.dual_start >= self.structure.len() {
            self.structure.len() - self.base_start
        } else {
            self.dual_start - self.base_start
        }
    }

    pub fn n_dual(&self) -> usize {
        if self.dual_start >= self.structure.len() {
            0
        } else {
            self.structure.len() - self.dual_start
        }
    }

    // pub fn from_iter<S: RepName, T: IntoIterator<Item = Slot<S, Aind>>>(
    //     iter: T,
    // ) -> Canonicalized<Self>
    // where
    //     R: From<S>,
    // {
    //     let structure: Vec<Slot<R, Aind>> = iter.into_iter().map(|a| a.cast()).collect();
    //     Canonicalized::from(structure)
    // }
}

impl<S: RepName, R: From<S> + RepName, Aind: AbsInd> FromIterator<Slot<S, Aind>>
    for Canonicalized<OrderedStructure<R, Aind>>
{
    fn from_iter<T: IntoIterator<Item = Slot<S, Aind>>>(iter: T) -> Self {
        let structure: Vec<Slot<R, Aind>> = iter.into_iter().map(|a| a.cast()).collect();
        Canonicalized::from(structure)
    }
}

impl<R: RepName, Aind: AbsInd> From<Vec<Slot<R, Aind>>>
    for Canonicalized<OrderedStructure<R, Aind>>
{
    fn from(structure: Vec<Slot<R, Aind>>) -> Self {
        let mut canonical = OrderedStructure {
            structure,
            ..OrderedStructure::default()
        };
        let (representation_order, index_order) = canonical.canonicalize();

        Canonicalized::from_parts(
            canonical,
            CanonicalLayout::from_permutations(
                Permutation::from_inv(representation_order),
                Permutation::from_inv(index_order),
            ),
        )
    }
}

impl<R: RepName, Aind> IntoIterator for OrderedStructure<R, Aind> {
    type Item = Slot<R, Aind>;
    type IntoIter = std::vec::IntoIter<Slot<R, Aind>>;
    fn into_iter(self) -> std::vec::IntoIter<Slot<R, Aind>> {
        self.structure.into_iter()
    }
}

impl<'a, R: RepName, Aind> IntoIterator for &'a OrderedStructure<R, Aind> {
    type Item = &'a Slot<R, Aind>;
    type IntoIter = std::slice::Iter<'a, Slot<R, Aind>>;
    fn into_iter(self) -> std::slice::Iter<'a, Slot<R, Aind>> {
        self.structure.iter()
    }
}

impl<'a, R: RepName, Aind> IntoIterator for &'a mut OrderedStructure<R, Aind> {
    type Item = &'a mut Slot<R, Aind>;
    type IntoIter = std::slice::IterMut<'a, Slot<R, Aind>>;
    fn into_iter(self) -> std::slice::IterMut<'a, Slot<R, Aind>> {
        self.structure.iter_mut()
    }
}

impl<R: RepName, Aind: AbsInd> OrderedStructure<R, Aind> {
    /// Canonicalizes an unsorted external-slot list.
    ///
    /// The returned [`Canonicalized`] contains the finalized structure and
    /// the representation/index permutations used to reach its external-slot
    /// order. Tensor component data must be supplied in that finalized order or
    /// permuted with the recorded mappings; constructing a [`DenseTensor`] with
    /// `from_storage_data` and `.into_canonical()` does not reorder the component
    /// vector.
    ///
    /// [`DenseTensor`]: crate::tensors::data::DenseTensor
    pub fn new(structure: Vec<Slot<R, Aind>>) -> Canonicalized<Self> {
        Canonicalized::from(structure)
    }

    /// Merges already selected free-slot occurrences into a canonical result.
    ///
    /// This retains every supplied occurrence, including matching slots and
    /// same-oriented duplicates; it never infers a contraction. Stable sorting
    /// first groups representations and then orders full slots, exactly as at
    /// admission. The result owns its canonical axes and records no history of
    /// the supplied slot order.
    /// This operation does not reorder any associated tensor component data.
    ///
    /// ```
    /// use spenso::structure::OrderedStructure;
    /// use spenso::structure::representation::{Euclidean, RepName};
    ///
    /// let i = Euclidean {}.new_slot(3, 1);
    /// let j = Euclidean {}.new_slot(3, 2);
    /// let merged = OrderedStructure::<Euclidean>::merge_slots([j, i, i]);
    /// assert_eq!(merged.self_dual_slice(), [i, i, j]);
    /// ```
    #[must_use]
    pub fn merge_slots(slots: impl IntoIterator<Item = Slot<R, Aind>>) -> Self {
        let mut result = Self {
            structure: slots.into_iter().collect(),
            ..Self::default()
        };
        let _ = result.canonicalize();
        result
    }

    /// Keeps the specified canonical-storage positions and merges their occurrences.
    ///
    /// Positions identify axes to keep, not remove, and their supplied order
    /// determines stable ties before canonical sorting. Repeated positions retain
    /// repeated occurrences. No contraction or matching is inferred.
    ///
    /// # Panics
    ///
    /// Panics if a selected position is outside this structure's canonical storage.
    ///
    /// ```
    /// use spenso::structure::{OrderedStructure, SlotIndex};
    /// use spenso::structure::representation::{Euclidean, RepName};
    ///
    /// let i = Euclidean {}.new_slot(3, 1);
    /// let j = Euclidean {}.new_slot(3, 2);
    /// let source = OrderedStructure::<Euclidean>::new(vec![j, i]).into_canonical();
    /// assert_eq!(source.select([SlotIndex(0)]).self_dual_slice(), [i]);
    /// ```
    #[must_use]
    pub fn select(&self, positions: impl IntoIterator<Item = SlotIndex>) -> Self {
        Self::merge_slots(
            positions
                .into_iter()
                .map(|position| self.structure[position.0]),
        )
    }

    /// Merges selected free occurrences from two canonical structures.
    ///
    /// Both selections name positions to keep in their operand's canonical
    /// storage. Left occurrences precede right occurrences before the stable
    /// two-stage sort. Matching slots and same-oriented duplicates remain free;
    /// the caller owns the contraction selection. No input-order maps are stored.
    ///
    /// # Panics
    ///
    /// Panics if a selected position is outside its operand's canonical storage.
    ///
    /// ```
    /// use spenso::structure::{OrderedStructure, SlotIndex};
    /// use spenso::structure::representation::{Euclidean, RepName};
    ///
    /// let i = Euclidean {}.new_slot(3, 1);
    /// let left = OrderedStructure::<Euclidean>::new(vec![i]).into_canonical();
    /// let right = OrderedStructure::<Euclidean>::new(vec![i]).into_canonical();
    /// let merged = left.merge_selected(&right, [SlotIndex(0)], [SlotIndex(0)]);
    /// assert_eq!(merged.self_dual_slice(), [i, i]);
    /// ```
    #[must_use]
    pub fn merge_selected(
        &self,
        other: &Self,
        left_positions: impl IntoIterator<Item = SlotIndex>,
        right_positions: impl IntoIterator<Item = SlotIndex>,
    ) -> Self {
        let left = left_positions
            .into_iter()
            .map(|position| self.structure[position.0]);
        let right = right_positions
            .into_iter()
            .map(|position| other.structure[position.0]);
        Self::merge_slots(left.chain(right))
    }

    pub fn to_named<N, A>(self, name: N, args: Option<A>) -> NamedStructure<N, A, R, Aind> {
        NamedStructure {
            structure: self,
            global_name: Some(name),
            additional_args: args,
        }
    }

    pub fn empty() -> Self {
        Self::default()
    }
}

impl<N, A, R: RepName, Aind> From<NamedStructure<N, A, R, Aind>> for OrderedStructure<R, Aind> {
    fn from(structure: NamedStructure<N, A, R, Aind>) -> Self {
        structure.structure
    }
}

impl<N, A, R: RepName, Aind: AbsInd> From<SmartShadowStructure<N, A, R, Aind>>
    for OrderedStructure<R, Aind>
{
    fn from(structure: SmartShadowStructure<N, A, R, Aind>) -> Self {
        structure.structure
    }
}

impl<R: RepName, Aind> From<OrderedStructure<R, Aind>> for Vec<Slot<R, Aind>> {
    fn from(structure: OrderedStructure<R, Aind>) -> Self {
        structure.structure
    }
}

// const IDPRINTER: Lazy<BlockId<char>> = Lazy::new(|| BlockId::new(Alphabet::alphanumeric(), 1, 1));

impl<R: RepName, Aind: AbsInd> std::fmt::Display for OrderedStructure<R, Aind> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut table = Builder::new();

        table.push_record(&["".to_string()]);
        for item in self.structure.iter() {
            if item.rep.rep.is_self_dual() {
                table.push_record(&[item.rep.to_string(), format!("{}", item.aind)]);
            } else if item.rep.rep.is_base() {
                table.push_record(&[item.rep.to_string(), format!("{:+}", item.aind)]);
            } else {
                table.push_record(&[item.rep.to_string(), format!("{:-}", item.aind)]);
            }
        }
        writeln!(f)?;
        table.build().with(Style::rounded()).fmt(f)
    }
}

impl<R: RepName, Aind: AbsInd> std::fmt::Debug for OrderedStructure<R, Aind> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut table = Builder::new();

        table.push_record(&[
            "OrderedStructure".to_string(),
            format!("base_start:{}", self.base_start),
            format!("dual_start:{}", self.dual_start),
        ]);
        for (index, item) in self.structure.iter().enumerate() {
            table.push_record(&[
                index.to_string(),
                format!("{:?}", item.rep.rep),
                format!("{:?}", item.rep.dim),
                format!("{:?}", item.aind),
            ]);
        }
        writeln!(f)?;
        write!(f, "{}", table.build().with(Style::rounded()))
    }
}

impl<R: RepName, Aind: AbsInd> ScalarStructure for OrderedStructure<R, Aind> {
    fn scalar_structure() -> Self {
        Self::default()
    }
}

#[cfg(feature = "symbolica")]
impl<R: RepName<Dual = R>, Aind: AbsInd + ParseableAind> ToSymbolic for OrderedStructure<R, Aind> {
    fn concrete_atom(&self, id: FlatIndex) -> ExpandedCoefficent<()> {
        ExpandedCoefficent {
            name: None,
            index: self.component_label(None, id).unwrap(),
            args: None,
        }
    }

    fn to_dense_labeled<T>(
        self,
        index_to_atom: impl Fn(&Self, FlatIndex) -> T,
    ) -> Result<DenseTensor<Atom, Self>>
    where
        Self: Sized,
        T: TensorCoefficient,
    {
        let mut data = vec![];
        for index in 0..self.size()? {
            data.push(index_to_atom(&self, index.into()).to_atom().unwrap());
        }

        Ok(DenseTensor {
            data,
            structure: self,
        })
    }

    fn to_dense_labeled_complex<T>(
        self,
        index_to_atom: impl Fn(&Self, FlatIndex) -> T,
    ) -> Result<DenseTensor<Atom, Self>>
    where
        Self: Sized,
        T: TensorCoefficient,
    {
        let mut data = vec![];
        for index in 0..self.size()? {
            let re = index_to_atom(&self, index.into()).to_atom_re().unwrap();
            let im = index_to_atom(&self, index.into()).to_atom_im().unwrap();
            let i = Atom::i();
            data.push(&re + i * &im);
        }

        Ok(DenseTensor {
            data,
            structure: self,
        })
    }

    fn to_symbolic_with(&self, name: Symbol, args: &[Atom], perm: Option<Permutation>) -> Atom {
        let mut slots = self
            .external_structure_iter()
            .map(|slot| slot.to_atom())
            .collect::<Vec<_>>();
        if let Some(p) = perm {
            p.apply_slice_in_place(&mut slots);
        }
        FunctionBuilder::new(name.ref_into_symbol())
            .add_args(args)
            .add_args(&slots)
            .finish()
    }
}

impl<R: RepName<Dual = R>, Aind: AbsInd> StructureContract for OrderedStructure<R, Aind> {
    fn trace(&mut self, i: usize, j: usize) {
        if i < j {
            self.trace(j, i);
            return;
        }
        let a = self.structure.remove(i);
        let b = self.structure.remove(j);
        assert!(a.matches(&b), "cannot trace unmatched slots {a} and {b}");
        // Each removed slot in front of a partition moves that partition's start down.
        for start in [&mut self.base_start, &mut self.dual_start] {
            if *start != usize::MAX {
                *start -= usize::from(j < *start) + usize::from(i < *start);
            }
        }
    }

    fn trace_out(&mut self) {
        while let Some([i, j]) = self.traces().first().copied() {
            self.trace(i, j);
        }
    }

    fn merge(
        &self,
        other: &Self,
    ) -> Result<(Self, SubSet<SlotIndex>, SubSet<SlotIndex>, MergeInfo), StructureError> {
        // println!("Merge called with self: {} and other: {}", self, other);
        debug_assert!(
            self.self_dual_slice().windows(3).all(|w| w[0] <= w[1]
                && w[1] <= w[2]
                && !(w[0].matches(&w[1]) && w[1].matches(&w[2]))),
            "Input vector 'self' to merge must be sorted in self dual part: {:?}",
            self.self_dual_slice()
        );
        debug_assert!(
            self.dual_slice().windows(2).all(|w| w[0] < w[1]),
            "Input vector 'self' to merge must be sorted in dual part: {:?}",
            self.dual_slice()
        );
        debug_assert!(
            self.base_slice().windows(2).all(|w| w[0] < w[1]),
            "Input vector 'self' to merge must be sorted in base part: {:?}",
            self.base_slice()
        );

        debug_assert!(
            other.self_dual_slice().windows(3).all(|w| w[0] <= w[1]
                && w[1] <= w[2]
                && !(w[0].matches(&w[1]) && w[1].matches(&w[2]))),
            "Input vector 'other' to merge must be sorted in self dual part: {:?}",
            other.self_dual_slice()
        );
        debug_assert!(
            other.dual_slice().windows(2).all(|w| w[0] < w[1]),
            "Input vector 'other' to merge must be sorted in dual part: {:?}",
            other.dual_slice()
        );
        debug_assert!(
            other.base_slice().windows(2).all(|w| w[0] < w[1]),
            "Input vector 'other' to merge must be sorted in base part: {:?}",
            other.base_slice()
        );

        let mut common_indices_self = SubSet::empty(self.order());
        let mut common_indices_other = SubSet::empty(other.order());

        if self.is_scalar() || other.is_scalar() {
            // If either is empty, there are no common slots
            if self.is_scalar() {
                return Ok((
                    other.clone(),
                    common_indices_self,
                    common_indices_other,
                    MergeInfo::SecondBeforeFirst,
                ));
            } else {
                return Ok((
                    self.clone(),
                    common_indices_self,
                    common_indices_other,
                    MergeInfo::FirstBeforeSecond,
                ));
            }
        }

        let mut partition: SubSet<SlotIndex> = SubSet::empty(0); // For interleaved mergeinfo
        // partition.reserve(self.order() + other.order());

        let mut i = 0;
        let mut j = 0;

        // Merge self dual parts:

        let mut resulting_structure = Vec::new();

        while i < self.n_self_dual() && j < other.n_self_dual() {
            match self.structure[i].cmp(&other.structure[j]) {
                std::cmp::Ordering::Less => {
                    resulting_structure.push(self.structure[i]);
                    partition.push(true);
                    i += 1;
                }
                std::cmp::Ordering::Greater => {
                    resulting_structure.push(other.structure[j]);
                    partition.push(false);
                    j += 1;
                }
                std::cmp::Ordering::Equal => {
                    if self.structure[i].matches(&other.structure[j]) {
                        // Common item
                        common_indices_self.add(SlotIndex(i)); //, true); // Set bit for index in first vector
                        common_indices_other.add(SlotIndex(j)); // Set bit for index in second vector
                        i += 1;
                        j += 1;
                        continue; // Skip transition check for common items since they're not added to result_non_common
                    } else {
                        panic!("Matching and equal items must be identical")
                    }
                }
            }
        }

        while i < self.n_self_dual() {
            resulting_structure.push(self.structure[i]);
            partition.push(true);
            i += 1;
        }

        while j < other.n_self_dual() {
            resulting_structure.push(other.structure[j]);
            partition.push(false);
            j += 1;
        }

        let base_start = partition.len().0;

        //Merge base with dual

        let mut ibase = 0;
        let mut idual = 0;
        let mut jbase = 0;
        let mut jdual = 0;

        let snbase = self.n_base();
        let onbase = other.n_base();

        let find_match_in_duals = |base_slot: &Slot<R, Aind>,
                                   base_slot_index: usize,
                                   common_indices_base: &mut SubSet<SlotIndex>,
                                   dual_structure: &Self,
                                   dual_cursor: &mut usize,
                                   common_indices_dual: &mut SubSet<SlotIndex>,
                                   dual_offset: usize|
         -> bool {
            let mut found_match = false;
            let dual_count = dual_structure.n_dual();

            // println!("dual_count: {}", dual_count);
            // println!("dual_cursor: {}", dual_cursor);
            while *dual_cursor < dual_count {
                let dual_slot_index = dual_offset + *dual_cursor;
                let dual_slot = &dual_structure.structure[dual_slot_index];
                // println!("{}vs{}", base_slot, dual_slot);
                match base_slot.match_cmp(dual_slot) {
                    std::cmp::Ordering::Less => {
                        // print!("less");
                        break;
                    }
                    std::cmp::Ordering::Greater => {
                        // print!("more");
                        *dual_cursor += 1;
                    }
                    std::cmp::Ordering::Equal => {
                        if base_slot.matches(dual_slot) {
                            common_indices_base.add(SlotIndex(base_slot_index));
                            common_indices_dual.add(SlotIndex(dual_slot_index));
                            found_match = true;
                            *dual_cursor += 1;
                            break;
                        } else {
                            // return Err(StructureError::SlotError(SlotError));
                            panic!("Matching and equal items must be identical");
                        }
                    }
                }
            }
            found_match
        };

        while ibase < snbase && jbase < onbase {
            match self.structure[i + ibase].cmp(&other.structure[j + jbase]) {
                std::cmp::Ordering::Less => {
                    let base_slot = &self.structure[i + ibase];
                    let found_match = find_match_in_duals(
                        base_slot,
                        i + ibase,
                        &mut common_indices_self,
                        other,
                        &mut jdual,
                        &mut common_indices_other,
                        j + onbase,
                    );
                    if !found_match {
                        resulting_structure.push(*base_slot);
                        partition.push(true);
                    }
                    ibase += 1;
                }
                std::cmp::Ordering::Greater => {
                    let base_slot = &other.structure[j + jbase];
                    let found_match = find_match_in_duals(
                        base_slot,
                        j + jbase,
                        &mut common_indices_other,
                        self,
                        &mut idual,
                        &mut common_indices_self,
                        i + snbase,
                    );
                    if !found_match {
                        resulting_structure.push(*base_slot);
                        partition.push(false);
                    }
                    jbase += 1;
                }
                std::cmp::Ordering::Equal => {
                    panic!(
                        "cannot merge ordered structures with equal base slots at self[{left}] and other[{right}]: {slot}\nself: {self:?}\nother: {other:?}",
                        left = i + ibase,
                        right = j + jbase,
                        slot = self.structure[i + ibase],
                    )
                }
            }
        }

        while ibase < snbase {
            let base_slot = &self.structure[i + ibase];
            let found_match = find_match_in_duals(
                base_slot,
                i + ibase,
                &mut common_indices_self,
                other,
                &mut jdual,
                &mut common_indices_other,
                j + onbase,
            );
            if !found_match {
                resulting_structure.push(*base_slot);
                partition.push(true);
            }
            ibase += 1;
        }

        while jbase < onbase {
            let base_slot = &other.structure[j + jbase];
            let found_match = find_match_in_duals(
                base_slot,
                j + jbase,
                &mut common_indices_other,
                self,
                &mut idual,
                &mut common_indices_self,
                i + snbase,
            );
            if !found_match {
                resulting_structure.push(*base_slot);
                partition.push(false);
            }
            jbase += 1;
        }

        let dual_start = partition.len().0;

        let mut idual = 0;
        let mut jdual = 0;

        while idual < self.n_dual() && jdual < other.n_dual() {
            match self.structure[i + ibase + idual].cmp(&other.structure[j + jbase + jdual]) {
                Ordering::Less => {
                    if !common_indices_self[SlotIndex(i + ibase + idual)] {
                        resulting_structure.push(self.structure[i + ibase + idual]);
                        partition.push(true);
                    }
                    idual += 1;
                }
                Ordering::Greater => {
                    if !common_indices_other[SlotIndex(j + jbase + jdual)] {
                        resulting_structure.push(other.structure[j + jbase + jdual]);
                        partition.push(false);
                    }
                    jdual += 1;
                }
                Ordering::Equal => {
                    panic!(
                        "cannot merge ordered structures with equal dual slots at self[{left}] and other[{right}]: {slot}\nself: {self:?}\nother: {other:?}",
                        left = i + ibase + idual,
                        right = j + jbase + jdual,
                        slot = self.structure[i + ibase + idual],
                    )
                }
            }
        }

        while idual < self.n_dual() {
            if !common_indices_self[SlotIndex(i + ibase + idual)] {
                resulting_structure.push(self.structure[i + ibase + idual]);
                partition.push(true);
            }
            idual += 1;
        }

        while jdual < other.n_dual() {
            if !common_indices_other[SlotIndex(j + jbase + jdual)] {
                resulting_structure.push(other.structure[j + jbase + jdual]);
                partition.push(false);
            }
            jdual += 1;
        }

        assert!(
            Permutation::sort(&resulting_structure).is_identity(),
            "Permutation is not identity for  {}\n{:?}\nself:{:?}\n other:{:?}",
            Permutation::sort(&resulting_structure),
            OrderedStructure {
                structure: resulting_structure,
                dual_start,
                base_start,
            },
            self,
            other
        );

        // println!(
        //     "Merged structure: {}",
        //     OrderedStructure {
        //         structure: resulting_structure.clone(),
        //         dual_start,
        //         base_start,
        //     }
        // );

        // println!(
        //     "Common indices self: {:?}\nCommon indices other: {:?}",
        //     common_indices_self, common_indices_other
        // );
        // println!("Partition: {:?}", partition);

        Ok((
            OrderedStructure {
                structure: resulting_structure,
                dual_start,
                base_start,
            },
            common_indices_self,
            common_indices_other,
            partition.into(),
        ))
    }

    // fn merge_at(&self, other: &Self, positions: (usize, usize)) -> Self {
    //     let mut slots_b = other.clone();
    //     let mut slots_a = self.clone();

    //     slots_a.structure.remove(positions.0);
    //     slots_b.structure.remove(positions.1);

    //     slots_a.structure.append(&mut slots_b.structure);
    //     slots_a
    // }
}
#[cfg(test)]
pub mod test {
    use linnet::half_edge::subgraph::SubSetLike;
    #[cfg(feature = "symbolica")]
    use symbolica::symbol;
    #[cfg(feature = "symbolica")]
    use symbolica_utils::SerializableSymbol;

    #[cfg(feature = "symbolica")]
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::dimension::Dimension;
    use crate::structure::representation::{Euclidean, LibraryRep, Lorentz, Minkowski, RepName};
    use crate::structure::slot::{DualSlotTo, IsAbstractSlot, Slot};
    use crate::structure::{
        Canonicalized, MergeInfo, SlotIndex, StructureContract, TensorStructure,
    };

    use super::OrderedStructure;

    #[test]
    fn sorted_slots_establish_partitions_with_empty_kinds_and_duplicates() {
        let self_dual: Slot<LibraryRep> = Euclidean {}.new_slot(4, 0).to_lib();
        let upper = Lorentz {}.new_slot(4, 1).to_lib();
        let lower = upper.dual();
        for self_dual_count in 0..=2 {
            for base_count in 0..=2 {
                for dual_count in 0..=2 {
                    let slots: Vec<_> = [self_dual; 2]
                        .into_iter()
                        .take(self_dual_count)
                        .chain([upper; 2].into_iter().take(base_count))
                        .chain([lower; 2].into_iter().take(dual_count))
                        .collect();
                    let direct = OrderedStructure::from_sorted_slots(slots.iter().copied());
                    assert_eq!(direct.structure, slots);
                    assert_eq!(direct.self_dual_slice(), &slots[..self_dual_count]);
                    assert_eq!(
                        direct.base_slice(),
                        &slots[self_dual_count..self_dual_count + base_count]
                    );
                    assert_eq!(direct.dual_slice(), &slots[self_dual_count + base_count..]);
                    assert_eq!(direct.n_self_dual(), self_dual_count);
                    assert_eq!(direct.n_base(), base_count);
                    assert_eq!(direct.n_dual(), dual_count);
                    assert_eq!(
                        direct.base_start,
                        if base_count + dual_count == 0 {
                            usize::MAX
                        } else {
                            self_dual_count
                        }
                    );
                    assert_eq!(
                        direct.dual_start,
                        if dual_count == 0 {
                            usize::MAX
                        } else {
                            self_dual_count + base_count
                        }
                    );
                    assert_eq!(direct, OrderedStructure::new(slots).into_canonical());
                }
            }
        }
    }

    #[test]
    fn sorted_slots_preserve_dummy_dimensions_and_canonical_index_order() {
        let dimensions = [
            Dimension::Concrete(1),
            Dimension::Concrete(4),
            #[cfg(feature = "symbolica")]
            Dimension::from(symbol!("sorted_slots_dimension")),
        ];
        let slots: Vec<Slot<LibraryRep>> =
            [LibraryRep::Dummy, Euclidean {}.into(), Minkowski {}.into()]
                .into_iter()
                .flat_map(|rep| {
                    dimensions.into_iter().flat_map(move |dimension| {
                        [0, 0, 2].map(|index| rep.new_slot(dimension, index))
                    })
                })
                .chain([Lorentz {}.new_slot(4, 1).to_lib()])
                .chain([Lorentz {}.dual().new_slot(4, 1).to_lib()])
                .collect();
        assert!(slots.is_sorted());
        let direct = OrderedStructure::from_sorted_slots(slots.iter().copied());
        let self_dual_count = 3 * dimensions.len() * 3;
        assert_eq!(direct.structure, slots);
        assert_eq!(direct.self_dual_slice(), &slots[..self_dual_count]);
        assert_eq!(
            direct.base_slice(),
            &slots[self_dual_count..self_dual_count + 1]
        );
        assert_eq!(direct.dual_slice(), &slots[self_dual_count + 1..]);
        assert_eq!(direct, OrderedStructure::new(slots).into_canonical());
    }

    #[test]
    fn sorted_slots_accept_owned_indices() {
        let slot: Slot<Euclidean, String> =
            Euclidean {}.new_rep(4).slot(String::from("logical_axis"));
        let direct = OrderedStructure::from_sorted_slots([slot]);
        let mut slots = direct.into_iter();
        assert_eq!(slots.next().unwrap().aind, "logical_axis");
        assert!(slots.next().is_none());
    }

    #[test]
    fn selected_survivor_merge_retains_matches_and_same_oriented_duplicates() {
        let self_dual = Euclidean {}.new_slot(4, 0).to_lib();
        let upper = Lorentz {}.new_slot(4, 1).to_lib();
        let lower = upper.dual();
        let left =
            OrderedStructure::<LibraryRep>::new(vec![upper, self_dual, upper]).into_canonical();
        let right = OrderedStructure::<LibraryRep>::new(vec![lower, upper, self_dual, lower])
            .into_canonical();
        let merged = left.merge_selected(
            &right,
            (0..left.order()).map(SlotIndex),
            (0..right.order()).map(SlotIndex),
        );

        assert_eq!(merged.self_dual_slice(), [self_dual, self_dual]);
        assert_eq!(merged.base_slice(), [upper, upper, upper]);
        assert_eq!(merged.dual_slice(), [lower, lower]);
        assert_eq!(merged.order(), left.order() + right.order());
    }

    #[test]
    fn survivor_selection_keeps_canonical_positions_and_repeated_occurrences() {
        let self_dual = Euclidean {}.new_slot(4, 0).to_lib();
        let upper = Lorentz {}.new_slot(4, 1).to_lib();
        let lower = upper.dual();
        let admitted = OrderedStructure::<LibraryRep>::new(vec![lower, self_dual, upper]);
        assert_eq!(admitted.layout().logical_to_canonical_position(0), 2);
        let selected = admitted
            .canonical()
            .select([SlotIndex(2), SlotIndex(0), SlotIndex(2)]);

        assert_eq!(selected.self_dual_slice(), [self_dual]);
        assert!(selected.base_slice().is_empty());
        assert_eq!(selected.dual_slice(), [lower, lower]);
        assert!(admitted.canonical().select([]).is_scalar());
    }

    #[test]
    fn survivor_selection_rebuilds_partitions_after_removing_whole_kinds() {
        let self_dual = Euclidean {}.new_slot(4, 0).to_lib();
        let upper = Lorentz {}.new_slot(4, 1).to_lib();
        let lower = upper.dual();
        let source =
            OrderedStructure::<LibraryRep>::new(vec![lower, upper, self_dual]).into_canonical();
        for positions in [vec![], vec![0], vec![1], vec![2], vec![0, 2], vec![1, 2]] {
            let selected = source.select(positions.iter().copied().map(SlotIndex));
            let expected = Canonicalized::from(
                positions
                    .into_iter()
                    .map(|position| source.structure[position])
                    .collect::<Vec<_>>(),
            )
            .into_canonical();
            assert_eq!(selected, expected);
            assert_eq!(selected.self_dual_slice(), expected.self_dual_slice());
            assert_eq!(selected.base_slice(), expected.base_slice());
            assert_eq!(selected.dual_slice(), expected.dual_slice());
        }
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn selected_survivors_follow_total_symbolic_dimension_order() {
        let mut symbols: [SerializableSymbol; 2] = [
            symbol!("selected_survivor_dimension_a").into(),
            symbol!("selected_survivor_dimension_b").into(),
        ];
        symbols.sort();
        let [symbolic_a, symbolic_b] = symbols.map(Dimension::Symbolic);
        let slot = |dimension, index| -> Slot<LibraryRep> {
            Euclidean {}
                .new_rep(dimension)
                .slot(AbstractIndex::Normal(index))
                .to_lib()
        };
        let symbolic_slots = [slot(symbolic_b, 2), slot(symbolic_a, 2)];
        let upper = Lorentz {}.new_slot(3, 4).to_lib();
        let input = vec![
            upper.dual(),
            symbolic_slots[0],
            slot(4.into(), 3),
            slot(2.into(), 0),
            symbolic_slots[1],
            slot(symbolic_a, 1),
            upper,
        ];
        let expected_self_dual = [
            slot(2.into(), 0),
            slot(4.into(), 3),
            slot(symbolic_a, 1),
            slot(symbolic_a, 2),
            slot(symbolic_b, 2),
        ];
        for rotation in 0..input.len() {
            let mut slots = input.clone();
            slots.rotate_left(rotation);
            let admitted = OrderedStructure::new(slots.clone());
            assert_eq!(
                admitted
                    .layout()
                    .canonical_to_logical(&admitted.canonical().structure),
                slots
            );
            let merged = OrderedStructure::merge_slots(slots);
            assert_eq!(&merged, admitted.canonical());
            assert_eq!(merged.self_dual_slice(), expected_self_dual);
            assert_eq!(merged.base_slice(), [upper]);
            assert_eq!(merged.dual_slice(), [upper.dual()]);
            assert_eq!(
                OrderedStructure::from_sorted_slots(merged.structure.iter().copied()),
                merged
            );
        }
        let ordered = OrderedStructure::merge_slots(symbolic_slots);
        let expected = [symbolic_slots[1], symbolic_slots[0]];
        assert_eq!(ordered.self_dual_slice(), expected);
        let reversed_selection = ordered.select([SlotIndex(1), SlotIndex(0)]);
        assert_eq!(reversed_selection.self_dual_slice(), expected);
        let merged = ordered.merge_selected(&reversed_selection, [SlotIndex(0)], [SlotIndex(1)]);
        assert_eq!(merged.self_dual_slice(), expected);
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn twenty_one_symbolic_slots_sort_totally_and_preserve_logical_axes() {
        let symbolic = Dimension::from(symbol!("legacy_position_sort_dimension"));
        let dimensions = [
            2.into(),
            symbolic,
            symbolic,
            2.into(),
            1.into(),
            symbolic,
            symbolic,
            1.into(),
        ];
        let slots: Vec<Slot<LibraryRep>> = dimensions
            .into_iter()
            .chain([symbolic; 13])
            .map(|dimension| {
                Euclidean {}
                    .new_rep(dimension)
                    .slot(AbstractIndex::Normal(0))
                    .to_lib()
            })
            .collect();
        let expected: Vec<_> = [1.into(), 1.into(), 2.into(), 2.into()]
            .into_iter()
            .chain([symbolic; 17])
            .collect();
        assert_eq!(slots.len(), 21);
        let admitted = OrderedStructure::new(slots.clone());
        let merged = OrderedStructure::merge_slots(slots.clone());
        assert_eq!(
            admitted
                .canonical()
                .external_dims_iter()
                .collect::<Vec<_>>(),
            expected
        );
        assert_eq!(merged.external_dims_iter().collect::<Vec<_>>(), expected);
        assert!(admitted.canonical().structure.is_sorted());
        assert_eq!(
            OrderedStructure::from_sorted_slots(merged.structure.iter().copied()),
            merged
        );
        assert_eq!(
            admitted
                .layout()
                .canonical_to_logical(&admitted.canonical().structure),
            slots,
        );
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn larger_symbolic_survivor_orders_sort_totally_and_preserve_admission_history() {
        let symbolic_a = Dimension::from(symbol!("large_legacy_position_dimension_a"));
        let symbolic_b = Dimension::from(symbol!("large_legacy_position_dimension_b"));
        let prefix = [
            2.into(),
            symbolic_a,
            symbolic_b,
            2.into(),
            1.into(),
            symbolic_b,
            symbolic_a,
            1.into(),
        ];
        for order in [20, 21, 22, 32, 63, 64, 65, 127, 128, 129, 257] {
            for reverse in [false, true] {
                let mut slots: Vec<Slot<LibraryRep>> = prefix
                    .into_iter()
                    .chain([symbolic_a, symbolic_b].into_iter().cycle())
                    .take(order)
                    .map(|dimension| {
                        Euclidean {}
                            .new_rep(dimension)
                            .slot(AbstractIndex::Normal(0))
                            .to_lib()
                    })
                    .collect();
                if reverse {
                    slots.reverse();
                }
                let mut expected = slots.clone();
                expected.sort();
                assert_eq!(expected[0].dim(), Dimension::Concrete(1));
                assert_eq!(expected[1].dim(), Dimension::Concrete(1));
                assert_eq!(expected[2].dim(), Dimension::Concrete(2));
                assert_eq!(expected[3].dim(), Dimension::Concrete(2));
                assert!(
                    expected[4..]
                        .iter()
                        .all(|slot| { matches!(slot.dim(), Dimension::Symbolic(_)) })
                );

                let admitted = OrderedStructure::new(slots.clone());
                assert_eq!(admitted.canonical().structure, expected);
                assert_eq!(admitted.layout().canonical_to_logical(&expected), slots,);
                let merged = OrderedStructure::merge_slots(slots);
                assert_eq!(merged.structure, expected);
                assert_eq!(OrderedStructure::from_sorted_slots(expected), merged);
            }
        }
    }

    #[test]
    #[should_panic]
    fn survivor_selection_rejects_out_of_bounds_positions() {
        let _ = OrderedStructure::<LibraryRep>::empty().select([SlotIndex(0)]);
    }

    #[test]
    #[should_panic]
    fn selected_survivor_merge_rejects_out_of_bounds_positions() {
        let empty = OrderedStructure::<LibraryRep>::empty();
        let _ = empty.merge_selected(&empty, [], [SlotIndex(0)]);
    }

    #[test]
    fn partial_trace_preserves_partitions_for_contraction() {
        let up = Lorentz {}.new_slot(2, 0).to_lib();
        let remaining = [up.reindex(2.into()), up.dual().reindex(1.into())];
        let a: OrderedStructure<LibraryRep> =
            Canonicalized::from_iter([up.reindex(1.into()), up.dual().reindex(2.into())])
                .into_canonical();

        for (i, j) in [(0, 2), (2, 0)] {
            let mut b: OrderedStructure<LibraryRep> =
                Canonicalized::from_iter([up, remaining[0], up.dual(), remaining[1]])
                    .into_canonical();
            b.trace(i, j);

            assert_eq!(b.structure, remaining);
            assert_eq!((b.n_self_dual(), b.n_base(), b.n_dual()), (0, 1, 1));
            for (left, right) in [(&a, &b), (&b, &a)] {
                let (merged, left_matches, right_matches, _) = left.merge(right).unwrap();
                assert!(merged.is_scalar());
                assert_eq!(left_matches.n_included(), 2);
                assert_eq!(right_matches.n_included(), 2);
            }
        }
    }

    #[test]
    fn trace_out_preserves_empty_and_mixed_partitions() {
        let self_dual = Euclidean {}.new_slot(2, 0).to_lib();
        let up = Lorentz {}.new_slot(2, 0).to_lib();
        for remaining in [
            vec![],
            vec![self_dual.reindex(1.into())],
            vec![up.reindex(1.into())],
            vec![up.dual().reindex(2.into())],
            vec![up.reindex(1.into()), up.dual().reindex(2.into())],
            vec![
                self_dual.reindex(1.into()),
                up.reindex(1.into()),
                up.dual().reindex(2.into()),
            ],
        ] {
            for traced in [
                vec![self_dual, self_dual],
                vec![self_dual, self_dual, up, up.dual()],
            ] {
                let expected: OrderedStructure<LibraryRep> =
                    Canonicalized::from(remaining.clone()).into_canonical();
                let mut structure: OrderedStructure<LibraryRep> =
                    Canonicalized::from_iter(traced.into_iter().chain(remaining.iter().copied()))
                        .into_canonical();

                structure.trace_out();

                assert_eq!(structure, expected);
                assert_eq!(structure.n_self_dual(), expected.n_self_dual());
                assert_eq!(structure.n_base(), expected.n_base());
                assert_eq!(structure.n_dual(), expected.n_dual());
                assert_eq!(structure.base_slice(), expected.base_slice());
                assert_eq!(structure.dual_slice(), expected.dual_slice());
                assert!(
                    structure
                        .merge(&structure.clone().dual())
                        .unwrap()
                        .0
                        .is_scalar()
                );
            }
        }
    }

    #[test]
    fn merge_dual() {
        let a: OrderedStructure<LibraryRep> = Canonicalized::from_iter([
            Lorentz {}.new_slot(3, 2).to_lib().dual(),
            Lorentz {}.new_slot(3, 4).to_lib(),
        ])
        .into_canonical();
        let b: OrderedStructure<LibraryRep> = Canonicalized::from_iter([
            Lorentz {}.new_slot(3, 3).to_lib().dual(),
            Lorentz {}.new_slot(3, 1).to_lib(),
        ])
        .into_canonical();

        if let MergeInfo::Interleaved(filter) = a.merge(&b).unwrap().3 {
            assert_eq!(filter.n_included(), a.order());
        }

        if let MergeInfo::Interleaved(filter) = b.merge(&a).unwrap().3 {
            assert_eq!(filter.n_included(), b.order());
        }

        // if let a
        println!("{:?}", a);
        println!("{:?}", b);
        println!("{:?}", a.merge(&b).unwrap().3);
        println!("{:?}", b.merge(&a).unwrap().3);
    }

    #[test]
    fn orderedmerge() {
        let a: OrderedStructure<LibraryRep> = Canonicalized::from_iter([
            Lorentz {}.new_slot(3, 2).to_lib(),
            Minkowski {}.new_slot(4, 2).to_lib(),
            Lorentz {}.new_slot(7, 1).to_lib(),
            Euclidean {}.new_slot(4, 2).to_lib(),
            Euclidean {}.new_slot(2, 3).to_lib(),
        ])
        .into_canonical();
        let b: OrderedStructure<LibraryRep> = Canonicalized::from_iter([
            Euclidean {}.new_slot(4, 2).to_lib(),
            Minkowski {}.new_slot(4, 11).to_lib(),
            Lorentz {}.new_slot(7, 1).dual().to_lib(),
        ])
        .into_canonical();

        println!("{:?}", a);
        assert_eq!(a.n_base(), 2);
        println!("{:?}", b);
        println!("{}", a.merge(&b).unwrap().0);
        println!("{}", b.merge(&a).unwrap().0);
    }

    #[test]
    fn orderedmerge_euc() {
        let a: OrderedStructure<Euclidean> =
            Canonicalized::from_iter([Euclidean {}.new_slot(4, 2)]).into_canonical();
        let b: OrderedStructure<Euclidean> =
            Canonicalized::from_iter([Euclidean {}.new_slot(4, 2)]).into_canonical();

        println!("{:?}", a);
        println!("{:?}", b);
        println!("{}", a.merge(&b).unwrap().0);
        println!("{}", b.merge(&a).unwrap().0);
    }

    #[test]
    fn partition_slices_split_representation_kinds() {
        let self_dual = Euclidean {}.new_slot(4, 2).to_lib();
        let upper = Lorentz {}.new_slot(3, 1).to_lib();
        let lower = Lorentz {}.new_slot(3, 3).to_lib().dual();
        let structure: OrderedStructure<LibraryRep> =
            Canonicalized::from_iter([lower, self_dual, upper]).into_canonical();

        assert_eq!(structure.self_dual_slice(), [self_dual]);
        assert_eq!(structure.base_slice(), [upper]);
        assert_eq!(structure.dual_slice(), [lower]);
    }

    #[test]
    fn trace_keeps_remaining_slots_contractible() {
        // Tracing removes slots in front of later partitions. The slots left
        // behind must keep their variance, or merging misses their contraction.
        let traced = Lorentz {}.new_slot(3, 0).to_lib();
        let lower = Lorentz {}.new_slot(3, 1).to_lib().dual();
        let mut dualizable: OrderedStructure<LibraryRep> =
            Canonicalized::from_iter([traced, lower, traced.dual()]).into_canonical();
        dualizable.trace_out();
        assert_eq!(dualizable.dual_slice(), [lower]);
        assert!(dualizable.base_slice().is_empty());

        let euclidean = Euclidean {}.new_slot(4, 0).to_lib();
        let upper = lower.dual();
        let mut self_dual: OrderedStructure<LibraryRep> =
            Canonicalized::from_iter([euclidean, euclidean, upper]).into_canonical();
        self_dual.trace_out();
        assert_eq!(self_dual.base_slice(), [upper]);
        assert!(self_dual.self_dual_slice().is_empty());

        for (structure, remaining) in [(dualizable, lower), (self_dual, upper)] {
            let partner: OrderedStructure<LibraryRep> =
                Canonicalized::from_iter([remaining.dual()]).into_canonical();
            let (merged, common, _, _) = structure.merge(&partner).unwrap();
            assert!(merged.is_scalar());
            assert_eq!(common.n_included(), 1);
        }
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn canonicalized_symbolic_output_uses_logical_slot_order_and_delegates_name() {
        use symbolica::{
            atom::{Atom, FunctionBuilder},
            symbol,
        };

        use crate::structure::{HasName, NamedStructure, ToSymbolic};

        let logical_slots = [
            Minkowski {}.new_slot(2, 0).to_lib(),
            Euclidean {}.new_slot(3, 1).to_lib(),
        ];
        let slot_atoms = logical_slots.map(|slot| slot.to_atom());
        let name = symbol!("canonicalized_symbolic_output_test");
        let expected = FunctionBuilder::new(name).add_args(&slot_atoms).finish();

        let ordered: Canonicalized<OrderedStructure<LibraryRep>> =
            logical_slots.into_iter().collect();
        assert_eq!(ordered.to_symbolic_with(name, &[], None), expected);

        let mut named =
            NamedStructure::<_, Vec<Atom>, LibraryRep>::from_iter(logical_slots, name, None);
        assert_eq!(named.name(), Some(name));
        assert_eq!(named.to_symbolic(None), Some(expected));

        let renamed = symbol!("canonicalized_symbolic_output_renamed_test");
        named.set_name(renamed);
        assert_eq!(named.name(), Some(renamed));
    }

    /// Merges a Lorentz slot and a slot of `cof` with the dual `cof` slot, in
    /// both orientations and argument orders, and checks that the shared `cof`
    /// index contracts. `cof` is registered after the built-in Lorentz
    /// representation, so it sorts after Lorentz while its dimension sorts first.
    fn assert_later_dualizable_contracts(name: &str, lor_dim: Dimension, cof_dim: Dimension) {
        let cof = LibraryRep::new_dual(name).unwrap();
        let lor = LibraryRep::from(Lorentz {});
        assert!(
            lor < cof,
            "registration order must place {lor} before {cof}"
        );
        assert!(cof_dim < lor_dim);

        let lor_up: Slot<LibraryRep> = lor.new_rep(lor_dim).slot(0);
        let cof_up: Slot<LibraryRep> = cof.new_rep(cof_dim).slot(1);
        for (left, right) in [
            (vec![lor_up, cof_up], vec![cof_up.dual()]),
            (vec![lor_up, cof_up.dual()], vec![cof_up]),
        ] {
            let left = OrderedStructure::<LibraryRep>::new(left).into_canonical();
            let right = OrderedStructure::<LibraryRep>::new(right).into_canonical();
            for (first, second) in [(&left, &right), (&right, &left)] {
                let (merged, common_first, common_second, _) = first.merge(second).unwrap();
                assert_eq!(merged.structure, [lor_up], "{first} with {second}");
                assert_eq!(common_first.n_included(), 1, "{first} with {second}");
                assert_eq!(common_second.n_included(), 1, "{first} with {second}");
            }
        }
    }

    #[test]
    fn dual_merge_contracts_later_representation_with_smaller_dimension() {
        assert_later_dualizable_contracts(
            "dual_merge_concrete_cof",
            Dimension::from(4usize),
            Dimension::from(3usize),
        );
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn dual_merge_contracts_later_representation_beside_symbolic_dimension() {
        assert_later_dualizable_contracts(
            "dual_merge_cof_beside_symbolic",
            Dimension::from(symbol!("dual_merge_spacetime_dimension")),
            Dimension::from(3usize),
        );

        let mut symbols: [SerializableSymbol; 2] = [
            symbol!("dual_merge_colour_dimension").into(),
            symbol!("dual_merge_lorentz_dimension").into(),
        ];
        symbols.sort();
        let [cof_dim, lor_dim] = symbols.map(Dimension::Symbolic);
        assert_later_dualizable_contracts("dual_merge_symbolic_cof", lor_dim, cof_dim);
    }
}
