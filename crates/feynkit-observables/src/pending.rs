//! Adaptive indexed storage for pending moments, independent of wire representation.

use crate::ObservableStorageUsage;
use std::collections::BTreeMap;
use std::mem;

#[derive(Debug, Clone)]
pub(crate) enum PendingMoments<Key, Value> {
    Sparse(BTreeMap<Key, Value>),
    Dense {
        values: Vec<Option<Value>>,
        occupied: usize,
    },
}

impl<Key: Ord, Value> Default for PendingMoments<Key, Value> {
    fn default() -> Self {
        Self::Sparse(BTreeMap::new())
    }
}

impl<Key: Ord, Value> PendingMoments<Key, Value> {
    pub(crate) fn storage_usage(&self) -> ObservableStorageUsage {
        match self {
            Self::Sparse(values) => ObservableStorageUsage {
                occupied_moments: values.len(),
                sparse_entry_bytes: values.len() * mem::size_of::<(Key, Value)>(),
                dense_capacity_bytes: 0,
            },
            Self::Dense { values, occupied } => ObservableStorageUsage {
                occupied_moments: *occupied,
                dense_capacity_bytes: values.capacity() * mem::size_of::<Option<Value>>(),
                sparse_entry_bytes: 0,
            },
        }
    }

    pub(crate) fn len(&self) -> usize {
        match self {
            Self::Sparse(values) => values.len(),
            Self::Dense { occupied, .. } => *occupied,
        }
    }

    pub(crate) fn get(&self, key: &Key, index: impl FnOnce(&Key) -> usize) -> Option<&Value> {
        match self {
            Self::Sparse(values) => values.get(key),
            Self::Dense { values, .. } => values[index(key)].as_ref(),
        }
    }

    pub(crate) fn get_or_insert_with(
        &mut self,
        key: Key,
        index: impl FnOnce(&Key) -> usize,
        initialize: impl FnOnce() -> Value,
    ) -> &mut Value {
        match self {
            Self::Sparse(values) => values.entry(key).or_insert_with(initialize),
            Self::Dense { values, occupied } => values[index(&key)].get_or_insert_with(|| {
                *occupied += 1;
                initialize()
            }),
        }
    }

    /// Promote at 75% occupancy, bounding allocation by existing or incoming
    /// occupied entries. The caller supplies the validated incoming entry count
    /// and an order-preserving, injective index into the configured slots.
    /// Each moment family makes this decision independently; no large empty
    /// covariance arrays are allocated on the strength of marginal occupancy.
    pub(crate) fn promote(
        &mut self,
        slots: Option<usize>,
        incoming_occupied: usize,
        index: impl Fn(&Key) -> usize,
    ) {
        let Self::Sparse(sparse) = self else {
            return;
        };
        let Some(slots) = slots else {
            return;
        };
        let occupancy = sparse.len().max(incoming_occupied);
        if occupancy == 0 || occupancy < slots - slots / 4 {
            return;
        }
        let occupied = sparse.len();
        let mut values = Vec::with_capacity(slots);
        values.resize_with(slots, || None);
        for (key, value) in mem::take(sparse) {
            values[index(&key)] = Some(value);
        }
        *self = Self::Dense { values, occupied };
    }

    pub(crate) fn into_mapped<Output>(
        self,
        ordered_keys: impl IntoIterator<Item = Key>,
        convert: impl Fn(Key, Value) -> Output,
    ) -> Vec<Output> {
        let mut result = Vec::with_capacity(self.len());
        match self {
            Self::Sparse(values) => {
                result.extend(values.into_iter().map(|(key, value)| convert(key, value)))
            }
            Self::Dense { values, .. } => result.extend(
                ordered_keys
                    .into_iter()
                    .zip(values)
                    .filter_map(|(key, value)| value.map(|value| convert(key, value))),
            ),
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::PendingMoments;

    #[test]
    fn promotion_retains_zero_entries_holes_and_order() {
        let mut moments = PendingMoments::default();
        for index in [6, 2, 0, 7, 3] {
            moments.get_or_insert_with(index, |index| *index, || index);
        }
        moments.promote(Some(8), 0, |index| *index);
        assert!(matches!(moments, PendingMoments::Sparse(_)));
        moments.get_or_insert_with(5, |index| *index, || 5);
        moments.promote(Some(8), 0, |index| *index);
        assert!(matches!(moments, PendingMoments::Dense { .. }));
        assert_eq!(moments.get(&1, |index| *index), None);
        assert_eq!(moments.get(&0, |index| *index), Some(&0));
        moments.get_or_insert_with(1, |index| *index, || 1);
        moments.get_or_insert_with(0, |index| *index, || 100);
        assert_eq!(moments.len(), 7);
        assert_eq!(
            moments.into_mapped(0.., |_, value| value),
            [0, 1, 2, 3, 5, 6, 7]
        );
    }

    #[test]
    fn unaddressable_and_unoccupied_layouts_remain_sparse() {
        let mut moments = PendingMoments::<usize, usize>::default();
        moments.promote(Some(0), 0, |index| *index);
        assert!(matches!(moments, PendingMoments::Sparse(_)));
        moments.get_or_insert_with(1, |index| *index, || 0);
        moments.promote(None, 1, |index| *index);
        moments.promote(Some(usize::MAX), 1, |index| *index);
        assert!(matches!(moments, PendingMoments::Sparse(_)));
    }
}
