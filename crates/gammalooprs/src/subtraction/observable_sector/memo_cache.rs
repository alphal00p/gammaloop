//! A memo table shared between threads.

use std::collections::HashMap;
use std::hash::Hash;
use std::sync::{Arc, RwLock};

use super::sector_plan::SectorPlannerError;

/// Values computed once per key on first use and shared afterwards.
#[derive(Debug)]
pub(super) struct MemoCache<K, V> {
    entries: RwLock<HashMap<K, Arc<V>>>,
}

impl<K, V> Default for MemoCache<K, V> {
    fn default() -> Self {
        Self {
            entries: RwLock::default(),
        }
    }
}

impl<K: Copy + Eq + Hash, V> FromIterator<(K, V)> for MemoCache<K, V> {
    fn from_iter<I: IntoIterator<Item = (K, V)>>(entries: I) -> Self {
        Self {
            entries: RwLock::new(
                entries
                    .into_iter()
                    .map(|(key, value)| (key, Arc::new(value)))
                    .collect(),
            ),
        }
    }
}

/// # Panics
///
/// Panics when another thread panicked while holding the cache, as its content cannot be trusted.
impl<K: Copy + Eq + Hash, V> Clone for MemoCache<K, V> {
    fn clone(&self) -> Self {
        Self {
            entries: RwLock::new(
                self.entries
                    .read()
                    .expect("a sector cache is cloned only while no thread panicked holding it")
                    .clone(),
            ),
        }
    }
}

impl<K: Copy + Eq + Hash, V> MemoCache<K, V> {
    /// The value of `key`, computed outside the lock on first use.
    ///
    /// # Errors
    ///
    /// Returns [`SectorPlannerError::PoisonedCache`] when another thread panicked while holding
    /// the cache, and the error of `compute`, which caches nothing.
    pub(super) fn get_or_try_insert_with<E: From<SectorPlannerError>>(
        &self,
        key: K,
        compute: impl FnOnce() -> Result<V, E>,
    ) -> Result<Arc<V>, E> {
        let poisoned = || E::from(SectorPlannerError::PoisonedCache);
        if let Some(value) = self.entries.read().map_err(|_| poisoned())?.get(&key) {
            return Ok(Arc::clone(value));
        }
        let value = Arc::new(compute()?);
        let mut entries = self.entries.write().map_err(|_| poisoned())?;
        Ok(Arc::clone(entries.entry(key).or_insert(value)))
    }

    /// The number of cached values.
    ///
    /// # Errors
    ///
    /// Returns [`SectorPlannerError::PoisonedCache`] when another thread panicked while holding
    /// the cache.
    pub(super) fn len(&self) -> Result<usize, SectorPlannerError> {
        self.entries
            .read()
            .map(|entries| entries.len())
            .map_err(|_| SectorPlannerError::PoisonedCache)
    }

    /// Every cached entry, in no particular order.
    ///
    /// # Errors
    ///
    /// Returns [`SectorPlannerError::PoisonedCache`] when another thread panicked while holding
    /// the cache.
    pub(super) fn entries(&self) -> Result<Vec<(K, Arc<V>)>, SectorPlannerError> {
        let entries = self
            .entries
            .read()
            .map_err(|_| SectorPlannerError::PoisonedCache)?;
        Ok(entries
            .iter()
            .map(|(&key, value)| (key, Arc::clone(value)))
            .collect())
    }
}
