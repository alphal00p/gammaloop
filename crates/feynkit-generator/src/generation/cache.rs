//! Bounded, sharded concurrent cache with two-generation eviction.
//!
//! Each shard keeps an `active` and `previous` map behind its own cache-line-aligned
//! `RwLock`. Lookups only take a shared read lock; once `active` reaches its per-shard
//! budget on insertion, `active` rotates into `previous` and a fresh `active` map starts.
//! This avoids global lock contention across Rayon workers and bounds retained memory
//! without triggering a cold-cache cliff.

use std::collections::HashMap;
use std::collections::hash_map::RandomState;
use std::hash::{BuildHasher, Hash};
use std::mem;
use std::sync::RwLock;

/// Power-of-two shard count; large enough to avoid read/write contention on wide hosts
/// while keeping per-generator overhead tiny.
const SHARD_COUNT: usize = 64;
const SHARD_MASK: usize = SHARD_COUNT - 1;

/// Default active-generation budget for localized interaction and propagator numerators.
/// Retained entries stay bounded at <= 2 * limit (active + previous generations), large
/// enough to keep full 3-loop working sets hot while capping memory on 4-loop+ runs.
pub(super) const DEFAULT_LOCALIZED_CACHE_LIMIT: usize = 32_768;

/// Default active-generation budget for per-generator factor and projector memoization.
pub(super) const DEFAULT_AUXILIARY_CACHE_LIMIT: usize = 4_096;

#[repr(align(64))]
struct Shard<K, V> {
    lock: RwLock<TwoGen<K, V>>,
}

struct TwoGen<K, V> {
    active: HashMap<K, V>,
    previous: HashMap<K, V>,
}

impl<K, V> TwoGen<K, V> {
    fn new() -> Self {
        Self {
            active: HashMap::new(),
            previous: HashMap::new(),
        }
    }
}

/// Bounded concurrent map partitioned across cache-line-aligned shards.
pub(super) struct ShardedCache<K, V> {
    shards: Box<[Shard<K, V>; SHARD_COUNT]>,
    hasher: RandomState,
    shard_limit: usize,
}

impl<K, V> ShardedCache<K, V> {
    /// Create a cache whose active generation holds at most `max_active_entries` across
    /// all shards (rounded up to at least one entry per shard). Total retained entries
    /// never exceed `2 * shard_limit * SHARD_COUNT`.
    pub(super) fn new(max_active_entries: usize) -> Self {
        let shard_limit = max_active_entries.div_ceil(SHARD_COUNT).max(1);
        let shards = (0..SHARD_COUNT)
            .map(|_| Shard {
                lock: RwLock::new(TwoGen::new()),
            })
            .collect::<Vec<_>>()
            .into_boxed_slice()
            .try_into()
            .ok()
            .expect("shard count matches fixed array length");
        Self {
            shards,
            hasher: RandomState::new(),
            shard_limit,
        }
    }

    #[inline]
    fn shard_for(&self, key: &K) -> &Shard<K, V>
    where
        K: Hash,
    {
        let hash = self.hasher.hash_one(key);
        &self.shards[(hash as usize) & SHARD_MASK]
    }

    pub(super) fn get(&self, key: &K) -> Option<V>
    where
        K: Eq + Hash,
        V: Clone,
    {
        let guard = self
            .shard_for(key)
            .lock
            .read()
            .expect("numerator cache was poisoned; its retained tensors cannot be reused");
        guard
            .active
            .get(key)
            .or_else(|| guard.previous.get(key))
            .cloned()
    }

    pub(super) fn insert(&self, key: K, value: V)
    where
        K: Eq + Hash,
    {
        let mut guard = self
            .shard_for(&key)
            .lock
            .write()
            .expect("numerator cache was poisoned; its retained tensors cannot be reused");
        guard.previous.remove(&key);
        if !guard.active.contains_key(&key) && guard.active.len() >= self.shard_limit {
            guard.previous = mem::take(&mut guard.active);
        }
        guard.active.insert(key, value);
    }

    /// Look up `key`, or compute and cache its value outside any lock on a miss.
    pub(super) fn get_or_try_insert_with<E>(
        &self,
        key: K,
        compute: impl FnOnce(&K) -> Result<V, E>,
    ) -> Result<V, E>
    where
        K: Eq + Hash,
        V: Clone,
    {
        if let Some(value) = self.get(&key) {
            return Ok(value);
        }
        let value = compute(&key)?;
        self.insert(key, value.clone());
        Ok(value)
    }

    #[cfg(test)]
    pub(super) fn len(&self) -> usize {
        self.shards
            .iter()
            .map(|shard| {
                let guard = shard
                    .lock
                    .read()
                    .expect("numerator cache was poisoned; its retained tensors cannot be reused");
                guard.active.len() + guard.previous.len()
            })
            .sum()
    }

    #[cfg(test)]
    pub(super) fn is_empty(&self) -> bool {
        self.shards.iter().all(|shard| {
            let guard = shard
                .lock
                .read()
                .expect("numerator cache was poisoned; its retained tensors cannot be reused");
            guard.active.is_empty() && guard.previous.is_empty()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use std::thread;

    #[test]
    fn two_generation_eviction_bounds_capacity_and_retains_recent_entries() {
        let cache = ShardedCache::<usize, usize>::new(SHARD_COUNT * 2);
        assert!(cache.is_empty());

        for key in 0..500 {
            cache.insert(key, key * 10);
        }
        let hard_cap = 2 * cache.shard_limit * SHARD_COUNT;
        assert!(
            cache.len() <= hard_cap,
            "retained {} entries, exceeding bound {hard_cap}",
            cache.len()
        );
        // The most recent insertions remain live.
        for key in 480..500 {
            assert_eq!(cache.get(&key), Some(key * 10));
        }
        // Replacing a key present in the previous generation must not double-count it.
        let before = cache.len();
        cache.insert(499, 999);
        assert_eq!(cache.get(&499), Some(999));
        assert!(cache.len() <= before);
    }

    #[test]
    fn concurrent_reads_and_writes_stay_bounded_and_consistent() {
        let cache = Arc::new(ShardedCache::<usize, usize>::new(SHARD_COUNT * 4));
        let threads = (0..8)
            .map(|worker| {
                let cache = Arc::clone(&cache);
                thread::spawn(move || {
                    for step in 0..1_000 {
                        let key = (worker * 131 + step) % 600;
                        let value = cache
                            .get_or_try_insert_with(key, |&k| Ok::<_, ()>(k * 3 + 7))
                            .unwrap();
                        assert_eq!(value, key * 3 + 7);
                    }
                })
            })
            .collect::<Vec<_>>();
        for handle in threads {
            handle.join().unwrap();
        }
        assert!(cache.len() <= 2 * cache.shard_limit * SHARD_COUNT);
    }
}
