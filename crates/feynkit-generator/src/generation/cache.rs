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

/// Bounded concurrent map partitioned across cache-line-aligned shards. `S` picks the
/// shard of a key; tests substitute a deterministic hasher to place keys in known shards.
pub(super) struct ShardedCache<K, V, S = RandomState> {
    shards: Box<[Shard<K, V>; SHARD_COUNT]>,
    hasher: S,
    shard_limit: usize,
}

impl<K, V> ShardedCache<K, V> {
    /// Create a cache whose active generation holds at most `max_active_entries` across
    /// all shards (rounded up to at least one entry per shard). Total retained entries
    /// never exceed `2 * shard_limit * SHARD_COUNT`.
    pub(super) fn new(max_active_entries: usize) -> Self {
        Self::with_hasher(max_active_entries, RandomState::new())
    }
}

impl<K, V, S: BuildHasher> ShardedCache<K, V, S> {
    /// [`ShardedCache::new`] with the shard of each key chosen by `hasher`.
    fn with_hasher(max_active_entries: usize, hasher: S) -> Self {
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
            hasher,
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
    use std::hash::{BuildHasherDefault, Hasher};
    use std::sync::Arc;
    use std::thread;

    /// Hashes a `usize` key to itself, so key `k` lands in shard `k % SHARD_COUNT`.
    #[derive(Default)]
    struct IdentityHasher(u64);

    impl Hasher for IdentityHasher {
        fn finish(&self) -> u64 {
            self.0
        }

        fn write(&mut self, _: &[u8]) {
            unreachable!("only usize keys are hashed");
        }

        fn write_usize(&mut self, key: usize) {
            self.0 = key as u64;
        }
    }

    type IdentityState = BuildHasherDefault<IdentityHasher>;

    #[test]
    fn two_generation_eviction_rotates_a_full_shard_and_drops_its_oldest_generation() {
        let cache = ShardedCache::<usize, usize, IdentityState>::with_hasher(
            SHARD_COUNT * 2,
            <_>::default(),
        );
        assert_eq!(cache.shard_limit, 2);
        // Keys `k * SHARD_COUNT` share shard 0 under the identity hasher.
        let same_shard = |k: usize| k * SHARD_COUNT;
        cache.insert(1, 10);
        for k in 0..3 {
            cache.insert(same_shard(k), k);
        }
        // The third key rotated the first two into the previous generation.
        for k in 0..3 {
            assert_eq!(cache.get(&same_shard(k)), Some(k));
        }
        cache.insert(same_shard(3), 3);
        cache.insert(same_shard(4), 4);
        // The fifth rotated keys 2 and 3 into the previous generation and dropped 0 and 1.
        for k in 0..2 {
            assert_eq!(cache.get(&same_shard(k)), None);
        }
        for k in 2..5 {
            assert_eq!(cache.get(&same_shard(k)), Some(k));
        }
        // Other shards are untouched.
        assert_eq!(cache.get(&1), Some(10));
        assert_eq!(cache.len(), 4);
        // Replacing a key of the previous generation moves it without double-counting it.
        cache.insert(same_shard(2), 20);
        assert_eq!(cache.get(&same_shard(2)), Some(20));
        assert_eq!(cache.len(), 4);
    }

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
        // Whatever the shards, each keeps its last `shard_limit + 1` distinct keys, so the
        // last `shard_limit + 1` insertions overall remain live.
        for key in 500 - (cache.shard_limit + 1)..500 {
            assert_eq!(cache.get(&key), Some(key * 10));
        }
        // Replacing a retained key must not double-count it.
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
