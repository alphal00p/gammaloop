//! Shared skip-default serialization policy for application and standalone settings.
//! See [`ShowDefaultsGuard`] for a scoped policy example and its concurrency contract.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Mutex, MutexGuard};

/// Omit defaults unless the shared serialization policy requests them.
/// See [`ShowDefaultsGuard`] for an example using the blanket implementation.
pub trait IsDefault {
    /// Whether a serializer should omit this default-valued setting under the current policy.
    fn is_default(&self) -> bool;
}

/// Process-wide setting shared by application and reusable configuration schemas.
/// Change it through [`ShowDefaultsGuard`] rather than bypassing the writer mutex.
pub static SHOWDEFAULTS: AtomicBool = AtomicBool::new(false);

/// Apply the shared policy to a skip-serialization predicate.
///
/// ```
/// use symbolica_utils::serde_defaults::{self, ShowDefaultsGuard};
/// let _policy = ShowDefaultsGuard::new(true);
/// assert!(!serde_defaults::show_defaults_helper(true));
/// ```
pub fn show_defaults_helper(condition: bool) -> bool {
    if SHOWDEFAULTS.load(Ordering::Relaxed) {
        false
    } else {
        condition
    }
}

/// Serialize with a temporary policy, restoring it even on unwinding.
///
/// The mutex serializes guard owners process-wide and is not reentrant: do not
/// construct another guard on the same thread while holding one. Serialization
/// predicates read the atomic policy without locking, so unrelated serializers
/// can observe this temporary policy. This is not thread-local isolation.
///
/// ```
/// use symbolica_utils::serde_defaults::{IsDefault, ShowDefaultsGuard};
/// {
///     let _policy = ShowDefaultsGuard::new(true);
///     assert!(!false.is_default());
/// }
/// let _policy = ShowDefaultsGuard::new(false);
/// assert!(false.is_default());
/// ```
#[must_use = "the serialization policy is restored as soon as the guard is dropped"]
#[derive(Debug)]
pub struct ShowDefaultsGuard {
    _lock: MutexGuard<'static, ()>,
    previous: bool,
}

impl ShowDefaultsGuard {
    /// Serialize policy changes between threads until the guard is dropped.
    /// See the type-level example and non-reentrant concurrency contract.
    ///
    /// # Panics
    /// Panics if another guard owner previously unwound while holding the mutex.
    pub fn new(show_defaults: bool) -> Self {
        static SHOWDEFAULTS_MUTEX: Mutex<()> = Mutex::new(());
        let lock = SHOWDEFAULTS_MUTEX
            .lock()
            .expect("SHOWDEFAULTS serialization mutex must not be poisoned");
        let previous = SHOWDEFAULTS.swap(show_defaults, Ordering::Relaxed);
        Self {
            _lock: lock,
            previous,
        }
    }
}

impl Drop for ShowDefaultsGuard {
    fn drop(&mut self) {
        SHOWDEFAULTS.store(self.previous, Ordering::Relaxed);
    }
}

impl<T: Default + PartialEq> IsDefault for T {
    fn is_default(&self) -> bool {
        show_defaults_helper(self == &T::default())
    }
}

/// Skip a configured floating-point default unless defaults are requested.
///
/// ```
/// use symbolica_utils::serde_defaults::{self, ShowDefaultsGuard};
/// let _policy = ShowDefaultsGuard::new(false);
/// assert!(serde_defaults::is_float::<1>(&1.0));
/// ```
pub fn is_float<const DEFAULT: i64>(value: &f64) -> bool {
    show_defaults_helper(*value == DEFAULT as f64)
}
/// Skip a pointer-sized integer default; see [`is_float`] for scoped policy usage.
pub fn is_usize<const DEFAULT: usize>(value: &usize) -> bool {
    show_defaults_helper(*value == DEFAULT)
}

/// Skip an unsigned integer default; see [`is_float`] for scoped policy usage.
pub fn is_u64<const DEFAULT: u64>(value: &u64) -> bool {
    show_defaults_helper(*value == DEFAULT)
}

/// Skip `false`; see [`is_float`] for scoped policy usage.
pub fn is_false(value: &bool) -> bool {
    show_defaults_helper(!*value)
}

/// Skip `true`; see [`is_float`] for scoped policy usage.
pub fn is_true(value: &bool) -> bool {
    show_defaults_helper(*value)
}
