//! Shared skip-default serialization policy for application and standalone settings.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Mutex, MutexGuard};

/// Omit defaults unless the shared serialization policy requests them.
pub trait IsDefault {
    fn is_default(&self) -> bool;
}

/// Process-wide setting shared by application and reusable configuration schemas.
pub static SHOWDEFAULTS: AtomicBool = AtomicBool::new(false);

/// Apply the shared policy to a skip-serialization predicate.
pub fn show_defaults_helper(condition: bool) -> bool {
    if SHOWDEFAULTS.load(Ordering::Relaxed) {
        false
    } else {
        condition
    }
}

/// Serialize with a temporary policy, restoring it even on unwinding.
pub struct ShowDefaultsGuard {
    _lock: MutexGuard<'static, ()>,
    previous: bool,
}

impl ShowDefaultsGuard {
    /// Serialize policy changes between threads until the guard is dropped.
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

pub fn is_float<const D: i64>(val: &f64) -> bool {
    show_defaults_helper(*val == D as f64)
}
pub fn is_usize<const D: usize>(val: &usize) -> bool {
    show_defaults_helper(*val == D)
}

pub fn is_u64<const D: u64>(val: &u64) -> bool {
    show_defaults_helper(*val == D)
}

pub fn is_false(val: &bool) -> bool {
    show_defaults_helper(!*val)
}

pub fn is_true(val: &bool) -> bool {
    show_defaults_helper(*val)
}
