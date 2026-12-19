//! Isolation of the host floating-point environment from compiled evaluators.
//!
//! A shared library linked with `crtfastmath.o` sets the flush-to-zero and
//! denormals-are-zero modes from a constructor when it is loaded. GCC 13 and
//! later link that object into libraries built with `-mdaz-ftz`; earlier GCC
//! versions link it into any library built with `-ffast-math` or
//! `-funsafe-math-optimizations`. The modes then hold for the loading thread
//! and every thread it creates later, so binary64 subnormals in host code, such
//! as the conversion of extended-precision results to `f64`, become zero.
//! Loading every compiled evaluator through
//! [`FloatingPointEnvironment::preserve_across`] restores the host modes after
//! the constructors ran, including for libraries compiled by older states. The
//! code of such a library then also runs with the host modes.
//!
//! The standalone amplitude script inlines this module, so it refers to no
//! other item of the crate except the `debug_tags!` macro, for which the script
//! defines a no-op replacement.

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
use std::arch::asm;

/// The sticky exception status flags of MXCSR, bits 0 to 5. Any arithmetic can
/// raise them, so they never indicate a changed environment. FPCR holds control
/// bits only; its status flags live in FPSR.
#[cfg(target_arch = "x86_64")]
const STATUS_FLAGS: u64 = 0x3f;
#[cfg(not(target_arch = "x86_64"))]
const STATUS_FLAGS: u64 = 0;

/// The control register of the floating-point unit of the current thread:
/// MXCSR on x86-64 and FPCR on AArch64. Other targets record nothing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct FloatingPointEnvironment {
    control: u64,
}

impl FloatingPointEnvironment {
    /// The environment of the current thread.
    pub(crate) fn current() -> Self {
        Self {
            control: Self::read_control(),
        }
    }

    /// Make this the environment of the current thread.
    pub(crate) fn restore(self) {
        Self::write_control(self.control);
    }

    /// The rounding, exception-mask and flush modes, without sticky status
    /// flags.
    pub(crate) fn modes(self) -> u64 {
        self.control & !STATUS_FLAGS
    }

    /// Run `load`, such as the `dlopen` of a compiled evaluator, and restore the
    /// environment of the current thread if library constructors changed its
    /// modes. The environment is restored as well when `load` panics.
    pub(crate) fn preserve_across<R>(load: impl FnOnce() -> R) -> R {
        let _restore = RestoreOnDrop {
            saved: Self::current(),
        };
        load()
    }

    #[cfg(target_arch = "x86_64")]
    fn read_control() -> u64 {
        let mut control: u32 = 0;
        // SAFETY: `stmxcsr` stores the 32-bit MXCSR of the current thread to the
        // valid, aligned and writable `control`; it has no other effect.
        unsafe {
            asm!(
                "stmxcsr [{}]",
                in(reg) &raw mut control,
                options(nostack, preserves_flags)
            );
        }
        u64::from(control)
    }

    #[cfg(target_arch = "x86_64")]
    fn write_control(control: u64) {
        let control = u32::try_from(control).expect("an MXCSR value read from this target");
        // SAFETY: the value was read from the MXCSR of this target, so it sets no
        // reserved bit. Changing rounding, exception masks or denormal modes does
        // not break the memory safety of any code. `ldmxcsr` also replaces the
        // MXCSR exception flags, so the block does not preserve flags.
        unsafe {
            asm!(
                "ldmxcsr [{}]",
                in(reg) &raw const control,
                options(nostack, readonly)
            );
        }
    }

    #[cfg(target_arch = "aarch64")]
    fn read_control() -> u64 {
        let control: u64;
        // SAFETY: reading FPCR has no side effects.
        unsafe {
            asm!("mrs {}, fpcr", out(reg) control, options(nomem, nostack, preserves_flags));
        }
        control
    }

    #[cfg(target_arch = "aarch64")]
    fn write_control(control: u64) {
        // SAFETY: the value was read from FPCR on this target, so it sets no
        // reserved bit. Changing rounding or flush modes does not break the
        // memory safety of any code, and FPCR holds no status flags.
        unsafe {
            asm!("msr fpcr, {}", in(reg) control, options(nomem, nostack, preserves_flags));
        }
    }

    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    fn read_control() -> u64 {
        0
    }

    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    fn write_control(_control: u64) {}
}

/// Restores a saved environment when dropped, including during unwinding, if
/// the modes of the current thread changed in between.
struct RestoreOnDrop {
    saved: FloatingPointEnvironment,
}

impl Drop for RestoreOnDrop {
    fn drop(&mut self) {
        let changed = FloatingPointEnvironment::current();
        if changed.modes() != self.saved.modes() {
            self.saved.restore();
            crate::debug_tags!(#integration, #inspect;
                saved = format_args!("{:#x}", self.saved.control),
                changed = format_args!("{:#x}", changed.control),
                "Restored the floating-point environment changed by a compiled evaluator library"
            );
        }
    }
}

#[cfg(all(test, target_arch = "x86_64"))]
mod tests {
    use std::hint;
    use std::panic;

    use super::*;

    /// The x86-64 flush-to-zero (bit 15) and denormals-are-zero (bit 6) modes.
    #[cfg(target_arch = "x86_64")]
    const FLUSH_MODES: u64 = (1 << 15) | (1 << 6);

    /// The x86-64 sticky precision (inexact) exception flag, bit 5.
    #[cfg(target_arch = "x86_64")]
    const INEXACT: u64 = 1 << 5;

    /// Set the modes as the constructor of `crtfastmath.o` does.
    #[cfg(target_arch = "x86_64")]
    fn set_flush_modes(saved: FloatingPointEnvironment) {
        FloatingPointEnvironment {
            control: saved.control | FLUSH_MODES,
        }
        .restore();
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn changed_flush_modes_are_restored_and_subnormals_survive() {
        let saved = FloatingPointEnvironment::current();
        assert_eq!(
            saved.control & FLUSH_MODES,
            0,
            "the test thread starts without flush modes"
        );
        let subnormal = hint::black_box(-1.09e-308_f64);
        let loaded = FloatingPointEnvironment::preserve_across(|| {
            set_flush_modes(saved);
            FloatingPointEnvironment::current()
        });
        assert_eq!(loaded.control & FLUSH_MODES, FLUSH_MODES);
        assert_eq!(FloatingPointEnvironment::current(), saved);
        assert!(hint::black_box(subnormal) != 0.0);
        // Flush-to-zero would turn this subnormal product into zero.
        assert!(hint::black_box(subnormal) * hint::black_box(0.5) < 0.0);
    }

    #[cfg(target_arch = "x86_64")]
    #[test]
    fn flush_modes_are_restored_when_the_load_panics() {
        let saved = FloatingPointEnvironment::current();
        assert_eq!(saved.control & FLUSH_MODES, 0);
        let unwound = panic::catch_unwind(|| {
            FloatingPointEnvironment::preserve_across(|| {
                set_flush_modes(saved);
                panic!("a library constructor failed after changing the modes");
            })
        });
        assert!(unwound.is_err());
        assert_eq!(FloatingPointEnvironment::current().modes(), saved.modes());
        assert_eq!(FloatingPointEnvironment::current().control & FLUSH_MODES, 0);
    }

    /// A sticky exception flag raised during the load is no changed mode: the
    /// environment is not rewritten, so the flag stays raised.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn sticky_status_flags_do_not_trigger_a_restore() {
        let saved = FloatingPointEnvironment::current();
        let clean = FloatingPointEnvironment {
            control: saved.control & !STATUS_FLAGS,
        };
        clean.restore();
        let third = FloatingPointEnvironment::preserve_across(|| {
            hint::black_box(1.0_f64) / hint::black_box(3.0_f64)
        });
        assert!(third > 0.333 && third < 0.334);
        let after = FloatingPointEnvironment::current();
        assert_eq!(after.modes(), clean.modes());
        assert_eq!(
            after.control & INEXACT,
            INEXACT,
            "the inexact flag stays raised"
        );
        saved.restore();
    }
}
