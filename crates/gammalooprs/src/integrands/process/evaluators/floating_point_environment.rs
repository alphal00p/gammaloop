//! Isolation of the host floating-point environment from compiled evaluators.
//!
//! A shared library linked with `crtfastmath.o` sets the flush-to-zero and
//! denormals-are-zero modes from a constructor when it is loaded. GCC links
//! that object into libraries built with `-mdaz-ftz`, and before GCC 13 into
//! any library built with `-ffast-math` or `-funsafe-math-optimizations`.
//! The modes then hold for the loading thread and every thread it creates
//! later, so binary64 subnormals in host code, such as the conversion of
//! extended-precision results to `f64`, become zero. Loading every compiled
//! evaluator through [`FloatingPointEnvironment::preserve_across`] keeps the
//! host environment, including for libraries compiled by older states. Code
//! inside such a library may still use its own modes during a call.

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
use std::arch::asm;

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

    /// Run `load`, such as the `dlopen` of a compiled evaluator, and restore the
    /// environment of the current thread that library constructors changed.
    pub(crate) fn preserve_across<R>(load: impl FnOnce() -> R) -> R {
        let saved = Self::current();
        let loaded = load();
        let changed = Self::current();
        if changed != saved {
            crate::debug_tags!(#integration, #inspect;
                saved = format_args!("{:#x}", saved.control),
                changed = format_args!("{:#x}", changed.control),
                "Restored the floating-point environment changed by a compiled evaluator library"
            );
            saved.restore();
        }
        loaded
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
        // not break the memory safety of any code.
        unsafe {
            asm!(
                "ldmxcsr [{}]",
                in(reg) &raw const control,
                options(nostack, preserves_flags, readonly)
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
        // memory safety of any code.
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

#[cfg(test)]
mod tests {
    use std::hint;

    use super::*;

    /// The x86-64 flush-to-zero (bit 15) and denormals-are-zero (bit 6) modes.
    #[cfg(target_arch = "x86_64")]
    const FLUSH_MODES: u64 = (1 << 15) | (1 << 6);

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
        // Set the modes as the constructor of `crtfastmath.o` does.
        let loaded = FloatingPointEnvironment::preserve_across(|| {
            FloatingPointEnvironment {
                control: saved.control | FLUSH_MODES,
            }
            .restore();
            FloatingPointEnvironment::current()
        });
        assert_eq!(loaded.control & FLUSH_MODES, FLUSH_MODES);
        assert_eq!(FloatingPointEnvironment::current(), saved);
        assert!(hint::black_box(subnormal) != 0.0);
        // Flush-to-zero would turn this subnormal product into zero.
        assert!(hint::black_box(subnormal) * hint::black_box(0.5) < 0.0);
    }
}
