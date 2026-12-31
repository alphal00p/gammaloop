use gammaloop_api::OneShot;

use color_eyre::Report;

/// Transparent Huge Page (THP) policy of the `gammaloop` executable on Linux.
///
/// On multi-GB runs, THP page faults and compaction can account for a large
/// share of kernel (`sys`) time. An early `.init_array` constructor therefore
/// sets `PR_SET_THP_DISABLE` for this process, before `main` and before any
/// allocator reserves its first arenas. `--allow-thp` (or
/// `GAMMALOOP_ALLOW_THP=1`) keeps the policy the process started with.
///
/// Linux inherits `PR_SET_THP_DISABLE` across `fork` and `execve`. Processes
/// spawned by `gammaloop` therefore run without THP too, and a policy already
/// set by a parent process or container is never overridden, even by
/// `--allow-thp`.
///
/// The constructor lives in the binary target only, so library consumers such
/// as the Python module never inherit it. It is not registered in `cfg(test)`
/// builds, so test harnesses do not run it either.
#[cfg(target_os = "linux")]
mod linux_thp_policy {
    use std::env;
    use std::ffi::{c_char, c_int, c_ulong, CStr};
    use std::io::Error as IoError;
    use std::sync::atomic::{AtomicI32, Ordering};

    use color_eyre::eyre::eyre;
    use color_eyre::Report;

    const PR_SET_THP_DISABLE: c_int = 41;
    const PR_GET_THP_DISABLE: c_int = 42;
    const ALLOW_THP_ENV: &CStr = c"GAMMALOOP_ALLOW_THP";

    const STATUS_DEFAULT_POLICY: i32 = 0;
    const STATUS_DISABLED: i32 = 1;
    const STATUS_PRCTL_FAILED: i32 = 2;
    const STATUS_INVALID_ENV: i32 = 3;
    const STATUS_GET_PRCTL_FAILED: i32 = 4;

    static STATUS: AtomicI32 = AtomicI32::new(STATUS_DEFAULT_POLICY);
    static PRCTL_ERRNO: AtomicI32 = AtomicI32::new(0);

    // SAFETY: the signatures match the C ABI of Linux libcs:
    // `char *getenv(const char *)`, whose result is only read here, and the
    // variadic `int prctl(int, ...)`.
    unsafe extern "C" {
        fn getenv(name: *const c_char) -> *const c_char;
        fn prctl(option: c_int, ...) -> c_int;
    }

    /// Parses a THP opt-in value (`GAMMALOOP_ALLOW_THP`) from raw bytes, without
    /// allocating, so that it can run from an `.init_array` constructor.
    ///
    /// Returns `Some(true)` to keep the kernel's THP policy, `Some(false)` to
    /// disable THP for the process, and `None` for an unrecognised value.
    fn parse_allow_thp(value: &[u8]) -> Option<bool> {
        let value = value.trim_ascii();
        let is = |word: &[u8]| value.eq_ignore_ascii_case(word);
        if value.is_empty() || is(b"0") || is(b"false") || is(b"no") || is(b"off") {
            Some(false)
        } else if is(b"1") || is(b"true") || is(b"yes") || is(b"on") {
            Some(true)
        } else {
            None
        }
    }

    /// Whether the process already has a THP-disable policy, which before
    /// [`set_thp_disable`] can only be inherited.
    ///
    /// The kernel returns 1 if THP is disabled, and since Linux 6.18 also 3 if
    /// it is disabled except for `madvise`d regions. A failed query returns its
    /// `errno`, since the current policy is then unknown.
    fn is_thp_disabled() -> Result<bool, i32> {
        // SAFETY: `PR_GET_THP_DISABLE` only reads a per-process flag; the unused
        // trailing arguments must be zero.
        let rc = unsafe {
            prctl(
                PR_GET_THP_DISABLE,
                0 as c_ulong,
                0 as c_ulong,
                0 as c_ulong,
                0 as c_ulong,
            )
        };
        if rc >= 0 {
            Ok(rc > 0)
        } else {
            Err(IoError::last_os_error().raw_os_error().unwrap_or(0))
        }
    }

    fn set_thp_disable(disable: bool) -> Result<(), i32> {
        let flag: c_ulong = disable.into();
        // SAFETY: `PR_SET_THP_DISABLE` only toggles a per-process flag; the
        // unused trailing arguments must be zero.
        let rc = unsafe {
            prctl(
                PR_SET_THP_DISABLE,
                flag,
                0 as c_ulong,
                0 as c_ulong,
                0 as c_ulong,
            )
        };
        if rc == 0 {
            Ok(())
        } else {
            Err(IoError::last_os_error().raw_os_error().unwrap_or(0))
        }
    }

    /// Runs before `main`: it may neither allocate nor touch Rust's `std::env`.
    #[cfg_attr(
        test,
        expect(
            dead_code,
            reason = "only the `.init_array` entry calls it, and tests do not register that entry"
        )
    )]
    extern "C" fn disable_thp_early() {
        // SAFETY: the environment is initialised before `.init_array` runs and
        // nothing modifies it concurrently this early.
        let raw = unsafe { getenv(ALLOW_THP_ENV.as_ptr()) };
        let allow_thp = if raw.is_null() {
            false
        } else {
            // SAFETY: `getenv` returns a NUL-terminated string.
            match parse_allow_thp(unsafe { CStr::from_ptr(raw) }.to_bytes()) {
                Some(allow) => allow,
                None => {
                    STATUS.store(STATUS_INVALID_ENV, Ordering::Relaxed);
                    return;
                }
            }
        };
        if allow_thp {
            return;
        }
        // Leaving the status untouched keeps `allow_thp` from clearing an
        // inherited policy that this process did not set. A policy that cannot
        // be queried is left alone for the same reason.
        match is_thp_disabled() {
            Ok(true) => return,
            Ok(false) => {}
            Err(errno) => {
                PRCTL_ERRNO.store(errno, Ordering::Relaxed);
                STATUS.store(STATUS_GET_PRCTL_FAILED, Ordering::Relaxed);
                return;
            }
        }
        match set_thp_disable(true) {
            Ok(()) => STATUS.store(STATUS_DISABLED, Ordering::Relaxed),
            Err(errno) => {
                PRCTL_ERRNO.store(errno, Ordering::Relaxed);
                STATUS.store(STATUS_PRCTL_FAILED, Ordering::Relaxed);
            }
        }
    }

    // This deliberately departs from the rule in `CONTRIBUTING.typ` against
    // hidden execution before `main`: the policy must be in place before the
    // allocator initialises its arenas, and the Rust runtime or a constructor of
    // any linked library may allocate before `main`. The priority also places it
    // ahead of the unprioritised `symbolica::initialize!` constructors.
    //
    // SAFETY: `.init_array` entries are called once as C functions, and the
    // entry is an `extern "C" fn()` that ignores the arguments some libcs pass.
    // Priorities up to 100 are reserved for the toolchain and the standard
    // library; 101 runs right after them, so libc and its environment are
    // ready, and before unprioritised constructors. The function neither
    // allocates nor uses `std::env` or other Rust runtime state, touches only
    // atomics and libc, and cannot unwind across the C ABI.
    #[cfg(not(test))]
    #[used]
    #[unsafe(link_section = ".init_array.00101")]
    static GAMMALOOP_CLI_DISABLE_THP: extern "C" fn() = disable_thp_early;

    /// Reports the outcome of the early constructor: an invalid
    /// `GAMMALOOP_ALLOW_THP` value is an error, a failed `prctl` only a warning.
    pub(super) fn check_startup_status() -> Result<(), Report> {
        match STATUS.load(Ordering::Relaxed) {
            STATUS_INVALID_ENV => {
                let value = env::var_os("GAMMALOOP_ALLOW_THP").unwrap_or_default();
                Err(eyre!(
                    "invalid GAMMALOOP_ALLOW_THP={value:?}: expected one of 0/1/false/true/no/yes/off/on"
                ))
            }
            STATUS_PRCTL_FAILED => {
                let errno = PRCTL_ERRNO.load(Ordering::Relaxed);
                eprintln!(
                    "warning: prctl(PR_SET_THP_DISABLE) failed ({}); continuing with the default THP policy",
                    IoError::from_raw_os_error(errno)
                );
                Ok(())
            }
            STATUS_GET_PRCTL_FAILED => {
                let errno = PRCTL_ERRNO.load(Ordering::Relaxed);
                eprintln!(
                    "warning: prctl(PR_GET_THP_DISABLE) failed ({}); leaving THP policy unchanged",
                    IoError::from_raw_os_error(errno)
                );
                Ok(())
            }
            _ => Ok(()),
        }
    }

    /// Undoes the early constructor (`--allow-thp`). A policy inherited from the
    /// parent process stays in place.
    pub(super) fn allow_thp() {
        if STATUS.load(Ordering::Relaxed) != STATUS_DISABLED {
            return;
        }
        match set_thp_disable(false) {
            Ok(()) => STATUS.store(STATUS_DEFAULT_POLICY, Ordering::Relaxed),
            Err(errno) => eprintln!(
                "warning: prctl(PR_SET_THP_DISABLE, 0) failed ({}); THP stays disabled",
                IoError::from_raw_os_error(errno)
            ),
        }
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn allow_thp_values_parse() {
            for value in ["", "  ", "0", "false", "No", " off "] {
                assert_eq!(parse_allow_thp(value.as_bytes()), Some(false), "{value:?}");
            }
            for value in ["1", "TRUE", "yes", " on\n"] {
                assert_eq!(parse_allow_thp(value.as_bytes()), Some(true), "{value:?}");
            }
            for value in ["2", "enable", "o n", "truthy"] {
                assert_eq!(parse_allow_thp(value.as_bytes()), None, "{value:?}");
            }
        }
    }
}

fn main() -> Result<(), Report> {
    if option_env!("NO_SYMBOLICA_OEM_LICENSE").is_none() {
        symbolica::set_application_key!("SO-227-gammaloop-2060.01.01-4IXECAD7GCKPJCGBEHWZPZSB3VOYGEWLSHPF54GQ2P2N6XRH4QWG4EHKY2MQQFRSP5SCHRTRNN5S7UJAMCLEKHSIQH3IXKKB3PAK6BI");
    }

    // Parse once with clap‑derive
    let cli = match OneShot::parse_env_with_capture() {
        Ok(cli) => cli,
        Err(error) => error.exit(),
    };

    // Checked after parsing, so that an invalid `GAMMALOOP_ALLOW_THP` does not
    // block `--help` and `--version`.
    #[cfg(target_os = "linux")]
    {
        linux_thp_policy::check_startup_status()?;
        if cli.cli.allow_thp {
            linux_thp_policy::allow_thp();
        }
    }

    cli.cli.run(cli.input_string)?;

    Ok(())
}
