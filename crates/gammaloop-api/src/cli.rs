use gammaloop_api::OneShot;

use color_eyre::Report;

#[cfg(all(target_os = "linux", not(test)))]
mod linux_thp_policy {
    use std::sync::atomic::{AtomicI32, Ordering};

    // 0 = not run / allowed, 1 = disabled ok, 2 = prctl failed, 3 = invalid MIMALLOC_ALLOW_THP
    static INIT_STATUS: AtomicI32 = AtomicI32::new(0);
    static PRCTL_RC: AtomicI32 = AtomicI32::new(0);

    /// Executable-only early startup hook: disables Transparent Huge Pages for
    /// the `gammaloop` CLI process before mimalloc's `.init_array` reserves its
    /// initial arena, unless `MIMALLOC_ALLOW_THP` explicitly opts in. Library
    /// crates and test hosts never link this hook.
    #[used]
    #[link_section = ".init_array.00101"]
    static GAMMALOOP_CLI_DISABLE_THP: extern "C" fn() = {
        extern "C" fn disable_thp_early() {
            extern "C" {
                fn getenv(name: *const std::ffi::c_char) -> *const std::ffi::c_char;
                // Exact Linux C variadic ABI: `int prctl(int op, ...)`
                fn prctl(option: std::ffi::c_int, ...) -> std::ffi::c_int;
            }
            unsafe {
                let raw = getenv(c"MIMALLOC_ALLOW_THP".as_ptr());
                let allow_thp = if raw.is_null() {
                    false
                } else {
                    let bytes = std::ffi::CStr::from_ptr(raw).to_bytes();
                    // THE parser of the switch, shared with the run identity's record
                    match gammalooprs::engine_switches::parse_allow_thp_bytes(bytes) {
                        Some(allow) => allow,
                        None => {
                            INIT_STATUS.store(3, Ordering::Relaxed);
                            return;
                        }
                    }
                };
                if allow_thp {
                    INIT_STATUS.store(0, Ordering::Relaxed);
                    return;
                }
                const PR_SET_THP_DISABLE: std::ffi::c_int = 41;
                let rc = prctl(
                    PR_SET_THP_DISABLE,
                    1 as std::ffi::c_ulong,
                    0 as std::ffi::c_ulong,
                    0 as std::ffi::c_ulong,
                    0 as std::ffi::c_ulong,
                );
                let _ = gammalooprs::disable_mimalloc_thp_option();
                if rc != 0 {
                    PRCTL_RC.store(rc, Ordering::Relaxed);
                    INIT_STATUS.store(2, Ordering::Relaxed);
                } else {
                    INIT_STATUS.store(1, Ordering::Relaxed);
                }
            }
        }
        disable_thp_early
    };

    pub fn check_startup_status() -> Result<(), color_eyre::Report> {
        match INIT_STATUS.load(Ordering::Relaxed) {
            3 => {
                let val = std::env::var("MIMALLOC_ALLOW_THP").unwrap_or_default();
                Err(eyre::eyre!(
                    "invalid MIMALLOC_ALLOW_THP={val:?}: expected one of 0/1/false/true/off/on/no/yes"
                ))
            }
            2 => {
                let rc = PRCTL_RC.load(Ordering::Relaxed);
                eprintln!(
                    "warning: prctl(PR_SET_THP_DISABLE) returned {rc}; continuing with default THP policy"
                );
                Ok(())
            }
            _ => Ok(()),
        }
    }
}

fn main() -> Result<(), Report> {
    #[cfg(all(target_os = "linux", not(test)))]
    linux_thp_policy::check_startup_status()?;

    if option_env!("NO_SYMBOLICA_OEM_LICENSE").is_none() {
        symbolica::set_application_key!("SO-227-gammaloop-2060.01.01-4IXECAD7GCKPJCGBEHWZPZSB3VOYGEWLSHPF54GQ2P2N6XRH4QWG4EHKY2MQQFRSP5SCHRTRNN5S7UJAMCLEKHSIQH3IXKKB3PAK6BI");
    }

    // Parse once with clap‑derive
    let cli = OneShot::parse_env_with_capture()?;

    if let Err(e) = cli.cli.run(cli.input_string) {
        eprintln!("{:?}", e);
        // a failed command (or session start) is a failed run: a caller that reads only the exit status must see it
        std::process::exit(1);
    }

    Ok(())
}
