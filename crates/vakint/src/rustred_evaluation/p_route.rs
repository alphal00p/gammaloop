//! The RustRed p route switches vakint sets by default (INBOX 311, review of
//! RustRed c69ef8ad9e by the p-integral team: identical results everywhere it
//! ran, never more instructions, about -18 % on the five-loop records with
//! both on):
//!
//! - `RUSTRED_P_ORBIT_ROUTES=off`: Route keys are not orbit-canonicalised
//!   (Apply keys still are). Set through RustRed's API,
//!   [`PLibrary::set_route_canonicalization`], on every library vakint opens;
//!   RustRed's step identity records it (`P_ORBIT_CANON_VERSION=..-apply..`).
//! - `RUSTRED_P_ROUTE_STAGED=1`: Route steps use RustRed's staged transport
//!   (the same children with the same weights as the one-step transport; only
//!   the recorded trace differs). RustRed has no API for it: it reads the
//!   variable once per process, when its first p engine is built. vakint sets
//!   the variable in its own process when it is unset, once, before its first
//!   p library is used ([`p_route`]).
//!
//! An explicit, non-empty variable is never changed: RustRed reads it as it
//! always did (`RUSTRED_P_ORBIT_ROUTES=on` and `RUSTRED_P_ROUTE_STAGED=0` are
//! the previous route). Both switches change neither a value nor a capture or
//! library identity, so the environment digests of GammaLoop (Δ store context,
//! sink validation) and beta (route digest) leave the names in
//! [`P_ROUTE_SWITCHES`] out; the effective setting is recorded in every stage
//! d) record ([`crate::p_integral::stages::ReduceStats::p_route`]).
//!
//! The same holds for RustRed c69ef8ad9e's `RUSTRED_MODULAR_POLY_SAMPLED_ABOVE`
//! (`off`/`0`: never replay a polynomial lift sampled, `n`: above `n` factors;
//! unset: RustRed's default 128), the escape hatch for the sampled replay's
//! memory: byte-identical results, no vakint default; an explicit value is
//! recorded in the stage d) record.
//!
//! [`PLibrary::set_route_canonicalization`]: rustred::propagator::library::PLibrary::set_route_canonicalization

use std::sync::OnceLock;

use rustred::propagator::library::PLibrary;

/// RustRed's switch of the orbit canonicalisation of Route keys.
pub const RUSTRED_P_ORBIT_ROUTES: &str = "RUSTRED_P_ORBIT_ROUTES";
/// RustRed's switch of the staged route transport.
pub const RUSTRED_P_ROUTE_STAGED: &str = "RUSTRED_P_ROUTE_STAGED";
/// RustRed's threshold of the sampled replay of polynomial lifts.
pub const RUSTRED_MODULAR_POLY_SAMPLED_ABOVE: &str = "RUSTRED_MODULAR_POLY_SAMPLED_ABOVE";
/// The value-neutral RustRed switches vakint defaults or records (module
/// documentation): never part of an environment digest.
pub const P_ROUTE_SWITCHES: [&str; 3] =
    [RUSTRED_P_ORBIT_ROUTES, RUSTRED_P_ROUTE_STAGED, RUSTRED_MODULAR_POLY_SAMPLED_ABOVE];

/// The route switches of this process: what vakint applies to its p
/// libraries, and whether each came from an explicit variable.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PRoute {
    /// Route keys orbit-canonicalised (RustRed's previous default).
    pub orbit_routes: bool,
    /// Route steps staged.
    pub route_staged: bool,
    /// `RUSTRED_P_ORBIT_ROUTES` was set explicitly.
    pub explicit_orbit_routes: bool,
    /// `RUSTRED_P_ROUTE_STAGED` was set explicitly.
    pub explicit_route_staged: bool,
}

impl PRoute {
    /// The defaults with explicit values `orbit` (trimmed) and `staged`
    /// (as it is, untrimmed) of the two variables (`None`: unset or empty).
    /// `staged` is read exactly as RustRed's engine reads it (staged unless
    /// the value is `0`, `off` or `false`; RustRed c85d3eaf2,
    /// `route_staged_requested`), so the record line names the transport
    /// RustRed runs; vakint applies the orbit switch itself.
    fn resolve(orbit: Option<&str>, staged: Option<&str>) -> Self {
        Self {
            orbit_routes: orbit.is_some_and(|v| !matches!(v, "0" | "off" | "no" | "false")),
            route_staged: staged.is_none_or(|v| !matches!(v, "0" | "off" | "false")),
            explicit_orbit_routes: orbit.is_some(),
            explicit_route_staged: staged.is_some(),
        }
    }

    /// The record line: `orbit_routes=<on|off> route_staged=<1|0>`, each
    /// value followed by `(env)` when it came from an explicit variable.
    pub fn line(&self) -> String {
        let source = |explicit: bool| if explicit { "(env)" } else { "" };
        format!(
            "orbit_routes={}{} route_staged={}{}",
            if self.orbit_routes { "on" } else { "off" },
            source(self.explicit_orbit_routes),
            if self.route_staged { "1" } else { "0" },
            source(self.explicit_route_staged)
        )
    }
}

/// An explicit, non-empty value of `name` (trimmed).
fn explicit(name: &str) -> Option<String> {
    std::env::var(name)
        .ok()
        .map(|v| v.trim().to_owned())
        .filter(|v| !v.is_empty())
}

/// An explicit value of `name` as it is (untrimmed: RustRed reads
/// `RUSTRED_P_ROUTE_STAGED` that way), [`explicit_value`].
fn explicit_raw(name: &str) -> Option<String> {
    explicit_value(std::env::var(name).ok())
}

/// A value that is empty or only white space counts as unset (vakint then
/// sets its default; RustRed would refuse it); any other value is kept as it
/// is.
fn explicit_value(value: Option<String>) -> Option<String> {
    value.filter(|v| !v.trim().is_empty())
}

/// The route switches of this process, resolved once. The first call sets
/// `RUSTRED_P_ROUTE_STAGED=1` in this process when the variable is unset,
/// empty or white space only, so that RustRed's first p engine reads it;
/// vakint calls it before
/// any p library it opens is used ([`apply`]). A RustRed p engine built in
/// this process before that call (not through vakint) keeps what it read.
pub fn p_route() -> PRoute {
    static ROUTE: OnceLock<PRoute> = OnceLock::new();
    *ROUTE.get_or_init(|| {
        let route = PRoute::resolve(
            explicit(RUSTRED_P_ORBIT_ROUTES).as_deref(),
            explicit_raw(RUSTRED_P_ROUTE_STAGED).as_deref(),
        );
        if !route.explicit_route_staged {
            // SAFETY: once per process (this OnceLock), before RustRed reads
            // the variable; std's environment lock orders it with every other
            // std::env access. GammaLoop and beta do not digest the name
            // (module documentation), so a snapshot taken before or after
            // this write records the same environment.
            unsafe { std::env::set_var(RUSTRED_P_ROUTE_STAGED, "1") };
        }
        route
    })
}

/// Apply this process's route switches to `library` (every library vakint
/// opens or is given, before its first request).
pub(crate) fn apply(library: &PLibrary) {
    library.set_route_canonicalization(p_route().orbit_routes);
}

/// The record line of the route `library` reduces with: its Route-key
/// canonicalisation as set now, the process's staged transport and, when set
/// explicitly, the sampled-replay threshold (` sampled_above=<value>(env)`).
pub(crate) fn record_line(library: &PLibrary) -> String {
    static SAMPLED_ABOVE: OnceLock<Option<String>> = OnceLock::new();
    let route = p_route();
    let line = PRoute {
        orbit_routes: library.route_canonicalization(),
        ..route
    }
    .line();
    match SAMPLED_ABOVE.get_or_init(|| explicit(RUSTRED_MODULAR_POLY_SAMPLED_ABOVE)) {
        Some(value) => format!("{line} sampled_above={value}(env)"),
        None => line,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Unset: both defaults on (Route keys not canonicalised, staged); an
    /// explicit value is read as RustRed reads it.
    #[test]
    fn route_defaults_and_explicit_values() {
        let unset = PRoute::resolve(None, None);
        assert!(!unset.orbit_routes && unset.route_staged);
        assert_eq!(unset.line(), "orbit_routes=off route_staged=1");
        let previous = PRoute::resolve(Some("on"), Some("0"));
        assert!(previous.orbit_routes && !previous.route_staged);
        assert_eq!(previous.line(), "orbit_routes=on(env) route_staged=0(env)");
        for off in ["0", "off", "no", "false"] {
            assert!(!PRoute::resolve(Some(off), None).orbit_routes, "{off}");
        }
        // The staged switch reads as RustRed's engine reads it: off only for
        // exactly 0, off, false (untrimmed, case-sensitive); on otherwise.
        for off in ["0", "off", "false"] {
            assert!(!PRoute::resolve(None, Some(off)).route_staged, "{off}");
        }
        for on in ["1", "on", "true", "yes", "no", "OFF", "False", " 0", "0 ", "off\n", " "] {
            assert!(PRoute::resolve(None, Some(on)).route_staged, "{on:?}");
        }
        assert_eq!(PRoute::resolve(Some("off"), Some("1")).line(), "orbit_routes=off(env) route_staged=1(env)");
        // Empty or white space only: unset (vakint sets its default `1`);
        // anything else is kept untrimmed.
        for unset in ["", " ", "\t", " \n "] {
            assert_eq!(explicit_value(Some(unset.to_owned())), None, "{unset:?}");
        }
        assert_eq!(explicit_value(None), None);
        for kept in ["0", " 0", "off\n", "1"] {
            assert_eq!(
                explicit_value(Some(kept.to_owned())).as_deref(),
                Some(kept),
                "{kept:?}"
            );
        }
    }
}
