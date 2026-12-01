//! Wall-time split of one evaluation for profiling (`VAKINT_P_PHASES=1`):
//! each timed phase prints `vakint-phase <name> <seconds>` on stderr. Nothing
//! is measured unless the variable is set; values never depend on it.

use std::sync::OnceLock;
use std::time::{Duration, Instant};

/// Whether `VAKINT_P_PHASES` is set (read once per process).
pub(crate) fn enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| std::env::var_os("VAKINT_P_PHASES").is_some_and(|value| value != "0"))
}

/// The start of a timed phase; `None` when profiling is off.
pub(crate) fn start() -> Option<Instant> {
    enabled().then(Instant::now)
}

/// Print the wall time of `name` since `started`.
pub(crate) fn end(name: &str, started: Option<Instant>) {
    if let Some(started) = started {
        report(name, started.elapsed());
    }
}

/// Print an accumulated duration (and an optional count), with the resident
/// memory of the process at that moment.
pub(crate) fn report(name: &str, elapsed: Duration) {
    if enabled() {
        eprintln!(
            "vakint-phase {name} {:.6} rss_gib={:.2}",
            elapsed.as_secs_f64(),
            resident_gib()
        );
    }
}

/// `VmRSS` of this process in GiB (0 when unreadable).
pub(crate) fn resident_gib() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|status| {
            status
                .lines()
                .find(|line| line.starts_with("VmRSS:"))
                .and_then(|line| line.split_whitespace().nth(1))
                .and_then(|value| value.parse::<f64>().ok())
        })
        .map_or(0.0, |kib| kib / 1048576.0)
}

/// Time `work` as `name`.
pub(crate) fn time<T>(name: &str, work: impl FnOnce() -> T) -> T {
    let started = start();
    let value = work();
    end(name, started);
    value
}

/// The size of an expression at a phase boundary (`VAKINT_P_PHASES=1`):
/// `vakint-phase-info <name> terms=<top-level summands> bytes=<atom bytes>
/// dots=<distinct dot products> vectors=<distinct momenta>` on stderr. Dot
/// products: vakint's `dot(..)`, idenso's `spenso::dot(..)` and metrics
/// `spenso::g(Q(..), Q(..))` of two momenta; momenta: vakint's `k(i)`, `p(i)`
/// (with or without an index) and `Q(e, ..)`. Profiling only: one walk of
/// the expression, nothing when the variable is unset.
pub(crate) fn sizes(name: &str, atom: symbolica::atom::AtomView<'_>) {
    use symbolica::atom::{AtomCore, AtomView};
    if !enabled() {
        return;
    }
    let started = Instant::now();
    let terms = match atom {
        AtomView::Add(sum) => sum.get_nargs(),
        _ => 1,
    };
    let is_momentum = |view: AtomView<'_>| {
        matches!(view, AtomView::Fun(f)
            if f.get_symbol() == crate::symbols::S.k
                || f.get_symbol() == crate::symbols::S.p
                || f.get_symbol().get_name() == super::factorized::names::MOMENTUM)
    };
    let mut dots = std::collections::HashSet::new();
    let mut vectors = std::collections::HashSet::new();
    atom.visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            let symbol = f.get_symbol();
            let name = symbol.get_name();
            if symbol == crate::symbols::S.dot
                || name == "spenso::dot"
                || (name == super::factorized::names::METRIC
                    && f.get_nargs() == 2
                    && f.iter().all(|arg| is_momentum(arg)))
            {
                dots.insert(part.to_owned());
            } else if is_momentum(part) {
                vectors.insert(part.to_owned());
            }
        }
        true
    });
    eprintln!(
        "vakint-phase-info {name} terms={terms} bytes={} dots={} vectors={} walk_s={:.3}",
        atom.get_byte_size(),
        dots.len(),
        vectors.len(),
        started.elapsed().as_secs_f64()
    );
}
