//! Diagnostics: with `VAKINT_LOWERING_CENSUS=<file>`, the stages that turn an
//! integrand into reduction input append one JSON line per call to `<file>`
//! (term counts, byte sizes, distinct structures). Off by default; the
//! checks below cost one relaxed load when off.

use std::sync::LazyLock;

use symbolica::atom::AtomView;

static PATH: LazyLock<Option<std::path::PathBuf>> =
    LazyLock::new(|| std::env::var_os("VAKINT_LOWERING_CENSUS").map(Into::into));

/// Whether the census is on.
pub fn enabled() -> bool {
    PATH.is_some()
}

/// The number of summands of an expression (1 for a non-sum, 0 for zero).
pub fn summands(view: AtomView<'_>) -> usize {
    match view {
        AtomView::Add(sum) => sum.get_nargs(),
        _ if view.is_zero() => 0,
        _ => 1,
    }
}

/// Append `{"stage": stage, ...fields}` to the census file.
pub fn record(stage: &str, fields: serde_json::Value) {
    use std::io::Write;
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let Some(path) = PATH.as_ref() else {
        return;
    };
    let mut fields = fields;
    if let serde_json::Value::Object(map) = &mut fields {
        map.insert("stage".into(), stage.into());
        map.insert(
            "thread".into(),
            format!("{:?}", std::thread::current().id()).into(),
        );
    }
    // The lock guards no data, only the order of the appends: a poisoned
    // lock (a panic while appending) still serializes them.
    let _guard = LOCK.lock();
    if let Ok(mut file) = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
    {
        let _ = writeln!(file, "{fields}");
    }
}

/// Diagnostics of the master orders a RustRed finalization required, collected
/// per EVALUATION (no effect on any result): the largest Laurent order of a
/// master integral required and the largest number of orders beyond its
/// leading power. A collector is attached to the calling thread
/// ([`start_master_collector`]) and inherited by the workers of the RustRed
/// pool (`rustred_evaluation::parallel::map_ordered_by_cost`), so that two
/// evaluations on two threads never exchange or erase each other's
/// measurement, and an evaluation without a collector records nothing.
/// The pair is updated under
/// one lock (never half of it).
#[derive(Debug, Default)]
pub struct MasterOrders {
    maxima: std::sync::Mutex<Option<(i64, i64)>>,
}

impl MasterOrders {
    fn note(&self, last: i64, depth: i64) {
        match self.maxima.lock() {
            Ok(mut maxima) => {
                *maxima = Some(match *maxima {
                    Some((l, d)) => (l.max(last), d.max(depth)),
                    None => (last, depth),
                });
            }
            Err(_) => log::warn!("vakint census: master-order collector poisoned, order not noted"),
        }
    }

    /// The recorded maxima; `None` (with a warning) for a poisoned collector,
    /// whose pair may be incomplete.
    fn get(&self) -> Option<(i64, i64)> {
        match self.maxima.lock() {
            Ok(maxima) => *maxima,
            Err(_) => {
                log::warn!("vakint census: master-order collector poisoned, orders dropped");
                None
            }
        }
    }
}

thread_local! {
    static MASTER_COLLECTOR: std::cell::RefCell<Option<std::sync::Arc<MasterOrders>>> =
        const { std::cell::RefCell::new(None) };
}

/// Attach a fresh collector of master orders to the calling thread (replacing
/// any previous one).
pub fn start_master_collector() {
    MASTER_COLLECTOR.with(|collector| {
        *collector.borrow_mut() = Some(std::sync::Arc::new(MasterOrders::default()));
    });
}

/// Detach the calling thread's collector: the largest master order and depth
/// it recorded (`None` when no master was required, or no collector).
pub fn take_master_collector() -> Option<(i64, i64)> {
    MASTER_COLLECTOR
        .with(|collector| collector.borrow_mut().take())
        .and_then(|collector| collector.get())
}

/// The calling thread's collector, for a worker of the RustRed pool.
pub(crate) fn inherited_master_collector() -> Option<std::sync::Arc<MasterOrders>> {
    MASTER_COLLECTOR.with(|collector| collector.borrow().clone())
}

/// Run `f` on a worker thread with the caller's collector attached; the
/// worker's own collector is restored afterwards.
pub(crate) fn with_master_collector<R>(
    collector: Option<std::sync::Arc<MasterOrders>>,
    f: impl FnOnce() -> R,
) -> R {
    let previous =
        MASTER_COLLECTOR.with(|slot| std::mem::replace(&mut *slot.borrow_mut(), collector));
    struct Restore(Option<std::sync::Arc<MasterOrders>>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0.take();
            MASTER_COLLECTOR.with(|slot| *slot.borrow_mut() = previous);
        }
    }
    let _restore = Restore(previous);
    f()
}

/// Record that a finalization required the master whose leading power is
/// `first` through the order `last`: nothing when the window is empty
/// (`last < first`: no coefficient of that master is substituted),
/// nothing without a collector on this thread.
pub fn note_required_master(first: i64, last: i64) {
    if last < first {
        return;
    }
    MASTER_COLLECTOR.with(|collector| {
        if let Some(collector) = collector.borrow().as_ref() {
            collector.note(last, last - first);
        }
    });
}

#[cfg(test)]
mod master_order_tests {
    use super::*;

    /// An empty master window is not a request.
    #[test]
    fn an_empty_master_window_is_not_recorded() {
        start_master_collector();
        note_required_master(-1, -2);
        assert_eq!(take_master_collector(), None);
        start_master_collector();
        note_required_master(-1, -2);
        note_required_master(-2, 0);
        assert_eq!(take_master_collector(), Some((0, 2)));
    }

    /// Two evaluations on two threads keep their own measurements; a thread
    /// without a collector records nothing and takes nothing from another.
    #[test]
    fn master_orders_are_not_exchanged_between_threads() {
        start_master_collector();
        note_required_master(0, 5);
        std::thread::scope(|scope| {
            scope.spawn(|| {
                note_required_master(0, 9);
                assert_eq!(take_master_collector(), None);
                start_master_collector();
                note_required_master(-1, 1);
                assert_eq!(take_master_collector(), Some((1, 2)));
            });
        });
        // a worker of this evaluation adds to it
        let collector = inherited_master_collector();
        std::thread::scope(|scope| {
            scope.spawn(move || with_master_collector(collector, || note_required_master(-2, 6)));
        });
        assert_eq!(take_master_collector(), Some((6, 8)));
    }
}
