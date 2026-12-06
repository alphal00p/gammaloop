//! One scoped native observer feeds optional presentation.

use std::{
    collections::VecDeque,
    io,
    sync::{
        Arc, Mutex, OnceLock,
        atomic::{AtomicBool, AtomicUsize, Ordering},
        mpsc::{self, SyncSender},
    },
    thread::{self, JoinHandle},
    time::{Duration, Instant},
};

use rustred::solver::{
    CandidateRoutedActivity as Activity, CandidateRoutedApplicationEnvelope as Envelope,
    CandidateRoutedApplicationEvent as Event, CandidateRoutedApplicationObserver as Observer,
    CandidateRoutedApplicationStatus as Status, CandidateRoutedObservationOptions,
    CandidateRoutedObserverControl as Control, CandidateRoutedObserverStatus,
    CandidateRoutedWorkRef,
};
use symbolica::atom::AtomView;

use super::{
    ApiStatus, CallerExpressionSample, DfsCacheCounts, DisplaySnapshot, FrontierCount,
    MonitorState, MonitorStatus, NativeCollectionSample, OrderedReductionSample,
    RustRedMonitorDisplay, RustRedMonitorOptions, ScopeKind, StoredStateSample,
    model::{NATIVE_STAGE, RunConfig, classify_stage},
};
use crate::VakintError;

#[derive(Default)]
struct Pending {
    display: DisplaySnapshot,
    document: Option<serde_json::Value>,
    dirty: bool,
    native_dirty: bool,
    caller_phase: String,
    last_document_at: Option<Duration>,
    events: VecDeque<String>,
    fault: Option<String>,
    last_cycle: Option<serde_json::Value>,
    last_node_completion: Option<serde_json::Value>,
    force_publish: bool,
}

struct Shared {
    pending: Mutex<Pending>,
    active: AtomicBool,
    stopping: AtomicBool,
    started: Instant,
    publisher_owner: u64,
    scope_kind: ScopeKind,
}

impl Shared {
    fn new() -> Self {
        Self::scoped(ScopeKind::Api)
    }

    fn scoped(kind: ScopeKind) -> Self {
        let mut pending = Pending::default();
        pending.display.scope_kind = kind;
        pending.display.api_status = if kind == ScopeKind::Api {
            ApiStatus::Running
        } else {
            ApiStatus::NotStarted
        };
        Self {
            pending: Mutex::new(pending),
            active: AtomicBool::new(true),
            stopping: AtomicBool::new(false),
            started: Instant::now(),
            publisher_owner: super::publication::FileLease::next_owner(),
            scope_kind: kind,
        }
    }

    fn pending(&self) -> std::sync::MutexGuard<'_, Pending> {
        self.pending
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    fn try_pending(&self) -> Option<std::sync::MutexGuard<'_, Pending>> {
        match self.pending.try_lock() {
            Ok(pending) => Some(pending),
            Err(std::sync::TryLockError::Poisoned(error)) => Some(error.into_inner()),
            Err(std::sync::TryLockError::WouldBlock) => None,
        }
    }

    fn fault(&self, message: String) {
        self.pending().fault = Some(message);
        self.active.store(false, Ordering::Relaxed);
    }
}

/// Owned queue capability, not a second observer or a stored callback.
#[derive(Clone)]
struct MonitorHandle {
    shared: Arc<Shared>,
    wake: SyncSender<()>,
    interval: Duration,
}

impl MonitorHandle {
    fn observe(&self, envelope: &Envelope<'_>) -> Result<Control, ()> {
        if !self.shared.active.load(Ordering::Relaxed) {
            return if self.shared.pending().fault.is_some() {
                Err(())
            } else {
                Ok(Control::Detach)
            };
        }
        let mut pending = self.shared.pending();
        if envelope.activity == Activity::Caller
            && let Some(phase) = envelope.caller_phase
        {
            pending.caller_phase = phase.to_owned();
        }
        let initial = MonitorContext::is_initial_snapshot(envelope);
        let admission_start = MonitorContext::is_saved_admission_start(envelope);
        let forced = initial || admission_start
            // A fast native batch still has one coherent final quantitative
            // sample, even when its regular sampling interval has not elapsed.
            || (matches!(envelope.event, Event::CoreFinished)
                && envelope.activity != Activity::Caller
                && envelope.caller_phase.is_none())
            || matches!(
                envelope.event,
                Event::RequestFinished | Event::CycleDetected
            );
        pending.force_publish |= initial
            || admission_start
            || matches!(envelope.event, Event::CycleDetected)
            || (envelope.activity == Activity::Caller && envelope.request_finished);
        let due = forced
            || pending
                .last_document_at
                .is_none_or(|last| envelope.elapsed.saturating_sub(last) >= self.interval);
        if let Event::NodeCompleted(source) = envelope.event
            && let Some(work) = envelope.current
        {
            let key = work.target();
            let (kind, owner) = match work {
                CandidateRoutedWorkRef::Route(_) => ("route", None),
                CandidateRoutedWorkRef::Apply { owner_sector, .. } => (
                    "apply",
                    Some(owner_sector.iter().copied().take(15).collect::<Vec<_>>()),
                ),
            };
            pending.last_node_completion = Some(serde_json::json!({
                "scope": "last observed native completion; not complete event history",
                "sequence": envelope.sequence,
                "elapsed_seconds": envelope.elapsed.as_secs_f64(),
                "family_fingerprint": envelope.family_fingerprint,
                "kind": kind, "owner_sector": owner,
                "powers": key.powers().iter().copied().take(15).collect::<Vec<_>>(),
                "arity": key.powers().len(), "truncated": key.powers().len() > 15,
                "degrees": envelope.degrees.map(|d| serde_json::json!({
                    "R": d.numerator_rank.to_string(), "A": d.positive_power_sum.to_string(), "D": d.power_difference.to_string()
                })),
                "source": format!("{source:?}"), "activity": format!("{:?}", envelope.activity),
            }));
        }
        update_display(&mut pending, envelope, due, initial);
        pending.native_dirty = true;
        pending.dirty = true;
        drop(pending);
        let _ = self.wake.try_send(());
        // Project borrowed native metadata outside the presentation lock. A
        // slow projection cannot prevent clocks, OS sampling or detach input.
        if due {
            let document = rustred_app::saved_application_observation_document(envelope);
            let mut pending = self.shared.pending();
            if matches!(envelope.event, Event::CycleDetected) {
                pending.last_cycle = Some(document.clone());
            }
            pending.document = Some(document);
            pending.last_document_at = Some(envelope.elapsed);
            pending.dirty = true;
        }
        let _ = self.wake.try_send(());
        Ok(Control::Continue)
    }
}

/// The step cache the run actually uses under `cache`; this mirrors the
/// configurations `OrderedCacheRegistry::cache` opens.
fn step_cache_label(cache: &crate::OrderedCacheSettings) -> String {
    match (cache.mode, &cache.directory) {
        // Read-only replay needs saved records: without a directory the
        // registry opens each program's accepted shipped cache in place, and
        // no cache at all when shipped caches are not used.
        (crate::OrderedCacheMode::ReadOnly, None) if cache.shipped => {
            "read-only (shipped caches only)".into()
        }
        (crate::OrderedCacheMode::ReadOnly, None) => "off (read-only needs a directory)".into(),
        (crate::OrderedCacheMode::ReadWrite, None) => format!("{} (in memory)", cache.mode),
        (mode, _) => mode.to_string(),
    }
}

/// Caller-owned loop telemetry from the existing per-call presentation owner.
/// It carries no expressions, callbacks, native cache or reduction capability.
pub(crate) struct CallerProgress {
    handle: MonitorHandle,
}

impl CallerProgress {
    /// Show the settings of the observed evaluation: worker count, Ordered
    /// weight arithmetic and step-cache mode. Presentation only.
    pub(crate) fn configure(&self, settings: &crate::VakintSettings) {
        if !self.handle.shared.active.load(Ordering::Relaxed) {
            return;
        }
        let mut pending = self.handle.shared.pending();
        pending.display.run = Some(RunConfig {
            n_cores: settings.n_cores,
            arithmetic: settings.ordered_weight_arithmetic.to_string(),
            step_cache: step_cache_label(&settings.ordered_cache),
        });
        pending.dirty = true;
        drop(pending);
        let _ = self.handle.wake.try_send(());
    }

    /// Outer loop/mode groups have a known total before ordered dispatch. This
    /// counter survives nested activities and never changes native clocks.
    pub(crate) fn ordered_batch(&self, completed: usize, total: usize, scope: &str) {
        if completed > total || !self.handle.shared.active.load(Ordering::Relaxed) {
            return;
        }
        let mut pending = self.handle.shared.pending();
        pending.display.ordered_batches = Some(super::CallerWork {
            phase: scope.to_owned(),
            completed,
            total,
            unit: "ordered batches completed".into(),
            sampled_at: self.handle.shared.started.elapsed(),
        });
        if completed < total {
            pending.display.reduction_cohorts = None;
            pending.display.ordered = None;
        }
        pending.dirty = true;
        drop(pending);
        let _ = self.handle.wake.try_send(());
    }

    /// Completion of compatible scalar carriers within the current collected
    /// batch. Publish at iteration entry and after the loop, so prior locals
    /// have actually dropped and errors never announce unfinished cohorts.
    pub(crate) fn cohorts(&self, completed: usize, total: usize) {
        if completed > total || !self.handle.shared.active.load(Ordering::Relaxed) {
            return;
        }
        let mut pending = self.handle.shared.pending();
        pending.display.reduction_cohorts = Some(super::CallerWork {
            phase: "current collected ordered batch".into(),
            completed,
            total,
            unit: "compatible scalar cohorts completed".into(),
            sampled_at: self.handle.shared.started.elapsed(),
        });
        if completed < total {
            pending.display.ordered = None;
        }
        pending.dirty = true;
        drop(pending);
        let _ = self.handle.wake.try_send(());
    }

    pub(crate) fn phase(&self, phase: &str, total: usize, unit: &str) -> CallerPhase<'_> {
        let mut progress = CallerPhase {
            owner: self,
            phase: phase.to_owned(),
            total,
            unit: unit.to_owned(),
            last: Instant::now(),
        };
        progress.publish(0);
        progress
    }
}

pub(crate) struct CallerPhase<'a> {
    owner: &'a CallerProgress,
    phase: String,
    total: usize,
    unit: String,
    last: Instant,
}

impl CallerPhase<'_> {
    pub(crate) fn completed(&mut self, completed: usize) {
        if completed == self.total || self.last.elapsed() >= Duration::from_secs(1) {
            self.publish(completed);
        }
    }

    pub(crate) fn completed_expression(
        &mut self,
        completed: usize,
        expression: AtomView<'_>,
        observer: Option<&mut Observer<'_>>,
    ) {
        if completed == self.total || self.last.elapsed() >= Duration::from_secs(1) {
            // A real completed caller item, not a UI heartbeat. Read the
            // existing partial contribution's headers on its owning thread.
            MonitorContext::native_phase(observer, &self.phase, Some(expression));
            self.publish(completed);
        }
    }

    fn publish(&mut self, completed: usize) {
        let handle = &self.owner.handle;
        if !handle.shared.active.load(Ordering::Relaxed) {
            return;
        }
        let mut pending = handle.shared.pending();
        if pending.display.phase != self.phase || completed > self.total {
            return;
        }
        pending.display.caller_work = Some(super::CallerWork {
            phase: self.phase.clone(),
            completed,
            total: self.total,
            unit: self.unit.clone(),
            sampled_at: handle.shared.started.elapsed(),
        });
        // A caller counter does not refresh a native event/rate clock.
        pending.dirty = true;
        self.last = Instant::now();
        drop(pending);
        let _ = handle.wake.try_send(());
    }
}

/// Monitors whose threads run in this process (BOUND: a memory bound with
/// isolation forks; a vakint monitor's threads work beside the call).
static ACTIVE_MONITORS: AtomicUsize = AtomicUsize::new(0);

/// Whether a vakint monitor's threads run in this process.
pub(crate) fn monitors_active() -> bool {
    ACTIVE_MONITORS.load(Ordering::SeqCst) > 0
}

/// One counted monitor of [`ACTIVE_MONITORS`], shared by its holders: the
/// scope (`MonitorContext::run_scoped`), the monitor's worker thread, and
/// each thread the worker starts (the OS resources sampler, the snapshot
/// publisher), whose share ends with the thread's work. The count goes back
/// when the last share is dropped: after the worker was joined, and after a
/// sampler or publisher left running past its bounded shutdown (never waited
/// for without a bound) has ended too.
pub(super) struct MonitorCount(&'static AtomicUsize);

impl MonitorCount {
    fn start() -> Arc<Self> {
        Self::start_on(&ACTIVE_MONITORS)
    }

    fn start_on(counter: &'static AtomicUsize) -> Arc<Self> {
        counter.fetch_add(1, Ordering::SeqCst);
        Arc::new(Self(counter))
    }
}

impl Drop for MonitorCount {
    fn drop(&mut self) {
        self.0.fetch_sub(1, Ordering::SeqCst);
    }
}

thread_local! {
    /// The share of a monitor's worker thread ([`MonitorCount`]), dropped
    /// when the thread exits; the threads it starts take theirs from it
    /// ([`count_share`]).
    static WORKER_COUNT: std::cell::RefCell<Option<Arc<MonitorCount>>> =
        const { std::cell::RefCell::new(None) };
}

/// A share of the monitor count for a thread that a monitor's worker thread
/// starts (`None` on any other thread).
pub(super) fn count_share() -> Option<Arc<MonitorCount>> {
    WORKER_COUNT
        .try_with(|share| share.borrow().clone())
        .ok()
        .flatten()
}

pub(crate) struct MonitorContext {
    handle: Option<MonitorHandle>,
    worker: Option<JoinHandle<()>>,
}

/// One caller-thread monitor for preparation, reduction and final durable output.
/// Native observer types and symbolic values never leave this borrowed scope.
pub struct RustRedMonitorScope<'scope, 'observer> {
    observation: Option<&'scope mut Observer<'observer>>,
    progress: Option<&'scope CallerProgress>,
    handle: Option<MonitorHandle>,
    _caller_thread: std::marker::PhantomData<std::rc::Rc<()>>,
}

/// An actual completed/total caller loop, sharing its scope's existing owner.
pub struct RustRedMonitorWork<'scope> {
    inner: Option<CallerPhase<'scope>>,
}

impl RustRedMonitorWork<'_> {
    pub fn completed(&mut self, completed: usize) {
        if let Some(inner) = &mut self.inner {
            inner.completed(completed);
        }
    }
}

impl RustRedMonitorScope<'_, '_> {
    /// Errors from the operation are returned unchanged. Only invalid monitor
    /// options require conversion from VakintError. Omission starts no workers.
    pub fn run<T, E>(
        options: &RustRedMonitorOptions,
        operation: impl FnOnce(&mut RustRedMonitorScope<'_, '_>) -> Result<T, E>,
    ) -> Result<T, E>
    where
        E: From<VakintError>,
    {
        options.validate().map_err(|error| {
            E::from(VakintError::EvaluationError(format!(
                "invalid RustRed monitor options: {error}"
            )))
        })?;
        MonitorContext::run_scoped(options, ScopeKind::Job, |observation, progress, handle| {
            operation(&mut RustRedMonitorScope {
                observation,
                progress,
                handle,
                _caller_thread: std::marker::PhantomData,
            })
        })
    }

    /// Identify the current operation without inventing a work counter or ETA.
    pub fn phase(&mut self, phase: &str) {
        MonitorContext::native_phase(self.observation.as_deref_mut(), phase, None);
    }

    /// Read only the existing Atom's headers on its current owning thread.
    pub fn expression_phase(&mut self, phase: &str, expression: AtomView<'_>) {
        MonitorContext::native_phase(self.observation.as_deref_mut(), phase, Some(expression));
    }

    pub fn work_phase(&mut self, phase: &str, total: usize, unit: &str) -> RustRedMonitorWork<'_> {
        self.phase(phase);
        RustRedMonitorWork {
            inner: self.progress.map(|owner| owner.phase(phase, total, unit)),
        }
    }

    pub(crate) fn evaluate<T>(
        &mut self,
        operation: impl FnOnce(
            Option<&mut Observer<'_>>,
            Option<&CallerProgress>,
        ) -> Result<T, VakintError>,
    ) -> Result<T, VakintError> {
        self.api_status(ApiStatus::Running);
        let result = operation(self.observation.as_deref_mut(), self.progress);
        self.api_status(if result.is_ok() {
            ApiStatus::Succeeded
        } else {
            ApiStatus::Failed
        });
        result
    }

    fn api_status(&self, status: ApiStatus) {
        if let Some(handle) = &self.handle {
            let mut pending = handle.shared.pending();
            pending.display.api_status = status;
            if status == ApiStatus::Running {
                pending.display.ordered_batches = None;
                pending.display.reduction_cohorts = None;
                pending.display.ordered = None;
            }
            pending.dirty = true;
            drop(pending);
            let _ = handle.wake.try_send(());
        }
    }
}

impl MonitorContext {
    pub(crate) fn run<T>(
        options: &RustRedMonitorOptions,
        operation: impl FnOnce(
            Option<&mut Observer<'_>>,
            Option<&CallerProgress>,
        ) -> Result<T, VakintError>,
    ) -> Result<T, VakintError> {
        Self::run_scoped(options, ScopeKind::Api, |observation, progress, _| {
            operation(observation, progress)
        })
    }

    fn run_scoped<T, E>(
        options: &RustRedMonitorOptions,
        kind: ScopeKind,
        operation: impl FnOnce(
            Option<&mut Observer<'_>>,
            Option<&CallerProgress>,
            Option<MonitorHandle>,
        ) -> Result<T, E>,
    ) -> Result<T, E>
    where
        E: From<VakintError>,
    {
        // Collection is an explicit per-call option; general log verbosity
        // cannot enable an observer.
        if !options.enabled() {
            return operation(None, None, None);
        }
        // Counted from before the monitor's threads start until the last of
        // them has ended (BOUND: isolation is refused while it counts;
        // [`MonitorCount`]). Declared before the context, so that the
        // scope's share ends after the context's worker was joined.
        let counted = MonitorCount::start();
        let mut context = Some(if kind == ScopeKind::Api {
            Self::new(options, Arc::clone(&counted))
        } else {
            Self::new_scoped(options, kind, Arc::clone(&counted))
        });
        let handle = context.as_ref().and_then(|context| context.handle.clone());
        if handle.is_none() {
            drop(context);
            drop(counted);
            return operation(None, None, None);
        }
        let phase_handle = handle.clone();
        let progress = handle.clone().map(|handle| CallerProgress { handle });
        let mut callback = move |envelope: &Envelope<'_>| match &handle {
            Some(handle) => handle.observe(envelope),
            None => Ok(Control::Continue),
        };
        let (result, observer_status) = {
            let observation = CandidateRoutedObservationOptions {
                interval: options.interval,
                ..Default::default()
            };
            let mut observer = Observer::new(observation, &mut callback);
            Self::native_phase(Some(&mut observer), "request_start", None);
            let result = operation(Some(&mut observer), progress.as_ref(), phase_handle.clone());
            let phase = phase_handle
                .as_ref()
                .map(|handle| handle.shared.pending().caller_phase.clone())
                .unwrap_or_default();
            let mut final_event = Envelope::new(Event::RequestFinished, "");
            final_event.activity = Activity::Caller;
            final_event.caller_phase = Some(&phase);
            final_event.request_finished = true;
            final_event.status = if result.is_ok() {
                Status::Succeeded
            } else {
                Status::Failed
            };
            final_event.snapshot = observer.last_snapshot();
            final_event.metrics = observer.last_metrics();
            final_event.stored_state = observer.last_stored_state();
            observer.emit(final_event);
            (result, observer.status())
        };
        if let CandidateRoutedObserverStatus::Faulted(fault) = observer_status
            && let Some(handle) = &phase_handle
        {
            handle
                .shared
                .fault(format!("native observer disabled: {fault:?}"));
        }
        if let Some(context) = &mut context {
            context.finish();
        }
        result
    }

    fn is_initial_snapshot(envelope: &Envelope<'_>) -> bool {
        envelope.activity != Activity::Caller
            && envelope.caller_phase.is_none()
            && matches!(envelope.event, Event::Snapshot)
            && envelope
                .snapshot
                .is_some_and(|snapshot| snapshot.sequence == 1)
    }

    fn is_saved_admission_start(envelope: &Envelope<'_>) -> bool {
        // PreparedSavedApplication clears the observer's native summary before
        // this boundary. Preflight can fail without producing a new core sample.
        envelope.activity == Activity::Admission
            && envelope.event == Event::ActivityStarted
            && envelope.caller_phase == Some("entry_admission")
            && envelope.snapshot.is_none()
            && envelope.stored_state.is_none()
    }

    pub(crate) fn native_phase(
        observer: Option<&mut Observer<'_>>,
        phase: &str,
        expression: Option<AtomView<'_>>,
    ) {
        if let Some(observer) = observer
            && observer.status() == CandidateRoutedObserverStatus::Active
        {
            let mut event = Envelope::new(Event::CallerProgress, "");
            event.activity = Activity::Caller;
            event.caller_phase = Some(phase);
            if let Some(expression) = expression {
                // Read existing encoded headers, never format or construct an
                // expression for telemetry. These are caller Atom units, not
                // Native coefficient clone bounds or distinct integral keys.
                event.complexity.terms = Some(expression.nterms());
                event.complexity.encoded_expression_bytes = Some(expression.get_byte_size());
            }
            observer.emit(event);
        }
    }

    fn new(options: &RustRedMonitorOptions, count: Arc<MonitorCount>) -> Self {
        Self::new_scoped(options, ScopeKind::Api, count)
    }

    fn new_scoped(
        options: &RustRedMonitorOptions,
        kind: ScopeKind,
        count: Arc<MonitorCount>,
    ) -> Self {
        let shared = Arc::new(if kind == ScopeKind::Api {
            Shared::new()
        } else {
            Shared::scoped(kind)
        });
        let (wake, receiver) = mpsc::sync_channel(1);
        let handle = MonitorHandle {
            shared: Arc::clone(&shared),
            wake,
            interval: options.interval,
        };
        let options = options.clone();
        let worker_shared = Arc::clone(&shared);
        match thread::Builder::new()
            .name("vakint-monitor".into())
            .spawn(move || {
                // The worker's share of the monitor count, held until this
                // thread exits; the threads it starts take theirs from it.
                WORKER_COUNT.with(|share| *share.borrow_mut() = Some(count));
                let worker_state = Arc::clone(&worker_shared);
                if std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    worker(worker_state, receiver, options)
                }))
                .is_err()
                {
                    worker_shared.fault("presentation worker panicked".into());
                }
            }) {
            Ok(worker) => Self {
                handle: Some(handle),
                worker: Some(worker),
            },
            Err(error) => {
                handle
                    .shared
                    .fault(format!("monitor could not start: {error}"));
                Self {
                    handle: Some(handle),
                    worker: None,
                }
            }
        }
    }

    fn finish(&mut self) {
        if let Some(handle) = &self.handle {
            handle.shared.stopping.store(true, Ordering::Relaxed);
            let _ = handle.wake.try_send(());
        }
        if let Some(worker) = self.worker.take()
            && worker.join().is_err()
            && let Some(handle) = &self.handle
        {
            handle
                .shared
                .fault("monitor worker unwound; scientific result is unchanged".into());
        }
        // A detached publisher may still own stderr's global lock. Delivering
        // a synchronous logger warning here could wait on that same sink and
        // undo the bounded diagnostic shutdown. Keep faults in the owner state.
        self.handle = None;
    }
}

impl Drop for MonitorContext {
    fn drop(&mut self) {
        self.finish();
    }
}

fn worker(shared: Arc<Shared>, receiver: mpsc::Receiver<()>, options: RustRedMonitorOptions) {
    worker_with_publisher(
        shared,
        receiver,
        options,
        super::publication::SnapshotPublisher::new,
    );
}

fn worker_with_publisher(
    shared: Arc<Shared>,
    receiver: mpsc::Receiver<()>,
    options: RustRedMonitorOptions,
    make_publisher: impl FnOnce(
        &RustRedMonitorOptions,
        bool,
        u64,
    ) -> io::Result<super::publication::SnapshotPublisher>,
) {
    let mut state = MonitorState::default();
    state.latest.scope_kind = shared.scope_kind;
    state.latest.api_status = if shared.scope_kind == ScopeKind::Api {
        ApiStatus::Running
    } else {
        ApiStatus::NotStarted
    };
    let file_enabled = options.progress_snapshot.is_some();
    // Consumers that do not need the terminal: they keep the monitor running
    // when the terminal display is unavailable or detached.
    let headless_consumer = file_enabled || options.progress_sink.is_some();
    let mut stderr_json = false;
    #[cfg(feature = "progress-tui")]
    let mut terminal = if options.display == RustRedMonitorDisplay::Tui {
        match super::tui::TerminalGuard::enter() {
            Ok(terminal) => Some(terminal),
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => {
                // Another UI owns this terminal; never write JSON into it.
                if !headless_consumer {
                    shared.active.store(false, Ordering::Relaxed);
                }
                None
            }
            Err(_) => {
                // No terminal (a notebook, a pipe, TERM=dumb): the display is
                // off. A JSON stream would flood the caller's output instead.
                if !headless_consumer {
                    shared.active.store(false, Ordering::Relaxed);
                }
                None
            }
        }
    } else {
        None
    };
    #[cfg(not(feature = "progress-tui"))]
    if options.display == RustRedMonitorDisplay::Tui && !headless_consumer {
        shared.active.store(false, Ordering::Relaxed);
    }
    if options.display == RustRedMonitorDisplay::Json && !file_enabled {
        stderr_json = true;
    }
    let publisher = match make_publisher(&options, stderr_json, shared.publisher_owner) {
        Ok(publisher) => publisher,
        Err(error) => {
            shared.fault(error.to_string());
            return;
        }
    };
    let no_color = options.no_color || std::env::var_os("NO_COLOR").is_some();
    let mut last_document = None;
    let mut last_cycle = None;
    let mut last_node_completion = None;
    let mut document_received = Duration::ZERO;
    let mut last_publish = None::<Instant>;
    let heartbeat = options
        .interval
        .clamp(Duration::from_millis(100), Duration::from_secs(1));
    // Task-scoped presentation input only, captured once. This never arms a guard.
    let guard_snapshot =
        std::env::var_os("VAKINT_RESOURCE_GUARD_SNAPSHOT").map(std::path::PathBuf::from);
    let resources = ResourceTask::new(
        std::process::id(),
        guard_snapshot,
        heartbeat,
        shared.started,
    )
    .ok();
    loop {
        if !shared.stopping.load(Ordering::Relaxed) {
            let _ = receiver.recv_timeout(Duration::from_millis(50));
        }
        let update = {
            shared.try_pending().and_then(|mut pending| {
                if pending.dirty {
                    pending.dirty = false;
                    let force_publish = pending.force_publish;
                    pending.force_publish = false;
                    let native_dirty = std::mem::take(&mut pending.native_dirty);
                    Some((
                        native_dirty,
                        pending.display.clone(),
                        pending.document.take(),
                        pending.last_cycle.clone(),
                        pending.last_node_completion.clone(),
                        force_publish,
                    ))
                } else {
                    None
                }
            })
        };
        let mut force_publish = false;
        if let Some((native_dirty, mut display, document, cycle, completion, force)) = update {
            force_publish = force;
            // A native notice does not reset the independent OS sample or its age.
            display.resources = state.latest.resources.clone();
            display.resource_sample_at = state.latest.resource_sample_at;
            if native_dirty {
                state.observe(display, shared.started.elapsed());
            } else {
                state.latest.caller_work = display.caller_work;
                state.latest.ordered_batches = display.ordered_batches;
                state.latest.reduction_cohorts = display.reduction_cohorts;
                state.latest.ordered = display.ordered;
                state.latest.api_status = display.api_status;
            }
            if let Some(document) = document {
                last_document = Some(document);
                document_received = shared.started.elapsed();
            }
            last_cycle = cycle;
            last_node_completion = completion;
        }
        if let Some((sample, sampled_at)) = resources.as_ref().and_then(ResourceTask::take) {
            state.latest.resources = sample;
            state.latest.resource_sample_at = Some(sampled_at);
        }
        #[cfg(feature = "progress-tui")]
        if terminal.is_some() {
            let action = super::tui::poll_action(Duration::ZERO);
            match action {
                Ok(Some(action)) => {
                    state.apply(action, shared.started.elapsed());
                    if state.detached() {
                        // Restore the terminal before any signal is delivered.
                        terminal = None;
                        if state.interrupted() {
                            super::tui::interrupt_foreground_group();
                        }
                        if !headless_consumer {
                            shared.active.store(false, Ordering::Relaxed);
                        }
                    }
                }
                Ok(None) => {}
                Err(error) => {
                    shared.fault(error.to_string());
                    break;
                }
            }
            if let Some(ui) = terminal.as_mut()
                && let Err(error) = ui.draw(&mut state, shared.started.elapsed(), no_color)
            {
                shared.fault(error.to_string());
                break;
            }
        }
        #[cfg(not(feature = "progress-tui"))]
        let _ = no_color;
        let refresh_due = last_publish.is_none_or(|last| last.elapsed() >= heartbeat);
        if force_publish || refresh_due || shared.stopping.load(Ordering::Relaxed) {
            let mut document = last_document
                .clone()
                .unwrap_or_else(|| serde_json::json!({}));
            // Only the nested visual view may be frozen, never status/ETA/resources.
            let mut monitor = state.presentation(shared.started.elapsed());
            monitor["scope"] =
                "observational consumer presentation; native fields unchanged".into();
            monitor["request_sequence"] = shared.publisher_owner.into();
            monitor["worker_pid"] = std::process::id().into();
            monitor["worker_start_ticks"] = serde_json::json!(
                state
                    .latest
                    .resources
                    .process_identity_verified
                    .then_some(state.latest.resources.process_start_ticks)
                    .flatten()
            );
            monitor["published_unix_seconds"] = serde_json::json!(
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .ok()
                    .map(|value| value.as_secs_f64())
            );
            monitor["native_document_age_seconds"] =
                serde_json::json!(last_document.as_ref().map(|_| {
                    shared
                        .started
                        .elapsed()
                        .saturating_sub(document_received)
                        .as_secs_f64()
                }));
            monitor["last_cycle"] = serde_json::json!(last_cycle);
            monitor["last_node_completion"] = serde_json::json!(last_node_completion);
            monitor["global_remaining_work_certificate"] = false.into();
            if let Some(sink) = &options.progress_sink {
                sink.store(monitor["model"].clone());
            }
            document["monitor"] = monitor;
            publisher.publish(document);
            last_publish = Some(Instant::now());
        }
        if let Some(error) = publisher.error() {
            shared.fault(error);
            break;
        }
        if !shared.active.load(Ordering::Relaxed) {
            break;
        }
        // The final callback can arrive while a previous frame is being
        // written. Finish only after its queued final document is drained.
        if shared.stopping.load(Ordering::Relaxed) {
            if shared.try_pending().is_some_and(|pending| !pending.dirty) {
                break;
            }
            continue;
        }
        // Bounded coalescing is presentation-only. No renderer/file I/O runs on
        // the native callback thread; input is polled at least every 50ms.
        if let Some(published) = last_publish {
            thread::sleep(Duration::from_millis(50).saturating_sub(published.elapsed()));
        }
    }
    if let Some(fault) = publisher.finish() {
        shared.fault(fault);
    }
}

fn work_label(work: CandidateRoutedWorkRef<'_>) -> String {
    let key = work.target();
    let powers = powers_label(key);
    match work {
        CandidateRoutedWorkRef::Route(_) => format!("Route [{powers}]"),
        CandidateRoutedWorkRef::Apply { owner_sector, .. } => format!(
            "Apply owner {:?} [{powers}]",
            &owner_sector[..owner_sector.len().min(15)]
        ),
    }
}

fn powers_label(key: &rustred::family::IntegralKey) -> String {
    let mut powers = key
        .powers()
        .iter()
        .take(15)
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",");
    if key.powers().len() > 15 {
        powers.push_str(",… (display truncated)");
    }
    powers
}

fn update_display(pending: &mut Pending, envelope: &Envelope<'_>, detail: bool, initial: bool) {
    let display = &mut pending.display;
    display.sequence = envelope.sequence;
    display.elapsed = envelope.elapsed;
    // Cheap activity notices identify long native operations even when no new
    // frontier census is sampled. Caller/saved phases have no current native key.
    display.current_key = None;
    display.current_degrees = None;
    if envelope.activity != Activity::Caller && envelope.caller_phase.is_none() {
        let label = envelope.current.map(work_label).or_else(|| {
            envelope
                .ordered_current
                .map(|key| format!("Ordered [{}]", powers_label(key)))
        });
        if let Some((label, degrees)) = label.zip(envelope.degrees) {
            display.current_key = Some(label);
            display.current_degrees = Some((
                degrees.numerator_rank,
                degrees.positive_power_sum,
                degrees.power_difference,
            ));
        }
    }
    if let Some(age) = envelope.native_summary_age {
        display.native_observed_at = Some(envelope.elapsed.saturating_sub(age));
    }
    let phase = envelope
        .caller_phase
        .map_or_else(|| format!("native {:?}", envelope.activity), str::to_owned);
    if display.phase != phase {
        let finished = std::mem::take(&mut display.phase);
        if !finished.is_empty() {
            let spent = envelope.elapsed.saturating_sub(display.phase_started_at);
            match display
                .phase_ledger
                .iter_mut()
                .find(|(label, _)| *label == finished)
            {
                Some((_, total)) => *total += spent,
                None => display.phase_ledger.push((finished, spent)),
            }
        }
        display.phase_started_at = envelope.elapsed;
        display.caller_work = None;
    }
    display.phase = phase;
    // Native activities share one stage: their flips never restart its clock.
    let stage = envelope.caller_phase.unwrap_or(NATIVE_STAGE);
    if display.stage != stage {
        if !display.stage.is_empty() {
            let spent = envelope.elapsed.saturating_sub(display.stage_started_at);
            let kind = classify_stage(&display.stage);
            match display
                .stage_ledger
                .iter_mut()
                .find(|(finished, _)| *finished == kind)
            {
                Some((_, total)) => *total += spent,
                None => display.stage_ledger.push((kind, spent)),
            }
        }
        display.stage = stage.to_owned();
        display.stage_started_at = envelope.elapsed;
    }
    display.native_work_active = envelope.activity != Activity::Caller
        && envelope.caller_phase.is_none()
        && envelope.status == Status::Running
        && !matches!(envelope.event, Event::CoreFinished | Event::RequestFinished);
    let outer_finished = envelope.activity == Activity::Caller && envelope.request_finished;
    display.request_finished = outer_finished;
    display.status = if outer_finished {
        match envelope.status {
            Status::Failed => MonitorStatus::Failed,
            Status::Succeeded
                if display.scope_kind == ScopeKind::Api
                    && envelope.caller_phase.is_some_and(|phase| {
                        phase.contains("cancelled") || phase.contains("incomplete")
                    }) =>
            {
                MonitorStatus::Partial
            }
            Status::Succeeded => MonitorStatus::Succeeded,
            Status::Running => MonitorStatus::Running,
        }
    } else {
        MonitorStatus::Running
    };
    if outer_finished && display.scope_kind == ScopeKind::Api {
        display.api_status = if envelope.status == Status::Succeeded {
            ApiStatus::Succeeded
        } else {
            ApiStatus::Failed
        };
    }
    let admission_start = MonitorContext::is_saved_admission_start(envelope);
    if initial || admission_start {
        display.native_epoch = display.native_epoch.saturating_add(1);
        display.quantitative_sample_at = None;
        display.quantitative_sample_sequence = 0;
        display.pending_unique = None;
        display.stored_state = None;
        display.native_collection = None;
        display.native_collection_sample_at = None;
        display.ordered = None;
    }
    if admission_start {
        display.native_observed_at = None;
        display.unique_entered = 0;
        display.completed_unique = None;
        display.completion_attempts = None;
        display.active_nodes = 0;
        display.pending_frames = 0;
        display.completed_roots = None;
        display.total_roots = None;
        display.dfs_cache = None;
        display.path.clear();
    }
    if envelope.activity == Activity::Caller
        && let Some(phase) = envelope.caller_phase
        && let Some(encoded_bytes) = envelope.complexity.encoded_expression_bytes
    {
        display.caller_expression = Some(CallerExpressionSample {
            encoded_bytes,
            stored_summands: envelope.complexity.terms,
            phase: phase.to_owned(),
            sampled_at: envelope.elapsed,
        });
    }
    if envelope.caller_phase.is_none()
        && envelope.snapshot.is_some()
        && matches!(
            envelope.activity,
            Activity::RootCollection | Activity::RootMaterialization
        )
    {
        let current = envelope.activity == Activity::RootCollection
            && envelope.status == Status::Running
            && !matches!(
                envelope.event,
                Event::RootCollected | Event::CoreFinished | Event::RequestFinished
            );
        display.native_collection = Some(NativeCollectionSample {
            completed_roots: envelope
                .metrics
                .requested_roots
                .map(|_| envelope.metrics.completed_roots as u64),
            total_roots: envelope.metrics.requested_roots.map(|v| v as u64),
            contribution_index: current
                .then_some(envelope.complexity.contribution_index)
                .flatten(),
            contribution_total: current
                .then_some(envelope.complexity.contribution_total)
                .flatten(),
            source: match envelope.activity {
                Activity::RootCollection => "native root collection",
                _ => "native root materialization",
            }
            .into(),
            sequence: envelope.sequence,
            sample_age_seconds: Some(0.0),
        });
        display.native_collection_sample_at = Some(envelope.elapsed);
    }
    if envelope.activity != Activity::Caller
        && envelope.caller_phase.is_none()
        && let Some(counts) = envelope.stored_state
    {
        // These O(1) structural counters are current at their own native safe
        // boundary. A forwarded saved/caller summary never refreshes this age.
        display.stored_state = Some(StoredStateSample {
            counts,
            family_fingerprint: envelope.family_fingerprint.to_owned(),
            sampled_at: envelope.elapsed,
        });
    }
    if envelope.activity != Activity::Caller
        && envelope.caller_phase.is_none()
        && let Some(counts) = envelope.ordered
    {
        // Sample the O(1) counters themselves. Saved terminal forwarding must
        // retain the genuine native census time and request identity.
        display.ordered = Some(OrderedReductionSample::next(
            display.ordered.as_ref(),
            counts,
            display.native_epoch,
            envelope.family_fingerprint,
            envelope.elapsed,
        ));
    }
    if detail
        && envelope.activity != Activity::Caller
        && envelope.caller_phase.is_none()
        && let Some(snapshot) = envelope.snapshot
        && let Some(frontier) = envelope.frontier
    {
        // Keep the complete quantitative tuple coherent even if a cheap notice
        // is coalesced before the worker receives this genuine frontier sample.
        display.quantitative_sample_at = Some(envelope.elapsed);
        display.quantitative_sample_sequence = envelope.sequence;
        display.unique_entered = snapshot.unique_nodes as u64;
        display.active_nodes = snapshot.active_nodes as u64;
        display.pending_frames = snapshot.pending_frames as u64;
        display.completed_unique = Some(envelope.metrics.completed_unique_operational_nodes as u64);
        display.completion_attempts = Some(envelope.metrics.completion_attempts as u64);
        display.completed_roots = Some(envelope.metrics.completed_roots as u64);
        display.total_roots = envelope.metrics.requested_roots.map(|v| v as u64);
        display.pending_unique = Some(FrontierCount {
            count: frontier.unique_nodes as u64,
            exact: frontier.exact,
            operational_scope: true,
        });
        let statistics = &snapshot.statistics;
        let persistent = &statistics.persistent_cache;
        display.dfs_cache = Some(DfsCacheCounts {
            persistent_hits: (persistent.requested_root_hits + persistent.intermediate_hits) as u64,
            persistent_misses: persistent.misses as u64,
            ram_hits: statistics.work.cache_hits() as u64,
            cached_entries: snapshot.cached.entries as u64,
        });
    }
    if !envelope.active_path.is_empty() || matches!(envelope.event, Event::CycleDetected) {
        display.path = envelope
            .active_path
            .iter()
            .take(64)
            .copied()
            .map(work_label)
            .collect();
        display.path.push(format!(
            "{} / {} ancestor nodes retained",
            envelope.active_path.len(),
            envelope.path_total_nodes
        ));
        if let Some(backedge) = envelope.cycle_backedge {
            display
                .path
                .push(format!("Native cycle backedge to ancestor {backedge}"));
        }
    }
    if matches!(
        envelope.event,
        Event::CycleDetected | Event::RequestFinished
    ) {
        pending.events.push_back(format!(
            "{} · {} · {}",
            super::model::humanize(&format!("{:?}", envelope.event)),
            super::model::humanize(&format!("{:?}", envelope.activity)),
            super::model::humanize(&format!("{:?}", envelope.status)),
        ));
        if pending.events.len() > 64 {
            pending.events.pop_front();
        }
    }
    display.events = pending.events.iter().cloned().collect();
}

/// Existing resource sampling on an I/O owner, with one completed sample slot.
/// A blocked guard file or OS read cannot own the terminal or its shutdown.
pub(super) struct ResourceTask {
    latest: Arc<Mutex<Option<(super::ResourceUsage, Duration)>>>,
    stopped: Arc<AtomicBool>,
    #[cfg(any(feature = "progress-tui", test))]
    binding: Arc<OnceLock<u64>>,
    /// The sampler thread, joined when the task is dropped.
    worker: Option<JoinHandle<()>>,
}

/// The snapshot reader can authenticate a target without retaining its sampler.
#[cfg(any(feature = "progress-tui", test))]
#[derive(Clone)]
pub(super) struct ResourceBinding {
    identity: Arc<OnceLock<u64>>,
    stopped: Arc<AtomicBool>,
}

#[cfg(any(feature = "progress-tui", test))]
impl ResourceBinding {
    pub(super) fn try_bind_start_ticks(&self, start: u64) -> bool {
        if self.stopped.load(Ordering::Acquire) {
            return false;
        }
        let _ = self.identity.set(start);
        !self.stopped.load(Ordering::Acquire) && self.identity.get() == Some(&start)
    }

    #[cfg(test)]
    pub(super) fn bound_start_ticks(&self) -> Option<u64> {
        self.identity.get().copied()
    }
}

impl ResourceTask {
    fn new(
        pid: u32,
        guard: Option<std::path::PathBuf>,
        interval: Duration,
        started: Instant,
    ) -> io::Result<Self> {
        Self::spawn(pid, guard, interval, started, false)
    }

    #[cfg(any(feature = "progress-tui", test))]
    pub(super) fn new_attachment(pid: u32, started: Instant) -> io::Result<Self> {
        Self::spawn(pid, None, Duration::from_secs(1), started, true)
    }

    #[cfg(any(feature = "progress-tui", test))]
    pub(super) fn binding(&self) -> ResourceBinding {
        ResourceBinding {
            identity: Arc::clone(&self.binding),
            stopped: Arc::clone(&self.stopped),
        }
    }

    fn spawn(
        pid: u32,
        guard: Option<std::path::PathBuf>,
        interval: Duration,
        started: Instant,
        attachment: bool,
    ) -> io::Result<Self> {
        let latest = Arc::new(Mutex::new(None));
        let stopped = Arc::new(AtomicBool::new(false));
        let binding = Arc::new(OnceLock::new());
        let output = Arc::clone(&latest);
        let stop = Arc::clone(&stopped);
        let identity = Arc::clone(&binding);
        let share = count_share();
        let worker = thread::Builder::new()
            .name("vakint-monitor-resources".into())
            .spawn(move || {
                // This thread's share of the monitor count: declared first,
                // so dropped after everything else the thread holds.
                let _count = share;
                let (output, stop, identity, guard) = (output, stop, identity, guard);
                let mut sampler = if attachment {
                    ResourceSampler::unbound(pid)
                } else {
                    ResourceSampler::new(pid)
                };
                while !stop.load(Ordering::Acquire) {
                    if let Some(start) = identity.get() {
                        sampler.bind_start_ticks(*start);
                    }
                    // Conservative age starts before OS and possibly slow guard I/O.
                    let sampled_at = started.elapsed();
                    let sample = resource_usage(&mut sampler, guard.as_deref());
                    if stop.load(Ordering::Acquire) {
                        break;
                    }
                    if let Ok(mut latest) = output.try_lock() {
                        *latest = Some((sample, sampled_at));
                    }
                    // Until the next sample; the stop wakes it early (drop).
                    let next = Instant::now() + interval;
                    while !stop.load(Ordering::Acquire) {
                        let now = Instant::now();
                        if now >= next {
                            break;
                        }
                        thread::park_timeout(next - now);
                    }
                }
            })?;
        Ok(Self {
            latest,
            stopped,
            #[cfg(any(feature = "progress-tui", test))]
            binding,
            worker: Some(worker),
        })
    }

    pub(super) fn take(&self) -> Option<(super::ResourceUsage, Duration)> {
        self.latest.try_lock().ok()?.take()
    }
}

impl Drop for ResourceTask {
    /// Stops the sampler, wakes it and joins it. A sample in progress (an OS
    /// or guard-file read) gets a short allowance, never an unbounded wait:
    /// a blocked read cannot hold the monitor's end. A sampler still running
    /// after it is left to end, and keeps its share of the monitor count
    /// ([`MonitorCount`]) until it does.
    fn drop(&mut self) {
        self.stopped.store(true, Ordering::Release);
        if let Some(worker) = self.worker.take() {
            worker.thread().unpark();
            let deadline = Instant::now() + Duration::from_millis(100);
            while !worker.is_finished() && Instant::now() < deadline {
                thread::sleep(Duration::from_millis(1));
            }
            if worker.is_finished() {
                let _ = worker.join();
            }
        }
    }
}

/// A target-process OS sampler; no native or symbolic state is retained.
pub(super) struct ResourceSampler {
    pid: u32,
    #[cfg(target_os = "linux")]
    previous: Option<(u64, u64, Instant)>,
    #[cfg(target_os = "linux")]
    identity: Option<u64>,
}

impl ResourceSampler {
    fn unbound(pid: u32) -> Self {
        Self {
            pid,
            #[cfg(target_os = "linux")]
            previous: None,
            #[cfg(target_os = "linux")]
            identity: None,
        }
    }

    pub(super) fn new(pid: u32) -> Self {
        Self {
            pid,
            #[cfg(target_os = "linux")]
            previous: None,
            #[cfg(target_os = "linux")]
            identity: (pid == std::process::id())
                .then(|| Self::current_start_ticks(pid))
                .flatten(),
        }
    }

    pub(super) fn bind_start_ticks(&mut self, expected: u64) {
        #[cfg(target_os = "linux")]
        {
            if self.identity != Some(expected) {
                self.previous = None;
            }
            self.identity = Some(expected);
        }
        #[cfg(not(target_os = "linux"))]
        let _ = expected;
    }

    #[cfg(test)]
    pub(super) fn bound_start_ticks(&self) -> Option<u64> {
        #[cfg(target_os = "linux")]
        {
            self.identity
        }
        #[cfg(not(target_os = "linux"))]
        {
            None
        }
    }

    pub(super) fn current_start_ticks(pid: u32) -> Option<u64> {
        #[cfg(target_os = "linux")]
        {
            std::fs::read_to_string(format!("/proc/{pid}/stat"))
                .ok()
                .and_then(|text| Self::cpu_ticks(&text))
                .map(|(start, _)| start)
        }
        #[cfg(not(target_os = "linux"))]
        {
            let _ = pid;
            None
        }
    }

    pub(super) fn sample(&mut self) -> super::ResourceUsage {
        #[cfg(target_os = "linux")]
        {
            let base = format!("/proc/{}", self.pid);
            let status = std::fs::read_to_string(format!("{base}/status")).unwrap_or_default();
            let meminfo = std::fs::read_to_string("/proc/meminfo").unwrap_or_default();
            let mut sample = super::ResourceUsage::from_proc(&status, &meminfo);
            sample.process_pid = Some(self.pid);
            sample.process_start_ticks = self.identity;
            let measured = std::fs::read_to_string(format!("{base}/stat"))
                .ok()
                .and_then(|text| Self::cpu_ticks(&text));
            if let Some((start, ticks)) =
                measured.filter(|(start, _)| self.identity == Some(*start))
            {
                sample.process_identity_verified = true;
                sample.source = Some(format!(
                    "Linux {base}/status + /proc/meminfo + stat; PID/start verified"
                ));
                let now = Instant::now();
                let frequency = rustix::param::clock_ticks_per_second() as f64;
                sample.cpu_seconds = Some(ticks as f64 / frequency);
                if let Some((previous_start, previous_ticks, previous_at)) = self.previous {
                    let elapsed = now.duration_since(previous_at).as_secs_f64();
                    if previous_start == start && elapsed > 0.0 && ticks >= previous_ticks {
                        sample.cpu_percent =
                            Some(100.0 * (ticks - previous_ticks) as f64 / frequency / elapsed);
                    }
                }
                self.previous = Some((start, ticks, now));
            } else {
                // A PID alone is not identity. Keep host observations fresh but
                // never adopt a missing/reused/unverified target's process data.
                sample.rss_bytes = None;
                sample.peak_rss_bytes = None;
                sample.source =
                    Some("Linux /proc/meminfo; target PID/start unverified or exited".into());
                self.previous = None;
            }
            sample.sample_age_seconds = Some(0.0);
            sample
        }
        #[cfg(not(target_os = "linux"))]
        {
            let _ = self.pid;
            super::ResourceUsage::default()
        }
    }

    #[cfg(target_os = "linux")]
    fn cpu_ticks(stat: &str) -> Option<(u64, u64)> {
        // comm may itself contain spaces or ')'; fields start after its last ')'.
        let (_, fields) = stat.rsplit_once(')')?;
        let fields = fields.split_whitespace().collect::<Vec<_>>();
        if matches!(fields.first().copied(), Some("Z" | "X")) {
            return None;
        }
        let user = fields.get(11)?.parse::<u64>().ok()?;
        let system = fields.get(12)?.parse::<u64>().ok()?;
        Some((fields.get(19)?.parse().ok()?, user.checked_add(system)?))
    }
}

fn resource_usage(
    sampler: &mut ResourceSampler,
    guard_snapshot: Option<&std::path::Path>,
) -> super::ResourceUsage {
    let mut sample = sampler.sample();
    #[cfg(target_os = "linux")]
    if let Some(path) = guard_snapshot {
        sample.guard = GuardBinding { path }.sample();
    }
    #[cfg(not(target_os = "linux"))]
    let _ = guard_snapshot;
    sample
}

#[cfg(target_os = "linux")]
#[derive(Clone, Copy)]
struct ProcessIdentity {
    pid: u64,
    start_ticks: u64,
    uid: u32,
}

#[cfg(target_os = "linux")]
impl ProcessIdentity {
    fn read(pid: u64) -> io::Result<Self> {
        use std::os::unix::fs::MetadataExt;
        let path = std::path::PathBuf::from(format!("/proc/{pid}"));
        let stat = std::fs::read_to_string(path.join("stat"))?;
        let fields = stat
            .rsplit_once(')')
            .ok_or_else(|| io::Error::other("invalid process stat"))?
            .1
            .split_whitespace()
            .collect::<Vec<_>>();
        if matches!(fields.first(), Some(&"Z" | &"X")) {
            return Err(io::Error::other("registered process is terminal"));
        }
        let start_ticks = fields
            .get(19)
            .and_then(|value| value.parse().ok())
            .ok_or_else(|| io::Error::other("missing process start ticks"))?;
        Ok(Self {
            pid,
            start_ticks,
            uid: std::fs::metadata(path)?.uid(),
        })
    }
}

/// Read-only attachment to the existing external guard, never a policy executor.
#[cfg(target_os = "linux")]
struct GuardBinding<'a> {
    path: &'a std::path::Path,
}

#[cfg(target_os = "linux")]
impl GuardBinding<'_> {
    fn document(
        path: &std::path::Path,
    ) -> io::Result<(serde_json::Value, Vec<u8>, std::time::SystemTime)> {
        use std::{io::Read, os::unix::fs::OpenOptionsExt};
        let file = std::fs::OpenOptions::new()
            .read(true)
            .custom_flags(rustix::fs::OFlags::NONBLOCK.bits() as i32)
            .open(path)?;
        let metadata = file.metadata()?;
        if !metadata.is_file() || metadata.len() > 65536 {
            return Err(io::Error::other(
                "guard input must be a bounded regular file",
            ));
        }
        let modified = metadata.modified()?;
        let mut bytes = Vec::new();
        file.take(65537).read_to_end(&mut bytes)?;
        if bytes.len() > 65536 {
            return Err(io::Error::other("guard input grew beyond bound"));
        }
        let value = serde_json::from_slice(&bytes).map_err(io::Error::other)?;
        Ok((value, bytes, modified))
    }

    fn sample(&self) -> super::ResourceGuardView {
        let result = (|| {
            use sha2::{Digest, Sha256};
            if !self.path.is_absolute() {
                return Err(io::Error::other("guard path must be absolute"));
            }
            let parent = self
                .path
                .parent()
                .ok_or_else(|| io::Error::other("missing guard directory"))?;
            let (heartbeat, _, modified) = Self::document(self.path)?;
            let (registration, _, _) = Self::document(&parent.join("registration.json"))?;
            let (config, bytes, _) = Self::document(&parent.join("guard-config.json"))?;
            let pid = registration["guard"]["pid"]
                .as_u64()
                .ok_or_else(|| io::Error::other("missing guard PID"))?;
            let guard_proc = std::path::PathBuf::from(format!("/proc/{pid}"));
            let cwd = std::fs::read_link(guard_proc.join("cwd"))?;
            let cgroup = std::fs::read_to_string(guard_proc.join("cgroup"))?;
            if config["output_directory"]
                .as_str()
                .map(std::path::Path::new)
                != Some(parent)
                || cwd != parent
                || registration["guard"]["cwd"]
                    .as_str()
                    .map(std::path::Path::new)
                    != Some(cwd.as_path())
                || registration["guard"]["cgroup"].as_str() != Some(cgroup.trim())
            {
                return Err(io::Error::other(
                    "guard workspace or cgroup binding differs",
                ));
            }
            let identities = (
                ProcessIdentity::read(pid)?,
                ProcessIdentity::read(u64::from(std::process::id()))?,
            );
            let age = modified.elapsed().map_err(io::Error::other)?;
            self.project(
                (&config, &format!("{:x}", Sha256::digest(bytes))),
                &registration,
                &heartbeat,
                identities,
                age,
            )
        })();
        result.unwrap_or_else(|error: io::Error| super::ResourceGuardView {
            source: Some(self.path.to_string_lossy().chars().take(512).collect()),
            detail: Some(error.to_string().chars().take(256).collect()),
            ..Default::default()
        })
    }

    fn project(
        &self,
        config: (&serde_json::Value, &str),
        registration: &serde_json::Value,
        heartbeat: &serde_json::Value,
        identities: (ProcessIdentity, ProcessIdentity),
        age: Duration,
    ) -> io::Result<super::ResourceGuardView> {
        let (config, digest) = config;
        let (guard, current) = identities;
        let interval = config["sample_seconds"]
            .as_u64()
            .filter(|value| *value > 0)
            .ok_or_else(|| io::Error::other("invalid guard interval"))?;
        let threshold = config["threshold_bytes"]
            .as_u64()
            .filter(|value| *value > 0)
            .ok_or_else(|| io::Error::other("invalid guard floor"))?;
        if config["schema"] != "vakint.physical-memory-floor-config.v1"
            || config["activation_approved"] != true
            || registration["schema"] != "vakint.physical-memory-floor-registration.v1"
            || heartbeat["schema"] != "vakint.physical-memavailable-guard.v1"
            || registration["config_sha256"] != digest
            || registration["guard"]["pid"] != guard.pid
            || heartbeat["guard_pid"] != guard.pid
            || registration["guard"]["start_ticks"] != guard.start_ticks
            || config["uid"] != guard.uid
            || guard.uid != current.uid
            || registration["guard"]["uids"]
                != serde_json::json!([guard.uid, guard.uid, guard.uid, guard.uid])
            || registration["threshold_bytes"] != threshold
            || heartbeat["threshold_bytes"] != threshold
            || registration["sample_seconds"] != interval
            || heartbeat["sample_seconds"] != interval
            || heartbeat["latched_abort"].as_bool().is_none()
            || heartbeat.get("sample_error").is_none()
        {
            return Err(io::Error::other(
                "guard config, registration, process or snapshot binding differs",
            ));
        }
        let slots = config["slots"]
            .as_array()
            .filter(|slots| slots.len() <= 16)
            .ok_or_else(|| io::Error::other("missing or excessive registered guard slots"))?;
        let mut report = super::ResourceGuardView {
            threshold_bytes: Some(threshold),
            sample_seconds: Some(interval),
            report_age_seconds: Some(age.as_secs_f64()),
            reported_latched_abort: heartbeat["latched_abort"].as_bool(),
            guard_pid: Some(guard.pid),
            source: Some(self.path.to_string_lossy().chars().take(512).collect()),
            detail: Some("current process has no verified registered coverage".into()),
            ..Default::default()
        };
        for slot in slots {
            let name = slot["name"]
                .as_str()
                .ok_or_else(|| io::Error::other("missing guard slot name"))?;
            let observed = &heartbeat["slots"][name];
            let state = observed["state"]
                .as_str()
                .ok_or_else(|| io::Error::other("missing guard slot state"))?;
            let target = observed
                .get("target")
                .or_else(|| observed["event"].get("target"));
            report.registered_slots.push(format!(
                "{}: {}{}",
                name.chars().take(64).collect::<String>(),
                state.chars().take(64).collect::<String>(),
                target.map_or_else(String::new, |target| format!(
                    " PID {}/{}",
                    target["pid"], target["start_ticks"]
                ))
            ));
            if registration["slots"].get(name).is_some()
                && slot["uid"] == current.uid
                && target.is_some_and(|target| {
                    target["pid"] == current.pid && target["start_ticks"] == current.start_ticks
                })
                && (slot["target"].is_null() || target == Some(&slot["target"]))
            {
                report.registered_worker = Some(
                    serde_json::json!({"slot":name,"pid":current.pid,"start_ticks":current.start_ticks}),
                );
                report.current_process_covered = state == "ARMED_EXACT_PIDFD";
                report.status = if report.current_process_covered {
                    "active"
                } else {
                    "fault"
                }
                .into();
                report.detail = Some(format!("registered slot reports {state}"));
            }
        }
        if heartbeat["sample_error"] != serde_json::Value::Null
            || !heartbeat["MemAvailable_bytes"].is_u64()
        {
            report.status = "fault".into();
            report.current_process_covered = false;
            report.detail = Some("guard reports a missing or failed OS sample".into());
        } else if report.reported_latched_abort == Some(true) {
            report.status = "latched_abort".into();
            report.current_process_covered = false;
        }
        if age.as_secs_f64() > 3.0 * interval as f64 {
            report.status = "unknown".into();
            report.current_process_covered = false;
            report.detail = Some("stale guard report; no active coverage claim".into());
        }
        Ok(report)
    }
}

#[cfg(all(test, unix, not(target_arch = "wasm32")))]
mod tests {
    use super::*;

    /// BOUND follow-up (the monitor's tail): the monitor count lasts until
    /// the threads a monitor's worker starts have ended. The resources
    /// sampler holds a share while it runs; dropping its task stops, wakes
    /// (an interval of an hour) and joins it, so its share is gone at once.
    /// The snapshot publisher holds a share until its thread ends; the
    /// worker's share goes with its thread. A counter of the test's own, so
    /// that no other test sees a monitor.
    #[test]
    fn the_monitor_count_lasts_until_the_threads_it_started_have_ended() {
        static COUNTER: AtomicUsize = AtomicUsize::new(0);
        let count = MonitorCount::start_on(&COUNTER);
        let worker_share = Arc::clone(&count);
        let probe = Arc::clone(&count);
        thread::spawn(move || {
            assert!(
                count_share().is_none(),
                "a thread that is no monitor worker"
            );
            WORKER_COUNT.with(|share| *share.borrow_mut() = Some(worker_share));
            // the test's own, the probe's, the worker's
            assert_eq!(Arc::strong_count(&probe), 3);
            let task = ResourceTask::new(
                std::process::id(),
                None,
                Duration::from_secs(3600),
                Instant::now(),
            )
            .unwrap();
            assert_eq!(Arc::strong_count(&probe), 4, "the sampler's share");
            // Its first sample taken, the sampler waits for the next one.
            let sampling = Instant::now();
            while task.take().is_none() && sampling.elapsed() < Duration::from_secs(30) {
                thread::sleep(Duration::from_millis(1));
            }
            let stopping = Instant::now();
            drop(task);
            assert!(
                stopping.elapsed() < Duration::from_secs(1),
                "the sampler was woken"
            );
            assert_eq!(Arc::strong_count(&probe), 3, "the sampler was joined");
            let publisher =
                super::super::publication::SnapshotPublisher::spawn(|_, _| Ok(())).unwrap();
            assert_eq!(Arc::strong_count(&probe), 4, "the publisher's share");
            publisher.publish(serde_json::json!({"probe": 1}));
            assert_eq!(publisher.finish(), None);
            drop(publisher);
            let ending = Instant::now();
            while Arc::strong_count(&probe) > 3 && ending.elapsed() < Duration::from_secs(5) {
                thread::sleep(Duration::from_millis(1));
            }
            assert_eq!(
                Arc::strong_count(&probe),
                3,
                "the publisher's share ended with it"
            );
            drop(probe);
        })
        .join()
        .unwrap();
        assert_eq!(
            Arc::strong_count(&count),
            1,
            "the worker's share went with its thread"
        );
        assert_eq!(COUNTER.load(Ordering::SeqCst), 1);
        drop(count);
        assert_eq!(COUNTER.load(Ordering::SeqCst), 0);
    }

    #[test]
    fn ordered_batch_counters_survive_nested_phases_and_failures_without_native_clock_updates() {
        let shared = Arc::new(Shared::scoped(ScopeKind::Job));
        let (wake, _receiver) = mpsc::sync_channel(1);
        let handle = MonitorHandle {
            shared: Arc::clone(&shared),
            wake,
            interval: Duration::from_secs(1),
        };
        let progress = CallerProgress {
            handle: handle.clone(),
        };
        let native_sample = || {
            OrderedReductionSample::next(
                None,
                rustred::solver::CandidateOrderedReductionProgress {
                    completed_phases: 5,
                    total_phases: 5,
                    ..Default::default()
                },
                1,
                "previous-native-family",
                Duration::from_secs(10),
            )
        };
        {
            let mut pending = shared.pending();
            pending.display.sequence = 7;
            pending.display.elapsed = Duration::from_secs(10);
            pending.display.native_observed_at = Some(Duration::from_secs(10));
            pending.display.quantitative_sample_at = Some(Duration::from_secs(10));
            pending.display.quantitative_sample_sequence = 7;
            pending.display.ordered = Some(native_sample());
        }
        progress.ordered_batch(0, 2, "1L / Retain");
        progress.cohorts(0, 2);
        {
            let pending = shared.pending();
            assert_eq!(pending.display.sequence, 7);
            assert_eq!(pending.display.elapsed, Duration::from_secs(10));
            assert_eq!(
                pending.display.native_observed_at,
                Some(Duration::from_secs(10))
            );
            assert_eq!(pending.display.quantitative_sample_sequence, 7);
            assert!(pending.display.ordered.is_none());
            assert!(!pending.native_dirty);
        }
        let mut nested = Envelope::new(Event::CallerProgress, "");
        nested.activity = Activity::Caller;
        nested.caller_phase = Some("retained_coefficient_materialization");
        nested.elapsed = Duration::from_secs(11);
        update_display(&mut shared.pending(), &nested, true, false);
        shared.pending().display.ordered = Some(native_sample());
        progress.cohorts(1, 2);
        assert!(shared.pending().display.ordered.is_none());
        nested = Envelope::new(Event::ActivityStarted, "next-native-family");
        nested.caller_phase = Some("entry_admission");
        nested.elapsed = Duration::from_secs(12);
        update_display(&mut shared.pending(), &nested, true, false);
        assert_eq!(
            shared
                .pending()
                .display
                .reduction_cohorts
                .as_ref()
                .unwrap()
                .completed,
            1
        );
        assert_eq!(
            shared
                .pending()
                .display
                .ordered_batches
                .as_ref()
                .unwrap()
                .completed,
            0
        );
        shared.pending().display.ordered = Some(native_sample());
        progress.cohorts(2, 2);
        assert!(shared.pending().display.ordered.is_some());
        progress.ordered_batch(1, 2, "2L / Retain");
        assert!(shared.pending().display.reduction_cohorts.is_none());
        assert!(shared.pending().display.ordered.is_none());

        let failure = (|| -> Result<(), ()> {
            for index in 0..3 {
                progress.cohorts(index, 3);
                if index == 1 {
                    return Err(());
                }
            }
            progress.cohorts(3, 3);
            Ok(())
        })();
        assert!(failure.is_err());
        {
            let pending = shared.pending();
            let outer = pending.display.ordered_batches.as_ref().unwrap();
            let cohorts = pending.display.reduction_cohorts.as_ref().unwrap();
            assert_eq!((outer.completed, outer.total), (1, 2));
            assert_eq!((cohorts.completed, cohorts.total), (1, 3));
        }
        let scope = RustRedMonitorScope {
            observation: None,
            progress: Some(&progress),
            handle: Some(handle),
            _caller_thread: std::marker::PhantomData,
        };
        scope.api_status(ApiStatus::Failed);
        assert_eq!(
            shared
                .pending()
                .display
                .reduction_cohorts
                .as_ref()
                .unwrap()
                .completed,
            1
        );
        scope.api_status(ApiStatus::Running);
        assert!(shared.pending().display.ordered_batches.is_none());
        assert!(shared.pending().display.reduction_cohorts.is_none());
        assert!(shared.pending().display.ordered.is_none());
        progress.ordered_batch(0, 1, "1L / Retain");
        progress.cohorts(0, 1);
        shared.pending().display.ordered = Some(native_sample());
        progress.cohorts(1, 1);
        progress.ordered_batch(1, 1, "1L / Retain");
        assert_eq!(
            shared
                .pending()
                .display
                .ordered
                .as_ref()
                .unwrap()
                .counts
                .completed_phases,
            5
        );
    }

    #[test]
    fn ordered_census_keeps_its_native_age_and_explicit_request_epoch() {
        use rustred::{
            family::IntegralKey,
            solver::{CandidateOrderedReductionProgress, CandidateRoutedKeyDegrees},
        };
        let mut pending = Pending::default();
        let key = IntegralKey::try_new([2, -1]).unwrap();
        let mut envelope = Envelope::new(Event::ActivityStarted, "ordered-first");
        envelope.caller_phase = Some("entry_admission");
        envelope.elapsed = Duration::from_secs(1);
        update_display(&mut pending, &envelope, true, false);
        let first_epoch = pending.display.native_epoch;

        envelope = Envelope::new(Event::Snapshot, "ordered-first");
        envelope.elapsed = Duration::from_secs(3);
        envelope.ordered_current = Some(&key);
        envelope.degrees = Some(CandidateRoutedKeyDegrees::from_key(&key));
        envelope.ordered = Some(CandidateOrderedReductionProgress {
            completed_phases: 2,
            total_phases: 9,
            frontier_keys: 13,
            ..Default::default()
        });
        update_display(&mut pending, &envelope, false, false);
        let sample = pending.display.ordered.as_ref().unwrap();
        assert_eq!(sample.sampled_at, Duration::from_secs(3));
        assert_eq!(sample.native_epoch, first_epoch);
        assert_eq!(
            pending.display.current_key.as_deref(),
            Some("Ordered [2,-1]")
        );
        assert_eq!(pending.display.current_degrees, Some((1, 2, 1)));

        envelope.activity = Activity::TerminalSubstitution;
        envelope.caller_phase = Some("terminal_substitution");
        envelope.elapsed = Duration::from_secs(8);
        update_display(&mut pending, &envelope, true, false);
        assert_eq!(
            pending.display.ordered.as_ref().unwrap().sampled_at,
            Duration::from_secs(3)
        );

        envelope = Envelope::new(Event::ActivityStarted, "ordered-second");
        envelope.caller_phase = Some("entry_admission");
        envelope.elapsed = Duration::from_secs(9);
        update_display(&mut pending, &envelope, true, false);
        assert!(pending.display.ordered.is_none());
        assert!(pending.display.native_epoch > first_epoch);
        assert!(!pending.display.request_finished);
    }

    #[test]
    fn phase_ledger_accumulates_finished_and_running_phases_in_first_seen_order() {
        let mut pending = Pending::default();
        for (phase, seconds) in [
            (Some("data_loading"), 0),
            (Some("canonicalization"), 4),
            (None, 5),
            (Some("canonicalization"), 15),
            (Some("guard_serialization"), 16),
        ] {
            let mut envelope = Envelope::new(Event::ActivityStarted, "ledger");
            envelope.caller_phase = phase;
            envelope.elapsed = Duration::from_secs(seconds);
            update_display(&mut pending, &envelope, false, false);
        }
        assert_eq!(
            pending.display.phase_ledger,
            [
                ("data_loading".to_owned(), Duration::from_secs(4)),
                ("canonicalization".to_owned(), Duration::from_secs(2)),
                (
                    format!("native {:?}", Activity::Admission),
                    Duration::from_secs(10)
                ),
            ]
        );
        // Stages group phases by kind; every native activity is one stage.
        assert_eq!(
            pending.display.stage_ledger,
            [
                (
                    super::super::model::StageKind::DataLoad,
                    Duration::from_secs(4)
                ),
                (
                    super::super::model::StageKind::Ingress,
                    Duration::from_secs(2)
                ),
                (
                    super::super::model::StageKind::Native,
                    Duration::from_secs(10)
                ),
            ]
        );
        assert_eq!(pending.display.stage, "guard_serialization");
        let mut state = super::super::MonitorState::default();
        state.observe(pending.display.clone(), Duration::from_secs(16));
        let model = state.live_model(Duration::from_secs(19));
        assert_eq!(model.stage.kind, super::super::model::StageKind::Output);
        assert_eq!(model.stage.seconds, 3.0);
        let phases = &state.presentation(Duration::from_secs(19))["phase_seconds"]["phases"];
        let rows = phases
            .as_array()
            .unwrap()
            .iter()
            .map(|row| {
                (
                    row["phase"].as_str().unwrap(),
                    row["seconds"].as_f64().unwrap(),
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(rows[0], ("data_loading", 4.0));
        assert_eq!(rows[1], ("canonicalization", 2.0));
        assert_eq!(rows[3], ("guard_serialization", 3.0));
        assert_eq!(rows.len(), 4);
    }

    #[test]
    fn caller_atom_sizes_read_existing_representation_and_detachment_stops_delivery() {
        let expression = crate::vakint_parse!("(size_x+size_y)^9+size_z").unwrap();
        let mut records = Vec::new();
        {
            let mut callback = |envelope: &Envelope<'_>| {
                records.push((
                    envelope.activity,
                    envelope.caller_phase.unwrap().to_owned(),
                    envelope.complexity,
                ));
                Ok(Control::Detach)
            };
            let mut observer = Observer::new(Default::default(), &mut callback);
            MonitorContext::native_phase(None, "disabled", Some(expression.as_view()));
            MonitorContext::native_phase(
                Some(&mut observer),
                "factored_input",
                Some(expression.as_view()),
            );
            assert_eq!(observer.status(), CandidateRoutedObserverStatus::Detached);
            MonitorContext::native_phase(
                Some(&mut observer),
                "detached",
                Some(expression.as_view()),
            );
        }
        assert_eq!(records.len(), 1);
        let (activity, phase, size) = &records[0];
        assert_eq!(*activity, Activity::Caller);
        assert_eq!(phase, "factored_input");
        assert_eq!(size.terms, Some(expression.nterms()));
        assert_eq!(
            size.encoded_expression_bytes,
            Some(expression.as_view().get_byte_size())
        );
        assert_eq!(size.coefficient_bytes, None);
        assert_eq!(size.coefficient_terms, None);
    }

    #[test]
    fn stored_state_age_is_not_refreshed_by_forwarding_or_caller_atom_samples() {
        use rustred::solver::CandidateRoutedStoredState;
        let mut pending = Pending::default();
        let mut envelope = Envelope::new(Event::ActivityStarted, "native-family");
        envelope.sequence = 2;
        envelope.elapsed = Duration::from_secs(3);
        envelope.stored_state = Some(CandidateRoutedStoredState {
            unstarted_roots: Some(2),
            deferred_rule_maps: Some(3),
            deferred_child_integral_occurrences: Some(7),
            collected_output_integrals: Some(1),
        });
        update_display(&mut pending, &envelope, false, false);
        assert_eq!(
            pending.display.stored_state.as_ref().unwrap().sampled_at,
            Duration::from_secs(3)
        );
        assert!(pending.display.quantitative_sample_at.is_none());

        envelope.activity = Activity::TerminalSubstitution;
        envelope.caller_phase = Some("terminal_substitution");
        envelope.elapsed = Duration::from_secs(8);
        envelope.native_summary_age = Some(Duration::from_secs(5));
        update_display(&mut pending, &envelope, true, false);
        assert_eq!(
            pending.display.stored_state.as_ref().unwrap().sampled_at,
            Duration::from_secs(3)
        );

        envelope.activity = Activity::Caller;
        envelope.caller_phase = Some("retained_output");
        envelope.elapsed = Duration::from_secs(11);
        envelope.complexity.terms = Some(4);
        envelope.complexity.encoded_expression_bytes = Some(217);
        update_display(&mut pending, &envelope, true, false);
        assert_eq!(
            pending
                .display
                .caller_expression
                .as_ref()
                .unwrap()
                .sampled_at,
            Duration::from_secs(11)
        );
        assert_eq!(
            pending.display.stored_state.as_ref().unwrap().sampled_at,
            Duration::from_secs(3)
        );

        // The saved application clears its native summary before preflight.
        // A failure here never produces a first core snapshot.
        envelope = Envelope::new(Event::ActivityStarted, "next-family");
        envelope.caller_phase = Some("entry_admission");
        envelope.elapsed = Duration::from_secs(12);
        update_display(&mut pending, &envelope, true, false);
        assert!(pending.display.stored_state.is_none());
        assert!(pending.display.native_observed_at.is_none());
        assert!(pending.display.completed_roots.is_none());
        assert!(pending.display.quantitative_sample_at.is_none());
        envelope.event = Event::RequestFinished;
        envelope.activity = Activity::Caller;
        envelope.status = Status::Failed;
        envelope.request_finished = true;
        envelope.elapsed = Duration::from_secs(13);
        update_display(&mut pending, &envelope, true, false);
        assert!(pending.display.stored_state.is_none());
        assert_eq!(pending.display.status, MonitorStatus::Failed);
        assert_eq!(
            pending
                .display
                .caller_expression
                .as_ref()
                .unwrap()
                .encoded_bytes,
            217
        );
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn guard_attachment_requires_bound_live_identity_freshness_and_actual_slot_coverage() {
        let binding = GuardBinding {
            path: std::path::Path::new("/workspace/guard-fixture/heartbeat.json"),
        };
        let config = serde_json::json!({"schema":"vakint.physical-memory-floor-config.v1",
            "activation_approved":true,"uid":7,"sample_seconds":1,"threshold_bytes":50000000000_u64,
            "slots":[{"name":"q0","uid":7,"target":{"pid":33,"start_ticks":44}},
                {"name":"future","uid":7,"target":null}]});
        let registration = serde_json::json!({"schema":"vakint.physical-memory-floor-registration.v1",
            "config_sha256":"fixture-digest","threshold_bytes":50000000000_u64,"sample_seconds":1,
            "guard":{"pid":11,"start_ticks":22,"uids":[7,7,7,7]},"slots":{"q0":{},"future":{}}});
        let heartbeat = serde_json::json!({"schema":"vakint.physical-memavailable-guard.v1",
            "guard_pid":11,"threshold_bytes":50000000000_u64,"sample_seconds":1,"latched_abort":false,
            "sample_error":null,"MemAvailable_bytes":60000000000_u64,"slots":{
                "q0":{"state":"ARMED_EXACT_PIDFD","target":{"pid":33,"start_ticks":44}},
                "future":{"state":"WAITING_AUTHORIZED_FUTURE_LAUNCH"}}});
        let identities = (
            ProcessIdentity {
                pid: 11,
                start_ticks: 22,
                uid: 7,
            },
            ProcessIdentity {
                pid: 33,
                start_ticks: 44,
                uid: 7,
            },
        );
        let observe = |config: &serde_json::Value,
                       registration: &serde_json::Value,
                       heartbeat: &serde_json::Value,
                       identities,
                       age| {
            binding.project(
                (config, "fixture-digest"),
                registration,
                heartbeat,
                identities,
                age,
            )
        };
        let report = observe(
            &config,
            &registration,
            &heartbeat,
            identities,
            Duration::ZERO,
        )
        .unwrap();
        assert_eq!(report.status, "active");
        assert!(report.current_process_covered);
        assert_eq!(report.threshold_bytes, Some(50000000000));
        assert_eq!(report.registered_worker.as_ref().unwrap()["slot"], "q0");
        let other_worker = (
            identities.0,
            ProcessIdentity {
                pid: 34,
                ..identities.1
            },
        );
        let unregistered = observe(
            &config,
            &registration,
            &heartbeat,
            other_worker,
            Duration::ZERO,
        )
        .unwrap();
        assert_eq!(unregistered.status, "unknown");
        assert!(!unregistered.current_process_covered);
        let stale = observe(
            &config,
            &registration,
            &heartbeat,
            identities,
            Duration::from_secs(4),
        )
        .unwrap();
        assert_eq!(stale.status, "unknown");
        assert!(!stale.current_process_covered);
        for (field, value) in [
            ("start_ticks", serde_json::json!(23)),
            ("uids", serde_json::json!([8, 8, 8, 8])),
        ] {
            let mut wrong = registration.clone();
            wrong["guard"][field] = value;
            assert!(observe(&config, &wrong, &heartbeat, identities, Duration::ZERO).is_err());
        }
        let mut wrong_digest = registration.clone();
        wrong_digest["config_sha256"] = "other".into();
        assert!(
            observe(
                &config,
                &wrong_digest,
                &heartbeat,
                identities,
                Duration::ZERO
            )
            .is_err()
        );
        let mut latched = heartbeat.clone();
        latched["latched_abort"] = true.into();
        let report = observe(&config, &registration, &latched, identities, Duration::ZERO).unwrap();
        assert_eq!(report.status, "latched_abort");
        assert!(!report.current_process_covered);
        let mut fault = heartbeat.clone();
        fault["sample_error"] = "synthetic OS error".into();
        assert_eq!(
            observe(&config, &registration, &fault, identities, Duration::ZERO)
                .unwrap()
                .status,
            "fault"
        );
        assert_eq!(super::super::ResourceGuardView::default().status, "unknown");
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn guard_attachment_rejects_fifo_and_oversized_inputs_without_a_writer() {
        let directory = tempfile::tempdir().unwrap();
        let fifo = directory.path().join("heartbeat.json");
        rustix::fs::mkfifoat(
            rustix::fs::CWD,
            &fifo,
            rustix::fs::Mode::RUSR | rustix::fs::Mode::WUSR,
        )
        .unwrap();
        let started = Instant::now();
        assert!(GuardBinding::document(&fifo).is_err());
        assert!(started.elapsed() < Duration::from_secs(1));
        let large = directory.path().join("large.json");
        std::fs::write(&large, vec![b' '; 65537]).unwrap();
        assert!(GuardBinding::document(&large).is_err());
        let report = GuardBinding { path: &fifo }.sample();
        assert_eq!(report.status, "unknown");
        assert!(!report.current_process_covered);
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn real_proc_memory_refreshes_during_synthetic_native_silence_and_keeps_cycle_failure() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("resources.json");
        let options = RustRedMonitorOptions {
            progress_snapshot: Some(path.clone()),
            interval: Duration::from_secs(60),
            ..Default::default()
        };
        let failure = MonitorContext::run::<()>(&options, |mut observer, _progress| {
            // Real OS sampling/file publication; synthetic control events only.
            // No saved application, coefficient, cache or reduction is loaded.
            MonitorContext::native_phase(observer.as_deref_mut(), "synthetic_busy_phase", None);
            let deadline = Instant::now() + Duration::from_secs(8);
            let first = loop {
                if let Ok(bytes) = std::fs::read(&path) {
                    let document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
                    if document["monitor"]["resources"]["rss_bytes"].is_u64() {
                        break document;
                    }
                }
                assert!(Instant::now() < deadline, "resource publication timed out");
                thread::sleep(Duration::from_millis(5));
            };
            let first_sample = first["monitor"]["resource_sample_elapsed_seconds"]
                .as_f64()
                .unwrap();
            let mut sample_clocks = vec![first_sample];
            let refreshed = loop {
                let document: serde_json::Value =
                    serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
                if let Some(sample) =
                    document["monitor"]["resource_sample_elapsed_seconds"].as_f64()
                {
                    if sample > *sample_clocks.last().unwrap() {
                        sample_clocks.push(sample);
                    }
                    if sample_clocks.len() >= 3 && sample - first_sample >= 1.5 {
                        break document;
                    }
                }
                assert!(
                    Instant::now() < deadline,
                    "independent OS sample clock did not advance across multiple heartbeats"
                );
                thread::sleep(Duration::from_millis(5));
            };
            assert!(
                sample_clocks
                    .windows(2)
                    .all(|samples| samples[1] > samples[0])
            );
            assert!(
                refreshed["monitor"]["resources"]["sample_age_seconds"]
                    .as_f64()
                    .unwrap()
                    <= 2.5,
                "independent resource sample is stale: {}",
                refreshed["monitor"]["resources"]
            );
            assert!(
                refreshed["monitor"]["published_unix_seconds"]
                    .as_f64()
                    .unwrap()
                    > first["monitor"]["published_unix_seconds"].as_f64().unwrap()
            );
            assert_eq!(
                refreshed["sequence"], first["sequence"],
                "heartbeat invented observer progress"
            );
            assert!(
                refreshed["monitor"]["native_document_age_seconds"]
                    .as_f64()
                    .unwrap()
                    >= 1.5
            );
            assert!(refreshed["monitor"]["last_cycle"].is_null());
            let mut cycle = Envelope::new(Event::CycleDetected, "synthetic-resource-fixture");
            cycle.activity = Activity::CoefficientCombination;
            cycle.status = Status::Failed;
            observer.as_mut().unwrap().emit(cycle);
            Err(VakintError::EvaluationError(
                "synthetic cycle fixture".into(),
            ))
        })
        .unwrap_err();
        assert!(matches!(failure, VakintError::EvaluationError(message)
            if message == "synthetic cycle fixture"));
        let document: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        let resources = &document["monitor"]["resources"];
        for field in [
            "rss_bytes",
            "peak_rss_bytes",
            "mem_total_bytes",
            "mem_available_bytes",
            "mem_free_bytes",
        ] {
            assert!(resources[field].is_u64(), "{field}");
        }
        assert!(
            resources["peak_rss_bytes"].as_u64().unwrap()
                >= resources["rss_bytes"].as_u64().unwrap()
        );
        assert!(
            resources["source"]
                .as_str()
                .unwrap()
                .contains("/proc/meminfo")
        );
        assert_eq!(document["monitor"]["status"], "Failed");
        assert_eq!(
            document["monitor"]["global_remaining_work_certificate"],
            false
        );
        assert!(document["monitor"]["last_cycle"].is_object());
        assert_eq!(document["monitor"]["schema"], "vakint.monitor.v2");
        let model: super::super::model::MonitorModel =
            serde_json::from_value(document["monitor"]["model"].clone()).unwrap();
        // Synthetic phases only: no native census, so no estimate is shown.
        assert!(model.ordered.is_none() && model.dfs.is_none());
        assert!(model.memory.verified && model.memory.rss_bytes.is_some());
        assert!(
            model
                .events
                .iter()
                .any(|event| event.contains("cycle detected"))
        );
        #[cfg(feature = "progress-tui")]
        {
            let buffer = super::super::tui::tests::render(
                &model,
                super::super::UiView::default(),
                80,
                24,
                false,
            );
            let rendered = super::super::tui::tests::text(&buffer);
            for label in [
                "RSS",
                "avail",
                "cycle detected",
                "FAILED",
                "synthetic busy phase",
            ] {
                assert!(rendered.contains(label), "missing {label}:\n{rendered}");
            }
        }
    }

    #[test]
    fn dirty_activity_respects_file_cadence_and_final_document_is_drained() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("latest.json");
        let options = RustRedMonitorOptions {
            progress_snapshot: Some(path.clone()),
            interval: Duration::from_secs(60),
            ..Default::default()
        };
        let result = MonitorContext::run(&options, |mut observer, _progress| {
            let deadline = Instant::now() + Duration::from_secs(5);
            while !path.exists() {
                assert!(
                    Instant::now() < deadline,
                    "first snapshot was not published"
                );
                thread::sleep(Duration::from_millis(1));
            }
            let first = std::fs::read(&path).unwrap();
            for _ in 0..100 {
                MonitorContext::native_phase(observer.as_deref_mut(), "busy_phase", None);
            }
            thread::sleep(Duration::from_millis(100));
            assert_eq!(
                std::fs::read(&path).unwrap(),
                first,
                "ordinary dirty notices bypassed the interval"
            );
            Ok(())
        });
        result.unwrap();
        let final_document: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        assert_eq!(final_document["status"], "succeeded");
        assert_eq!(final_document["request_finished"], true);
        assert_eq!(final_document["caller_phase"], "busy_phase");
        assert_eq!(final_document["monitor"]["schema"], "vakint.monitor.v2");
        assert_eq!(
            final_document["monitor"]["model"]["stage"]["id"],
            "busy_phase"
        );
        assert_eq!(final_document["monitor"]["model"]["status"], "Succeeded");
    }

    #[test]
    fn cheap_and_forwarded_notices_retain_the_coherent_quantitative_sample() {
        use rustred::solver::{
            CandidateRoutedApplicationPhase, CandidateRoutedApplicationSnapshot,
            CandidateRoutedFrontierSample,
        };
        let mut pending = Pending::default();
        let mut envelope = Envelope::new(Event::Snapshot, "fake-only");
        envelope.sequence = 1;
        envelope.elapsed = Duration::from_secs(10);
        envelope.snapshot = Some(CandidateRoutedApplicationSnapshot {
            sequence: 1,
            elapsed: Duration::from_secs(10),
            phase: CandidateRoutedApplicationPhase::Expansion,
            status: Status::Running,
            statistics: Default::default(),
            unique_nodes: 20,
            active_nodes: 1,
            pending_frames: 12,
            cached: Default::default(),
            pinned: None,
            eligible: None,
        });
        envelope.frontier = Some(CandidateRoutedFrontierSample {
            unique_nodes: 12,
            ..Default::default()
        });
        envelope.metrics.completed_unique_operational_nodes = 5;
        update_display(&mut pending, &envelope, true, true);
        let epoch = pending.display.native_epoch;
        envelope.event = Event::ActivityStarted;
        envelope.sequence = 2;
        envelope.elapsed = Duration::from_secs(30);
        envelope.native_summary_age = Some(Duration::ZERO);
        envelope.frontier = None;
        envelope.metrics.completed_unique_operational_nodes = 999;
        update_display(&mut pending, &envelope, true, false);
        assert_eq!(pending.display.completed_unique, Some(5));
        assert_eq!(pending.display.pending_unique.as_ref().unwrap().count, 12);
        assert_eq!(
            pending.display.quantitative_sample_at,
            Some(Duration::from_secs(10))
        );
        assert_eq!(pending.display.quantitative_sample_sequence, 1);
        // Saved forwarding can be non-Caller but always has a caller phase.
        envelope.activity = Activity::TerminalSubstitution;
        envelope.caller_phase = Some("saved_terminal_forward");
        envelope.frontier = Some(CandidateRoutedFrontierSample {
            unique_nodes: 999,
            ..Default::default()
        });
        envelope.sequence = 3;
        envelope.elapsed = Duration::from_secs(40);
        update_display(&mut pending, &envelope, true, false);
        assert_eq!(pending.display.native_epoch, epoch);
        assert_eq!(pending.display.completed_unique, Some(5));
        assert_eq!(pending.display.pending_unique.as_ref().unwrap().count, 12);
        assert_eq!(
            pending.display.quantitative_sample_at,
            Some(Duration::from_secs(10))
        );
        assert_eq!(pending.display.quantitative_sample_sequence, 1);
    }

    #[test]
    fn collection_activity_counters_do_not_depend_on_or_refresh_the_frontier_census() {
        use rustred::solver::{
            CandidateRoutedApplicationPhase, CandidateRoutedApplicationSnapshot,
        };
        // Actual native envelope fields, without a frontier projection, reduction
        // or any symbolic payload. The coherent rate tuple is deliberately older.
        let mut pending = Pending::default();
        pending.display.quantitative_sample_at = Some(Duration::from_secs(10));
        pending.display.quantitative_sample_sequence = 1;
        pending.display.completed_roots = Some(1);
        pending.display.total_roots = Some(1750);
        pending.display.completed_unique = Some(5);
        let mut envelope = Envelope::new(Event::ActivityStarted, "native-family");
        envelope.activity = Activity::RootCollection;
        envelope.snapshot = Some(CandidateRoutedApplicationSnapshot {
            sequence: 42,
            elapsed: Duration::from_secs(30),
            phase: CandidateRoutedApplicationPhase::RootCollection,
            status: Status::Running,
            statistics: Default::default(),
            unique_nodes: 20,
            active_nodes: 1,
            pending_frames: 12,
            cached: Default::default(),
            pinned: None,
            eligible: None,
        });
        envelope.sequence = 42;
        envelope.elapsed = Duration::from_secs(30);
        envelope.metrics.requested_roots = Some(1750);
        envelope.metrics.completed_roots = 177;
        envelope.complexity.contribution_index = Some(3);
        envelope.complexity.contribution_total = Some(153);
        update_display(&mut pending, &envelope, false, false);
        let sample = pending.display.native_collection.as_ref().unwrap();
        assert_eq!(
            (sample.completed_roots, sample.total_roots),
            (Some(177), Some(1750))
        );
        assert_eq!(
            (sample.contribution_index, sample.contribution_total),
            (Some(3), Some(153))
        );
        assert_eq!(sample.sequence, 42);
        assert_eq!(
            pending.display.native_collection_sample_at,
            Some(Duration::from_secs(30))
        );
        assert_eq!(
            pending.display.quantitative_sample_at,
            Some(Duration::from_secs(10))
        );
        assert_eq!(pending.display.quantitative_sample_sequence, 1);
        assert_eq!(pending.display.completed_roots, Some(1));
        assert_eq!(pending.display.completed_unique, Some(5));
        assert!(!pending.display.request_finished);
        assert_eq!(pending.display.status, MonitorStatus::Running);

        // A saved/caller summary can repeat native fields without being a new
        // native observation. It must not refresh collection age or counters.
        envelope.caller_phase = Some("saved_terminal_forward");
        envelope.sequence = 43;
        envelope.elapsed = Duration::from_secs(40);
        envelope.metrics.completed_roots = 999;
        update_display(&mut pending, &envelope, true, false);
        assert_eq!(
            pending.display.native_collection.as_ref().unwrap().sequence,
            42
        );
        assert_eq!(
            pending.display.native_collection_sample_at,
            Some(Duration::from_secs(30))
        );
        let mut state = MonitorState::default();
        state.observe(pending.display.clone(), Duration::from_secs(100));
        assert_eq!(
            state.presentation(Duration::from_secs(136))["native_collection"]["sample_age_seconds"],
            46.0
        );
        assert_eq!(pending.display.quantitative_sample_sequence, 1);

        envelope.caller_phase = None;
        envelope.event = Event::RootCollected;
        envelope.sequence = 44;
        envelope.elapsed = Duration::from_secs(50);
        envelope.metrics.completed_roots = 178;
        update_display(&mut pending, &envelope, false, false);
        let sample = pending.display.native_collection.as_ref().unwrap();
        assert_eq!(sample.completed_roots, Some(178));
        assert!(sample.contribution_index.is_none() && sample.contribution_total.is_none());
        assert!(!pending.display.request_finished);
        envelope.event = Event::CoreFinished;
        envelope.status = Status::Succeeded;
        update_display(&mut pending, &envelope, false, false);
        let sample = pending.display.native_collection.as_ref().unwrap();
        assert!(sample.contribution_index.is_none() && sample.contribution_total.is_none());
        assert!(!pending.display.request_finished);
        envelope.status = Status::Running;
        envelope.activity = Activity::RootMaterialization;
        envelope.event = Event::ActivityStarted;
        envelope.sequence = 45;
        envelope.metrics.requested_roots = None;
        update_display(&mut pending, &envelope, false, false);
        let sample = pending.display.native_collection.as_ref().unwrap();
        assert!(sample.completed_roots.is_none() && sample.total_roots.is_none());
        assert!(sample.contribution_index.is_none() && sample.contribution_total.is_none());

        envelope.activity = Activity::Admission;
        envelope.caller_phase = Some("entry_admission");
        envelope.snapshot = None;
        update_display(&mut pending, &envelope, false, false);
        assert!(pending.display.native_collection.is_none());
        assert!(pending.display.native_collection_sample_at.is_none());
        // A new native epoch also clears any prior collection observation.
        envelope.activity = Activity::RootCollection;
        envelope.caller_phase = None;
        // No actual native snapshot: copied/default counters stay unobserved.
        update_display(&mut pending, &envelope, false, false);
        assert!(pending.display.native_collection.is_none());
        envelope.snapshot = Some(CandidateRoutedApplicationSnapshot {
            sequence: 46,
            elapsed: Duration::from_secs(50),
            phase: CandidateRoutedApplicationPhase::RootCollection,
            status: Status::Running,
            statistics: Default::default(),
            unique_nodes: 20,
            active_nodes: 1,
            pending_frames: 12,
            cached: Default::default(),
            pinned: None,
            eligible: None,
        });
        update_display(&mut pending, &envelope, false, false);
        assert!(pending.display.native_collection.is_some());
        envelope.activity = Activity::Expansion;
        update_display(&mut pending, &envelope, false, true);
        assert!(pending.display.native_collection.is_none());
    }

    #[test]
    fn fast_core_finish_retains_final_counts_before_outer_caller_finish() {
        use rustred::solver::{
            CandidateRoutedApplicationPhase, CandidateRoutedApplicationSnapshot,
            CandidateRoutedFrontierSample,
        };
        // Only fake envelopes and the bounded in-memory pending queue; no
        // solver, worker thread, terminal, file, sleep or reduction is started.
        let shared = Arc::new(Shared::new());
        let (wake, _receiver) = mpsc::sync_channel(1);
        let handle = MonitorHandle {
            shared: Arc::clone(&shared),
            wake,
            interval: Duration::from_secs(1),
        };
        let mut snapshot = CandidateRoutedApplicationSnapshot {
            sequence: 1,
            elapsed: Duration::ZERO,
            phase: CandidateRoutedApplicationPhase::Admission,
            status: Status::Running,
            statistics: Default::default(),
            unique_nodes: 0,
            active_nodes: 0,
            pending_frames: 0,
            cached: Default::default(),
            pinned: None,
            eligible: None,
        };
        let mut envelope = Envelope::new(Event::Snapshot, "fake-fast-finish");
        envelope.sequence = 1;
        envelope.snapshot = Some(snapshot);
        envelope.frontier = Some(CandidateRoutedFrontierSample::default());
        envelope.metrics.requested_roots = Some(1);
        assert!(matches!(handle.observe(&envelope), Ok(Control::Continue)));
        {
            // Simulate the worker draining only the initial publication flag.
            let mut pending = shared.pending();
            pending.force_publish = false;
            pending.document = None;
        }
        snapshot.sequence = 2;
        snapshot.elapsed = Duration::from_millis(100);
        snapshot.phase = CandidateRoutedApplicationPhase::RootCollection;
        snapshot.status = Status::Succeeded;
        snapshot.unique_nodes = 3;
        snapshot.cached.entries = 3;
        snapshot.statistics.persistent_cache.requested_root_hits = 1;
        envelope.event = Event::CoreFinished;
        envelope.activity = Activity::RootCollection;
        envelope.sequence = 2;
        envelope.elapsed = Duration::from_millis(100);
        envelope.status = Status::Succeeded;
        envelope.snapshot = Some(snapshot);
        envelope.metrics.completed_unique_operational_nodes = 3;
        envelope.metrics.completion_attempts = 3;
        envelope.metrics.completed_roots = 1;
        envelope.frontier = Some(CandidateRoutedFrontierSample {
            exact: true,
            ..Default::default()
        });
        assert!(matches!(handle.observe(&envelope), Ok(Control::Continue)));
        {
            let pending = shared.pending();
            assert_eq!(pending.last_document_at, Some(Duration::from_millis(100)));
            assert!(pending.document.is_some());
            assert!(
                !pending.force_publish,
                "core completion must not force outer success publication"
            );
            assert_eq!(pending.display.status, MonitorStatus::Running);
            assert!(!pending.display.request_finished);
            assert_eq!(pending.display.completed_unique, Some(3));
        }
        envelope.event = Event::RequestFinished;
        envelope.activity = Activity::Caller;
        envelope.caller_phase = Some("request_done");
        envelope.sequence = 3;
        envelope.elapsed = Duration::from_millis(200);
        envelope.request_finished = true;
        envelope.frontier = None;
        assert!(matches!(handle.observe(&envelope), Ok(Control::Continue)));
        let pending = shared.pending();
        assert_eq!(pending.display.native_epoch, 1);
        assert_eq!(pending.display.completed_unique, Some(3));
        assert_eq!(pending.display.pending_unique.as_ref().unwrap().count, 0);
        assert_eq!(
            pending.display.quantitative_sample_at,
            Some(Duration::from_millis(100))
        );
        assert_eq!(pending.display.quantitative_sample_sequence, 2);
        let cache = pending.display.dfs_cache.unwrap();
        assert_eq!(cache.persistent_hits, 1);
        assert_eq!(cache.cached_entries, 3);
    }
    #[test]
    fn native_activity_flips_do_not_restart_the_stage_clock() {
        let mut pending = Pending::default();
        for (seconds, phase, activity) in [
            (0, Some("data_loading"), Activity::Caller),
            (5, None, Activity::Expansion),
            (6, None, Activity::CoefficientCombination),
            (7, None, Activity::Transport),
            (9, None, Activity::CoefficientCombination),
        ] {
            let mut envelope = Envelope::new(Event::ActivityStarted, "stage-fixture");
            envelope.caller_phase = phase;
            envelope.activity = activity;
            envelope.elapsed = Duration::from_secs(seconds);
            update_display(&mut pending, &envelope, false, false);
        }
        // The legacy phase label follows every activity; the stage does not.
        assert_eq!(pending.display.phase_started_at, Duration::from_secs(9));
        assert_eq!(pending.display.stage, NATIVE_STAGE);
        assert_eq!(pending.display.stage_started_at, Duration::from_secs(5));
        let mut state = MonitorState::default();
        state.observe(pending.display.clone(), Duration::from_secs(9));
        let model = state.live_model(Duration::from_secs(12));
        assert_eq!(model.stage.seconds, 7.0);
        assert_eq!(
            model.stage.activity.as_deref(),
            Some("coefficient combination")
        );
        assert_eq!(
            model
                .stages
                .iter()
                .map(|total| (total.kind, total.seconds))
                .collect::<Vec<_>>(),
            [
                (super::super::model::StageKind::DataLoad, 5.0),
                (super::super::model::StageKind::Native, 7.0)
            ]
        );
    }

    /// Replay a recorded monitor history (compact JSONL written by
    /// `SCRATCHPAD/polish-tui/extract_history.py`) through the real display
    /// path and print the screens at the requested wall times:
    /// `VAKINT_MONITOR_REPLAY=<jsonl> VAKINT_MONITOR_REPLAY_AT=600,5000 \
    ///  VAKINT_MONITOR_REPLAY_OUT=<dir> cargo test ... -- --ignored replay`.
    #[cfg(feature = "progress-tui")]
    #[test]
    #[ignore = "needs a recorded monitor history (VAKINT_MONITOR_REPLAY)"]
    fn replay_recorded_monitor_history() {
        use std::io::BufRead;
        let path = std::env::var_os("VAKINT_MONITOR_REPLAY").expect("VAKINT_MONITOR_REPLAY");
        let output = std::env::var_os("VAKINT_MONITOR_REPLAY_OUT").map(std::path::PathBuf::from);
        let mut times = std::env::var("VAKINT_MONITOR_REPLAY_AT")
            .unwrap_or_else(|_| "600,5000,16500,17790,19000".into())
            .split(',')
            .map(|time| time.trim().parse::<f64>().unwrap())
            .collect::<VecDeque<_>>();
        let activity = |name: &str| match name {
            "Admission" => Activity::Admission,
            "Transport" => Activity::Transport,
            "OwnerPreparation" => Activity::OwnerPreparation,
            "RootCollection" => Activity::RootCollection,
            "RootMaterialization" => Activity::RootMaterialization,
            "CoefficientCombination" => Activity::CoefficientCombination,
            _ => Activity::Expansion,
        };
        let mut pending = Pending::default();
        pending.display.run = Some(RunConfig {
            n_cores: 1,
            arithmetic: "exact".into(),
            step_cache: "off".into(),
        });
        let mut state = MonitorState::default();
        let reader = std::io::BufReader::new(std::fs::File::open(path).unwrap());
        let mut sequence = 0;
        for line in reader.lines() {
            let row: serde_json::Value = serde_json::from_str(&line.unwrap()).unwrap();
            let wall = row["w"].as_f64().unwrap();
            let now = Duration::from_secs_f64(wall);
            let phase = row["phase"].as_str().unwrap_or_default();
            sequence += 1;
            let mut envelope = Envelope::new(Event::Snapshot, "5L zero-momentum (replay)");
            envelope.sequence = sequence;
            envelope.elapsed = now;
            let counts = row["ordered"].as_object().map(|ordered| {
                let count = |name: &str| ordered[name].as_u64().unwrap_or_default() as usize;
                rustred::solver::CandidateOrderedReductionProgress {
                    completed_phases: count("completed_phases"),
                    total_phases: count("total_phases"),
                    phase_kind: if ordered["phase_kind"] == "Routing" {
                        rustred::solver::CandidateOrderedPhaseKind::Routing
                    } else {
                        rustred::solver::CandidateOrderedPhaseKind::Reduction
                    },
                    active_support: ordered["active_support"].as_u64().map(|v| v as usize),
                    owner_index: ordered["owner_index"].as_u64().map(|v| v as usize),
                    input_keys: count("input_keys"),
                    frontier_keys: count("frontier_keys"),
                    peak_frontier_keys: count("peak_frontier_keys"),
                    terminal_keys: count("terminal_keys"),
                    frontier_coefficient_monomials: count("frontier_coefficient_monomials"),
                    peak_frontier_coefficient_monomials: count(
                        "peak_frontier_coefficient_monomials",
                    ),
                    terminal_coefficient_monomials: count("terminal_coefficient_monomials"),
                    peak_terminal_coefficient_monomials: count(
                        "peak_terminal_coefficient_monomials",
                    ),
                    emitted_terms: count("emitted_terms"),
                    merged_terms: count("merged_terms"),
                    cancelled_terms: count("cancelled_terms"),
                    terminal_merges: count("terminal_merges"),
                    terminal_cancellations: count("terminal_cancellations"),
                    processed_keys: count("processed_keys"),
                    ..Default::default()
                }
            });
            match phase.strip_prefix("native ") {
                Some(name) => {
                    envelope.activity = activity(name);
                    envelope.ordered = counts;
                }
                None => {
                    envelope.activity = Activity::Caller;
                    envelope.caller_phase = Some(phase);
                }
            }
            update_display(&mut pending, &envelope, false, false);
            let display = &mut pending.display;
            let caller = |value: &serde_json::Value, label: &str| {
                value.as_array().map(|work| super::super::CallerWork {
                    phase: work.get(2).and_then(|v| v.as_str()).unwrap_or(label).into(),
                    completed: work[0].as_u64().unwrap_or_default() as usize,
                    total: work[1].as_u64().unwrap_or_default() as usize,
                    unit: String::new(),
                    sampled_at: now,
                })
            };
            display.ordered_batches = caller(&row["batch"], "");
            display.reduction_cohorts = caller(&row["cohort"], "");
            display.resources = super::super::ResourceUsage {
                process_identity_verified: true,
                rss_bytes: row["rss"].as_u64(),
                peak_rss_bytes: row["peak"].as_u64(),
                cpu_percent: row["cpu"].as_f64(),
                mem_available_bytes: row["avail"].as_u64(),
                mem_total_bytes: row["total"].as_u64(),
                source: Some("replay".into()),
                ..Default::default()
            };
            display.resource_sample_at = Some(now);
            state.observe(display.clone(), now);
            while times.front().is_some_and(|time| *time <= wall) {
                let at = times.pop_front().unwrap();
                let model = state.live_model(now);
                for (width, height) in [(80, 24), (160, 40)] {
                    let screen = super::super::tui::tests::text(&super::super::tui::tests::render(
                        &model,
                        super::super::UiView::default(),
                        width,
                        height,
                        true,
                    ));
                    println!("== replay t={at}s (row at {wall:.0}s) {width}x{height}\n{screen}");
                    if let Some(output) = &output {
                        std::fs::create_dir_all(output).unwrap();
                        std::fs::write(
                            output.join(format!("replay-{at:.0}s-{width}x{height}.txt")),
                            screen,
                        )
                        .unwrap();
                    }
                }
            }
        }
    }

    /// Record the published model of a real evaluation (default: a three-loop
    /// tadpole) every 100 ms and print/write its screens:
    /// `VAKINT_MONITOR_CAPTURE_OUT=<dir> [VAKINT_MONITOR_CAPTURE_INPUT=<expr>]`.
    #[cfg(feature = "progress-tui")]
    #[test]
    #[ignore = "captures the screens of a real evaluation (VAKINT_MONITOR_CAPTURE_OUT)"]
    fn capture_evaluation_screens() {
        use crate::{
            EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
            RustRedMasterMode, Vakint, VakintSettings,
        };
        let output = std::path::PathBuf::from(
            std::env::var_os("VAKINT_MONITOR_CAPTURE_OUT").expect("VAKINT_MONITOR_CAPTURE_OUT"),
        );
        let input = std::env::var("VAKINT_MONITOR_CAPTURE_INPUT")
            .unwrap_or_else(|_| "topo(I3L(muvsq,2,1,1,1,1,1))".into());
        std::fs::create_dir_all(&output).unwrap();
        let snapshot = output.join("monitor.json");
        let settings = VakintSettings {
            evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
                RustRedEvaluationOptions {
                    master_mode: RustRedMasterMode::Retain,
                },
            )]),
            integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD,
            use_dot_product_notation: true,
            form_exe_path: "/monitor-capture-must-not-use-form".into(),
            n_cores: std::env::var("VAKINT_N_CORES")
                .ok()
                .and_then(|cores| cores.parse().ok())
                .unwrap_or(4),
            ..Default::default()
        };
        let engine = Vakint::new().unwrap();
        let expression = crate::vakint_parse!(&input).unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        let poller = {
            let stop = Arc::clone(&stop);
            let snapshot = snapshot.clone();
            thread::spawn(move || {
                let mut frames = Vec::new();
                let mut last = None;
                while !stop.load(Ordering::Relaxed) {
                    if let Ok(bytes) = std::fs::read(&snapshot)
                        && last.as_ref() != Some(&bytes)
                    {
                        if let Ok(document) = serde_json::from_slice::<serde_json::Value>(&bytes)
                            && let Ok(model) =
                                serde_json::from_value::<super::super::model::MonitorModel>(
                                    document["monitor"]["model"].clone(),
                                )
                        {
                            frames.push(model);
                        }
                        last = Some(bytes);
                    }
                    thread::sleep(Duration::from_millis(20));
                }
                frames
            })
        };
        let started = Instant::now();
        let result = engine
            .evaluate_with_monitor(
                &settings,
                expression.as_view(),
                &RustRedMonitorOptions {
                    progress_snapshot: Some(snapshot.clone()),
                    interval: Duration::from_millis(100),
                    ..Default::default()
                },
            )
            .unwrap();
        let elapsed = started.elapsed();
        stop.store(true, Ordering::Relaxed);
        let mut frames = poller.join().unwrap();
        let last: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&snapshot).unwrap()).unwrap();
        frames.push(serde_json::from_value(last["monitor"]["model"].clone()).unwrap());
        let count = frames.len();
        let picks = (0..6)
            .map(|index| index * (count - 1) / 5)
            .collect::<std::collections::BTreeSet<_>>();
        for index in picks {
            for (width, height) in [(80, 24), (160, 40)] {
                let screen = super::super::tui::tests::text(&super::super::tui::tests::render(
                    &frames[index],
                    super::super::UiView::default(),
                    width,
                    height,
                    true,
                ));
                println!("== frame {index}/{count} {width}x{height}\n{screen}");
                std::fs::write(
                    output.join(format!("frame-{index:03}-{width}x{height}.txt")),
                    screen,
                )
                .unwrap();
            }
        }
        println!(
            "{input}: {} terms in {:.2}s, {count} published models",
            result.as_view().nterms(),
            elapsed.as_secs_f64()
        );
    }

    #[test]
    fn activity_refreshes_current_native_key_without_fabricating_a_census() {
        use rustred::{family::IntegralKey, solver::CandidateRoutedKeyDegrees};
        let first = IntegralKey::try_new([-2, 4, 1]).unwrap();
        let second = IntegralKey::try_new([-1, 2, 8]).unwrap();
        let mut pending = Pending::default();
        let mut event = Envelope::new(Event::ActivityStarted, "fake-current-only");
        event.current = Some(CandidateRoutedWorkRef::Route(&first));
        event.degrees = Some(CandidateRoutedKeyDegrees::from_key(&first));
        event.metrics.max_seen_degrees.numerator_rank = 99;
        update_display(&mut pending, &event, false, false);
        assert_eq!(pending.display.current_degrees, Some((2, 5, 3)));
        assert!(
            pending
                .display
                .current_key
                .as_ref()
                .unwrap()
                .contains("-2,4,1")
        );
        assert!(pending.display.quantitative_sample_at.is_none());
        event.current = Some(CandidateRoutedWorkRef::Route(&second));
        event.degrees = Some(CandidateRoutedKeyDegrees::from_key(&second));
        update_display(&mut pending, &event, false, false);
        assert_eq!(pending.display.current_degrees, Some((1, 10, 9)));
        assert!(
            pending
                .display
                .current_key
                .as_ref()
                .unwrap()
                .contains("-1,2,8")
        );
        event.activity = Activity::Caller;
        event.caller_phase = Some("numerical_materialization");
        update_display(&mut pending, &event, false, false);
        assert!(pending.display.current_key.is_none());
        assert!(pending.display.current_degrees.is_none());
        assert!(pending.display.quantitative_sample_at.is_none());
    }
}

#[cfg(test)]
mod disabled_monitor_tests {
    use super::*;

    #[test]
    fn default_off_invokes_the_unobserved_operation_once() {
        let mut calls = 0;
        let value = MonitorContext::run(
            &RustRedMonitorOptions::default(),
            |observation, _progress| {
                calls += 1;
                assert!(observation.is_none());
                Ok(17)
            },
        )
        .unwrap();
        assert_eq!(value, 17);
        assert_eq!(calls, 1);
    }

    #[test]
    fn run_line_names_the_step_cache_the_registry_opens() {
        use crate::{OrderedCacheMode, OrderedCacheSettings};
        let label_with = |mode, directory: Option<&str>, shipped| {
            step_cache_label(&OrderedCacheSettings {
                mode,
                directory: directory.map(Into::into),
                shipped,
                ..Default::default()
            })
        };
        let label = |mode, directory| label_with(mode, directory, true);
        assert_eq!(label(OrderedCacheMode::Off, None), "off");
        assert_eq!(label(OrderedCacheMode::Off, Some("cache")), "off");
        assert_eq!(
            label(OrderedCacheMode::ReadWrite, None),
            "read-write (in memory)"
        );
        assert_eq!(
            label(OrderedCacheMode::ReadWrite, Some("cache")),
            "read-write"
        );
        assert_eq!(
            label(OrderedCacheMode::ReadOnly, Some("cache")),
            "read-only"
        );
        // Read-only without a directory replays the accepted shipped caches
        // in place (the default uses them) ...
        assert_eq!(
            label(OrderedCacheMode::ReadOnly, None),
            "read-only (shipped caches only)"
        );
        // ... and opens no cache when shipped caches are not used.
        assert_eq!(
            label_with(OrderedCacheMode::ReadOnly, None, false),
            "off (read-only needs a directory)"
        );
        assert_eq!(
            label_with(OrderedCacheMode::ReadOnly, Some("cache"), false),
            "read-only"
        );
    }
}

#[cfg(test)]
mod responsiveness_tests {
    use super::*;

    fn wait_job_document(
        path: &std::path::Path,
        predicate: impl Fn(&serde_json::Value) -> bool,
    ) -> serde_json::Value {
        let deadline = Instant::now() + Duration::from_secs(4);
        loop {
            if let Ok(bytes) = std::fs::read(path)
                && let Ok(document) = serde_json::from_slice(&bytes)
                && predicate(&document)
            {
                return document;
            }
            assert!(Instant::now() < deadline, "job lifecycle was not published");
            thread::sleep(Duration::from_millis(5));
        }
    }

    #[test]
    fn default_off_job_runs_once_and_preserves_its_original_error() {
        let mut calls = 0;
        let error = RustRedMonitorScope::run(&RustRedMonitorOptions::default(), |scope| {
            calls += 1;
            scope.phase("prepared_input_loading");
            scope.evaluate(|observer, progress| {
                assert!(observer.is_none() && progress.is_none());
                Ok(17)
            })?;
            Err::<(), _>(VakintError::EvaluationError("original close error".into()))
        })
        .unwrap_err();
        assert_eq!(calls, 1);
        assert!(
            matches!(error, VakintError::EvaluationError(text) if text == "original close error")
        );
    }

    #[test]
    fn job_owner_spans_loading_api_status_only_updates_and_durable_output() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("job.json");
        let options = RustRedMonitorOptions {
            progress_snapshot: Some(path.clone()),
            interval: Duration::from_secs(60),
            ..Default::default()
        };
        let value = RustRedMonitorScope::run(&options, |scope| {
            scope.phase("prepared_input_loading");
            let first =
                wait_job_document(&path, |d| d["monitor"]["phase"] == "prepared_input_loading");
            assert_eq!(first["monitor"]["scope_kind"], "job");
            assert_eq!(first["monitor"]["api_status"], "NotStarted");
            assert_eq!(first["monitor"]["job_finished"], false);
            let owner = first["monitor"]["request_sequence"].clone();
            let result = scope.evaluate(|observer, _| {
                MonitorContext::native_phase(observer, "retained_output", None);
                // Force consumption of the final API phase before its private
                // status-only update; that update must not need another event.
                wait_job_document(&path, |d| {
                    d["monitor"]["phase"] == "retained_output"
                        && d["monitor"]["api_status"] == "Running"
                });
                Ok(17)
            })?;
            let api = wait_job_document(&path, |d| d["monitor"]["api_status"] == "Succeeded");
            assert_eq!(api["monitor"]["status"], "Running");
            assert_eq!(api["monitor"]["job_finished"], false);
            assert_eq!(api["monitor"]["request_sequence"], owner);
            scope.phase("result_expression_serialization");
            let output = wait_job_document(&path, |d| {
                d["monitor"]["phase"] == "result_expression_serialization"
            });
            assert_eq!(output["monitor"]["status"], "Running");
            assert_eq!(output["monitor"]["api_status"], "Succeeded");
            assert_eq!(output["monitor"]["request_sequence"], owner);
            scope.phase("incomplete_record_cleanup");
            Ok::<_, VakintError>(result)
        })
        .unwrap();
        assert_eq!(value, 17);
        let done = wait_job_document(&path, |d| d["monitor"]["job_finished"] == true);
        assert_eq!(done["monitor"]["status"], "Succeeded");
        assert_eq!(done["monitor"]["api_status"], "Succeeded");
    }

    #[test]
    fn job_errors_before_and_after_api_keep_their_failure_boundary() {
        for boundary in ["loading", "api", "close"] {
            let directory = tempfile::tempdir().unwrap();
            let path = directory.path().join("failed-job.json");
            let options = RustRedMonitorOptions {
                progress_snapshot: Some(path.clone()),
                ..Default::default()
            };
            let error = RustRedMonitorScope::run(&options, |scope| {
                scope.phase("prepared_input_loading");
                if boundary != "loading" {
                    scope.phase("retained_api_evaluation");
                    scope.evaluate(|_, _| {
                        if boundary == "api" {
                            Err(VakintError::EvaluationError("original job error".into()))
                        } else {
                            Ok(17)
                        }
                    })?;
                    scope.phase("running_cache_close");
                }
                Err::<(), _>(VakintError::EvaluationError("original job error".into()))
            })
            .unwrap_err();
            assert!(
                matches!(error, VakintError::EvaluationError(text) if text == "original job error")
            );
            let done = wait_job_document(&path, |d| d["monitor"]["job_finished"] == true);
            assert_eq!(done["monitor"]["status"], "Failed");
            assert_eq!(
                done["monitor"]["api_status"],
                match boundary {
                    "loading" => "NotStarted",
                    "api" => "Failed",
                    _ => "Succeeded",
                }
            );
            assert_eq!(
                done["monitor"]["phase"],
                match boundary {
                    "loading" => "prepared_input_loading",
                    "api" => "retained_api_evaluation",
                    _ => "running_cache_close",
                }
            );
        }
    }

    #[test]
    fn early_preparation_success_never_claims_the_reduction_api_ran() {
        for stage in ["diagram_dressing", "prepared_input_report"] {
            let directory = tempfile::tempdir().unwrap();
            let path = directory.path().join("prepared.json");
            let options = RustRedMonitorOptions {
                progress_snapshot: Some(path.clone()),
                ..Default::default()
            };
            RustRedMonitorScope::run(&options, |scope| {
                scope.phase(stage);
                Ok::<_, VakintError>(())
            })
            .unwrap();
            let done = wait_job_document(&path, |d| d["monitor"]["job_finished"] == true);
            assert_eq!(done["monitor"]["api_status"], "NotStarted");
            assert_eq!(done["monitor"]["status"], "Succeeded");
        }
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn attachment_sampling_starts_unbound_and_retains_one_worker_identity() {
        let started = Instant::now();
        let task = ResourceTask::new_attachment(std::process::id(), started).unwrap();
        let binding = task.binding();
        let deadline = Instant::now() + Duration::from_secs(4);
        let initial = loop {
            if let Some((sample, _)) = task.take() {
                break sample;
            }
            assert!(Instant::now() < deadline);
            thread::sleep(Duration::from_millis(5));
        };
        assert!(initial.mem_available_bytes.is_some());
        assert!(!initial.process_identity_verified && initial.rss_bytes.is_none());
        assert!(binding.bound_start_ticks().is_none());
        let start = ResourceSampler::current_start_ticks(std::process::id()).unwrap();
        assert!(binding.try_bind_start_ticks(start));
        assert!(binding.try_bind_start_ticks(start));
        assert!(!binding.try_bind_start_ticks(start + 1));
        loop {
            if let Some((sample, at)) = task.take()
                && sample.process_identity_verified
            {
                assert_eq!(sample.process_start_ticks, Some(start));
                assert!(sample.rss_bytes.is_some());
                assert!(started.elapsed().saturating_sub(at) <= Duration::from_millis(2500));
                break;
            }
            assert!(Instant::now() < deadline);
            thread::sleep(Duration::from_millis(5));
        }
        drop(task);
        assert!(!binding.try_bind_start_ticks(start));
    }

    #[test]
    fn pending_native_lock_does_not_block_heartbeat_or_os_samples() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("locked.json");
        let shared = Arc::new(Shared::new());
        let (wake, receiver) = mpsc::sync_channel(1);
        let locked = shared.pending();
        let worker_shared = Arc::clone(&shared);
        let options = RustRedMonitorOptions {
            progress_snapshot: Some(path.clone()),
            interval: Duration::from_secs(60),
            ..Default::default()
        };
        let presenter = thread::spawn(move || worker(worker_shared, receiver, options));
        let deadline = Instant::now() + Duration::from_secs(4);
        let mut first = None;
        loop {
            if let Ok(bytes) = std::fs::read(&path) {
                let document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
                let time = document["monitor"]["published_unix_seconds"]
                    .as_f64()
                    .unwrap();
                if let Some(first) = first {
                    if time - first >= 0.9 {
                        assert!(document["monitor"]["event_age_seconds"].is_null());
                        #[cfg(target_os = "linux")]
                        assert!(document["monitor"]["resources"]["rss_bytes"].is_u64());
                        break;
                    }
                } else {
                    first = Some(time);
                }
            }
            assert!(
                Instant::now() < deadline,
                "locked producer starved independent heartbeat"
            );
            thread::sleep(Duration::from_millis(10));
        }
        drop(locked);
        shared.stopping.store(true, Ordering::Release);
        wake.try_send(()).unwrap();
        presenter.join().unwrap();
    }

    #[test]
    fn caller_counts_never_refresh_native_or_phase_event_clocks() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("caller.json");
        let options = RustRedMonitorOptions {
            progress_snapshot: Some(path.clone()),
            interval: Duration::from_secs(60),
            ..Default::default()
        };
        MonitorContext::run(&options, |observer, progress| {
            MonitorContext::native_phase(observer, "retained_guard_materialization", None);
            let mut progress =
                progress
                    .unwrap()
                    .phase("retained_guard_materialization", 7, "guards processed");
            thread::sleep(Duration::from_millis(1100));
            progress.completed(7);
            let deadline = Instant::now() + Duration::from_secs(3);
            loop {
                if let Ok(bytes) = std::fs::read(&path) {
                    let document: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
                    if document["monitor"]["caller_work"]["completed"] == 7 {
                        assert_eq!(document["monitor"]["caller_work"]["total"], 7);
                        assert!(document["monitor"]["event_age_seconds"].as_f64().unwrap() >= 1.0);
                        assert!(
                            document["monitor"]["phase_elapsed_seconds"]
                                .as_f64()
                                .unwrap()
                                >= 1.0
                        );
                        assert!(document["monitor"]["last_cycle"].is_null());
                        break;
                    }
                }
                assert!(
                    Instant::now() < deadline,
                    "caller-loop counter was not published"
                );
                thread::sleep(Duration::from_millis(10));
            }
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn coefficient_progress_samples_existing_partial_atom_headers() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("partial-atom.json");
        let options = RustRedMonitorOptions {
            progress_snapshot: Some(path.clone()),
            ..Default::default()
        };
        let atom = crate::utils::vakint_macros::vk_parse!("partial_header_x+2").unwrap();
        MonitorContext::run(&options, |mut observer, owner| {
            MonitorContext::native_phase(
                observer.as_deref_mut(),
                "retained_coefficient_materialization",
                None,
            );
            let mut phase = owner.unwrap().phase(
                "retained_coefficient_materialization",
                2,
                "master products materialized",
            );
            phase.completed_expression(2, atom.as_view(), observer);
            Ok(())
        })
        .unwrap();
        let document: serde_json::Value =
            serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
        assert_eq!(
            document["monitor"]["caller_expression"]["encoded_bytes"],
            atom.as_view().get_byte_size()
        );
        assert_eq!(
            document["monitor"]["caller_expression"]["stored_summands"],
            atom.as_view().nterms()
        );
        assert_eq!(document["monitor"]["caller_work"]["completed"], 2);
        assert_eq!(
            document["monitor"]["caller_work"]["unit"],
            "master products materialized"
        );
        assert_eq!(document["monitor"]["native_work_active"], false);
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn process_cpu_parser_respects_comm_and_checked_counters() {
        let mut fields = vec!["0"; 20];
        fields[0] = "R";
        fields[11] = "123";
        fields[12] = "7";
        fields[19] = "901";
        let stat = format!("42 (a name ) with spaces) {}", fields.join(" "));
        assert_eq!(ResourceSampler::cpu_ticks(&stat), Some((901, 130)));
        for state in ["Z", "X"] {
            fields[0] = state;
            assert!(
                ResourceSampler::cpu_ticks(&format!("42 (fixture) {}", fields.join(" "))).is_none()
            );
        }
        fields[0] = "R";
        fields[12] = "18446744073709551615";
        assert!(
            ResourceSampler::cpu_ticks(&format!("42 (fixture) {}", fields.join(" "))).is_none()
        );
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn pid_start_mismatch_or_exit_preserves_only_fresh_host_memory() {
        let pid = std::process::id();
        let start = ResourceSampler::current_start_ticks(pid).unwrap();
        let mut sampler = ResourceSampler::new(pid);
        let valid = sampler.sample();
        assert!(valid.process_identity_verified && valid.rss_bytes.is_some());
        sampler.bind_start_ticks(start + 1);
        for _ in 0..2 {
            let stale = sampler.sample();
            assert!(
                !stale.process_identity_verified
                    && stale.rss_bytes.is_none()
                    && stale.cpu_seconds.is_none()
            );
            assert!(stale.mem_available_bytes.is_some());
            assert_eq!(sampler.bound_start_ticks(), Some(start + 1));
        }
        let mut missing = ResourceSampler::new(u32::MAX);
        missing.bind_start_ticks(start);
        let exited = missing.sample();
        assert!(!exited.process_identity_verified && exited.rss_bytes.is_none());
        assert!(exited.mem_available_bytes.is_some());
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn exited_unreaped_child_is_not_a_live_resource_target() {
        let mut child = std::process::Command::new(std::env::current_exe().unwrap())
            .arg("--help")
            .stdout(std::process::Stdio::null())
            .stderr(std::process::Stdio::null())
            .spawn()
            .unwrap();
        let deadline = Instant::now() + Duration::from_secs(3);
        let start = loop {
            let stat = std::fs::read_to_string(format!("/proc/{}/stat", child.id())).unwrap();
            let (_, fields) = stat.rsplit_once(')').unwrap();
            let fields = fields.split_whitespace().collect::<Vec<_>>();
            if fields[0] == "Z" {
                break fields[19].parse::<u64>().unwrap();
            }
            assert!(
                Instant::now() < deadline,
                "owned help-only child did not exit"
            );
            thread::sleep(Duration::from_millis(5));
        };
        let mut sampler = ResourceSampler::new(child.id());
        sampler.bind_start_ticks(start);
        let sample = sampler.sample();
        assert!(
            !sample.process_identity_verified
                && sample.rss_bytes.is_none()
                && sample.cpu_seconds.is_none()
        );
        assert!(sample.mem_available_bytes.is_some());
        assert!(child.wait().unwrap().success());
    }

    #[cfg(all(feature = "progress-tui", unix, not(target_arch = "wasm32")))]
    #[test]
    #[ignore = "requires a fresh controlling PTY and the >35-second responsiveness controller"]
    fn real_pty_silent_or_blocked_publisher_keeps_controls_live() {
        use std::io::Write;
        let scenario = std::env::var("VAKINT_MONITOR_PTY_SCENARIO").unwrap();
        assert!(matches!(
            scenario.as_str(),
            "embedded-silence" | "blocked-publisher"
        ));
        assert!(!crossterm::terminal::is_raw_mode_enabled().unwrap());
        let shared = Arc::new(Shared::new());
        let (wake, receiver) = mpsc::sync_channel(1);
        let handle = MonitorHandle {
            shared: Arc::clone(&shared),
            wake,
            interval: Duration::from_secs(60),
        };
        let options = RustRedMonitorOptions {
            display: RustRedMonitorDisplay::Tui,
            progress_snapshot: if scenario == "embedded-silence" {
                Some(
                    std::env::var_os("VAKINT_MONITOR_PTY_SNAPSHOT")
                        .unwrap()
                        .into(),
                )
            } else {
                None
            },
            interval: Duration::from_secs(60),
            ..Default::default()
        };
        let (release, resume) = mpsc::channel();
        let blocked = scenario == "blocked-publisher";
        let worker_shared = Arc::clone(&shared);
        let presenter = thread::spawn(move || {
            worker_with_publisher(
                worker_shared,
                receiver,
                options,
                move |options, stderr, owner| {
                    if !blocked {
                        return super::super::publication::SnapshotPublisher::new(
                            options, stderr, owner,
                        );
                    }
                    let mut resume = Some(resume);
                    super::super::publication::SnapshotPublisher::spawn(
                        move |_document, _active| {
                            if let Some(resume) = resume.take() {
                                println!("PTY_SINK_BLOCKED:blocked-publisher");
                                std::io::stdout().flush().unwrap();
                                resume.recv().unwrap();
                                println!("PTY_SINK_RELEASED:blocked-publisher");
                                std::io::stdout().flush().unwrap();
                            }
                            Ok(())
                        },
                    )
                },
            )
        });
        let mut context = MonitorContext {
            handle: Some(handle.clone()),
            worker: Some(presenter),
        };
        let mut callback = |envelope: &Envelope<'_>| handle.observe(envelope);
        let mut observer = Observer::new(Default::default(), &mut callback);
        MonitorContext::native_phase(Some(&mut observer), "synthetic_opaque_call", None);
        let entered = Instant::now();
        while !crossterm::terminal::is_raw_mode_enabled().unwrap() {
            assert!(entered.elapsed() < Duration::from_secs(3));
            thread::sleep(Duration::from_millis(10));
        }
        println!("PTY_READY:{scenario}");
        std::io::stdout().flush().unwrap();
        let started = Instant::now();
        while crossterm::terminal::is_raw_mode_enabled().unwrap() {
            assert!(
                started.elapsed() < Duration::from_secs(48),
                "controller did not detach"
            );
            thread::sleep(Duration::from_millis(10));
        }
        assert!(
            started.elapsed() >= Duration::from_secs(35),
            "producer did not stay silent for >35s"
        );
        println!("PTY_DETACHED:{scenario}");
        std::io::stdout().flush().unwrap();
        let mut line = String::new();
        std::io::stdin().read_line(&mut line).unwrap();
        assert_eq!(line.trim(), "continue");
        let _ = release.send(());
        MonitorContext::native_phase(Some(&mut observer), "synthetic_opaque_call_finished", None);
        context.finish();
        assert!(!crossterm::terminal::is_raw_mode_enabled().unwrap());
        println!("PTY_DONE:{scenario}");
        std::io::stdout().flush().unwrap();
    }

    /// Raw mode turns Ctrl-C into a key. The controller checks that the
    /// display restores the terminal (termios, alternate screen, cursor) and
    /// that SIGINT then ends this process, as the terminal itself would.
    #[cfg(all(feature = "progress-tui", unix, not(target_arch = "wasm32")))]
    #[test]
    #[ignore = "requires a fresh controlling PTY whose controller sends Ctrl-C"]
    fn real_pty_ctrl_c_restores_the_terminal_then_interrupts() {
        use std::io::Write;
        assert_eq!(
            std::env::var("VAKINT_MONITOR_PTY_SCENARIO").as_deref(),
            Ok("tui-interrupt")
        );
        assert!(!crossterm::terminal::is_raw_mode_enabled().unwrap());
        let shared = Arc::new(Shared::new());
        let (wake, receiver) = mpsc::sync_channel(1);
        let handle = MonitorHandle {
            shared: Arc::clone(&shared),
            wake,
            interval: Duration::from_secs(60),
        };
        let options = RustRedMonitorOptions {
            display: RustRedMonitorDisplay::Tui,
            interval: Duration::from_secs(60),
            ..Default::default()
        };
        let worker_shared = Arc::clone(&shared);
        let presenter = thread::spawn(move || {
            worker_with_publisher(
                worker_shared,
                receiver,
                options,
                super::super::publication::SnapshotPublisher::new,
            )
        });
        let mut context = MonitorContext {
            handle: Some(handle.clone()),
            worker: Some(presenter),
        };
        let mut callback = |envelope: &Envelope<'_>| handle.observe(envelope);
        let mut observer = Observer::new(Default::default(), &mut callback);
        MonitorContext::native_phase(Some(&mut observer), "synthetic_interrupted_call", None);
        let entered = Instant::now();
        while !crossterm::terminal::is_raw_mode_enabled().unwrap() {
            assert!(entered.elapsed() < Duration::from_secs(3));
            thread::sleep(Duration::from_millis(10));
        }
        println!("PTY_READY:tui-interrupt");
        std::io::stdout().flush().unwrap();
        let started = Instant::now();
        while crossterm::terminal::is_raw_mode_enabled().unwrap() {
            assert!(
                started.elapsed() < Duration::from_secs(10),
                "controller sent no Ctrl-C"
            );
            thread::sleep(Duration::from_millis(10));
        }
        // The terminal is restored; SIGINT ends the process before this wait.
        thread::sleep(Duration::from_secs(2));
        println!("PTY_NOT_INTERRUPTED:tui-interrupt");
        std::io::stdout().flush().unwrap();
        context.finish();
        panic!("Ctrl-C restored the terminal but no SIGINT arrived");
    }

    #[cfg(all(feature = "progress-tui", target_os = "linux"))]
    #[test]
    #[ignore = "requires the actual >35-second job-scope PTY controller"]
    fn real_pty_job_scope_covers_preparation_and_post_api_silence() {
        use std::io::Write;
        let scenario = std::env::var("VAKINT_MONITOR_PTY_SCENARIO").unwrap();
        assert!(matches!(
            scenario.as_str(),
            "job-preparation" | "job-output"
        ));
        let descriptor = std::env::var("VAKINT_MONITOR_PTY_CONTROL_FD")
            .unwrap()
            .parse::<u32>()
            .unwrap();
        let mut signals = std::fs::OpenOptions::new()
            .write(true)
            .open(format!("/proc/self/fd/{descriptor}"))
            .unwrap();
        let path =
            std::path::PathBuf::from(std::env::var_os("VAKINT_MONITOR_PTY_SNAPSHOT").unwrap());
        let options = RustRedMonitorOptions {
            display: RustRedMonitorDisplay::Tui,
            progress_snapshot: Some(path.clone()),
            interval: Duration::from_secs(60),
            ..Default::default()
        };
        let result = RustRedMonitorScope::run(&options, |scope| {
            if scenario == "job-output" {
                assert_eq!(
                    scope.evaluate(|observer, _| {
                        MonitorContext::native_phase(observer, "retained_output", None);
                        Ok(17)
                    })?,
                    17
                );
                scope.phase("result_expression_serialization");
            } else {
                scope.phase("prepared_input_loading");
            }
            let entered = Instant::now();
            while !crossterm::terminal::is_raw_mode_enabled().unwrap() {
                assert!(entered.elapsed() < Duration::from_secs(3));
                thread::sleep(Duration::from_millis(10));
            }
            writeln!(signals, "PTY_READY:{scenario}").unwrap();
            signals.flush().unwrap();
            let silent = Instant::now();
            while crossterm::terminal::is_raw_mode_enabled().unwrap() {
                assert!(silent.elapsed() < Duration::from_secs(48));
                thread::sleep(Duration::from_millis(10));
            }
            assert!(silent.elapsed() >= Duration::from_secs(35));
            writeln!(signals, "PTY_DETACHED:{scenario}").unwrap();
            signals.flush().unwrap();
            let mut line = String::new();
            io::stdin().read_line(&mut line).unwrap();
            assert_eq!(line.trim(), "continue");
            if scenario == "job-preparation" {
                assert_eq!(scope.evaluate(|_, _| Ok(17))?, 17);
            }
            scope.phase("running_cache_close");
            scope.phase("final_durable_report");
            std::fs::write(path.parent().unwrap().join("completed-job.json"), b"17\n").unwrap();
            Ok::<_, VakintError>(17)
        })
        .unwrap();
        assert_eq!(result, 17);
        assert!(!crossterm::terminal::is_raw_mode_enabled().unwrap());
        writeln!(signals, "PTY_DONE:{scenario}").unwrap();
        signals.flush().unwrap();
    }

    #[cfg(unix)]
    #[test]
    #[ignore = "requires the synthetic controller's full undrained stderr pipe"]
    fn blocked_stderr_and_enabled_logger_do_not_block_scientific_completion() {
        use std::io::Write;
        use std::sync::atomic::AtomicUsize;

        struct StderrLogger;
        static LOG_CALLS: AtomicUsize = AtomicUsize::new(0);
        static LOGGER: StderrLogger = StderrLogger;
        impl log::Log for StderrLogger {
            fn enabled(&self, metadata: &log::Metadata<'_>) -> bool {
                metadata.level() <= log::Level::Warn
            }
            fn log(&self, record: &log::Record<'_>) {
                if self.enabled(record.metadata()) {
                    LOG_CALLS.fetch_add(1, Ordering::Relaxed);
                    writeln!(io::stderr(), "{}", record.args()).unwrap();
                }
            }
            fn flush(&self) {}
        }
        log::set_logger(&LOGGER).unwrap();
        log::set_max_level(log::LevelFilter::Warn);
        assert!(log::log_enabled!(log::Level::Warn));

        let shared = Arc::new(Shared::new());
        let (wake, receiver) = mpsc::sync_channel(1);
        let handle = MonitorHandle {
            shared: Arc::clone(&shared),
            wake,
            interval: Duration::from_secs(60),
        };
        let options = RustRedMonitorOptions {
            display: RustRedMonitorDisplay::Json,
            interval: Duration::from_secs(60),
            ..Default::default()
        };
        let (entered, ready) = mpsc::channel();
        let worker_shared = Arc::clone(&shared);
        let presenter = thread::spawn(move || {
            worker_with_publisher(
                worker_shared,
                receiver,
                options,
                move |_options, stderr_json, _owner| {
                    assert!(stderr_json);
                    let mut entered = Some(entered);
                    super::super::publication::SnapshotPublisher::spawn(move |document, _active| {
                        let stderr = io::stderr();
                        let mut locked = stderr.lock();
                        if let Some(entered) = entered.take() {
                            entered.send(()).unwrap();
                        }
                        // The controller filled this actual pipe before
                        // launching us and cannot drain it until completion.
                        let mut stream = super::super::SnapshotWriter::new(&mut locked);
                        stream.write(document)
                    })
                },
            )
        });
        let mut context = MonitorContext {
            handle: Some(handle.clone()),
            worker: Some(presenter),
        };
        let mut callback = |envelope: &Envelope<'_>| handle.observe(envelope);
        let mut observer = Observer::new(Default::default(), &mut callback);
        MonitorContext::native_phase(Some(&mut observer), "synthetic_stderr_call", None);
        ready.recv_timeout(Duration::from_secs(2)).unwrap();
        println!("STDERR_WRITER_LOCKED");
        io::stdout().flush().unwrap();
        // The only scientific operation in this synthetic control is exact.
        let scientific_result = 17;
        let started = Instant::now();
        context.finish();
        assert!(started.elapsed() < Duration::from_secs(1));
        assert_eq!(scientific_result, 17);
        assert_eq!(LOG_CALLS.load(Ordering::Relaxed), 0);
        assert!(
            handle
                .shared
                .pending()
                .fault
                .as_deref()
                .is_some_and(|fault| fault.contains("did not drain"))
        );
        println!("STDERR_SCIENTIFIC_COMPLETE:17");
        io::stdout().flush().unwrap();
        let mut line = String::new();
        io::stdin().read_line(&mut line).unwrap();
        assert_eq!(line.trim(), "continue");
        // Delivery succeeds once the controller drains the pipe, proving that
        // the enabled logger really uses the blocked stderr sink.
        log::warn!("STDERR_LOGGER_CONFIRMED_AFTER_DRAIN");
        assert_eq!(LOG_CALLS.load(Ordering::Relaxed), 1);
        println!("STDERR_DONE");
        io::stdout().flush().unwrap();
    }
}
