use super::requests::RequestCore;
use super::{PyGenerationProgress, PyParticle, PyRun, error};
use crate::progress::MarimoProgress;
use feynkit_generator::{
    CancellationToken, ExternalLabel, GenerationControl, GenerationError, GenerationProgress,
    Request, Run, Stage,
};
use feynkit_model::{Model, ParticleId};
#[cfg(not(target_arch = "wasm32"))]
use linnet::half_edge::generate::batch::Hook;
use linnet::half_edge::generate::batch::{Reply, Request as BatchRequest};
use linnet_py::{CancelCheck, GenerationCallbacks};
use pyo3::exceptions::{PyRuntimeError, PyTypeError};
use pyo3::prelude::Py;
use pyo3::prelude::PyAny;
use pyo3::prelude::PyAnyMethods;
use pyo3::prelude::PyResult;
use pyo3::prelude::Python;
use pyo3::types::PyTuple;
use std::mem;
use std::ops::ControlFlow;
use std::panic;
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};
use std::sync::mpsc::{self, RecvTimeoutError, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};

/// Python callbacks receive at most one snapshot per stage in each interval.
const PROGRESS_INTERVAL: Duration = Duration::from_millis(150);

/// Notebook status displays flush at most once per interval within the same phase
/// so mobile and browser spinners animate smoothly without constant DOM replacement.
const DISPLAY_INTERVAL: Duration = Duration::from_millis(250);

/// Browser kernels poll Python signals at least this often while checks arrive steadily.
#[cfg_attr(not(target_arch = "wasm32"), allow(dead_code))]
const SIGNAL_POLL_TARGET: Duration = Duration::from_millis(50);
/// Browser kernels skip at most `2^SIGNAL_POLL_MAX_SHIFT - 1` cancellation checks between polls.
#[cfg_attr(not(target_arch = "wasm32"), allow(dead_code))]
const SIGNAL_POLL_MAX_SHIFT: u32 = 8;
/// Browser kernels skip at most `2^PROGRESS_POLL_MAX_SHIFT - 1` coalescing progress reports
/// between clock reads.
#[cfg_attr(not(target_arch = "wasm32"), allow(dead_code))]
const PROGRESS_POLL_MAX_SHIFT: u32 = 6;

/// Samples a hot single-threaded callback once every `2^shift` calls. Browser kernels have no
/// caller thread, so each Python signal poll or clock read is a JavaScript round trip made from
/// inside the native loop. The stride doubles while samples are closer than a quarter of
/// `target`, up to `2^max_shift`, and falls back to every call after a gap of `target` or on
/// [`Self::reset`] at stage boundaries. Within a single stage that suddenly slows down, at most
/// `2^max_shift - 1` calls elapse before the next sample resets the stride back to 1.
#[cfg_attr(not(target_arch = "wasm32"), allow(dead_code))]
struct PollStride {
    ticks: AtomicU32,
    shift: AtomicU32,
    max_shift: u32,
    target: Duration,
    sampled: Mutex<Option<Instant>>,
}

#[cfg_attr(not(target_arch = "wasm32"), allow(dead_code))]
impl PollStride {
    fn new(max_shift: u32, target: Duration) -> Self {
        assert!(max_shift < u32::BITS);
        Self {
            ticks: AtomicU32::new(0),
            shift: AtomicU32::new(0),
            max_shift,
            target,
            sampled: Mutex::new(None),
        }
    }

    /// Counts one call and reports whether it should sample. The first call always samples.
    fn tick(&self) -> bool {
        let mask = (1u32 << self.shift.load(Ordering::Relaxed)) - 1;
        self.ticks.fetch_add(1, Ordering::Relaxed) & mask == 0
    }

    /// Reports whether a call samples: forced calls always do and leave the count unchanged.
    fn due(&self, force: bool) -> bool {
        force || self.tick()
    }

    /// Adapts the stride to the time since the previous sample.
    fn sampled(&self, now: Instant) {
        let Some(previous) = self.sampled.lock().unwrap().replace(now) else {
            return;
        };
        let elapsed = now.saturating_duration_since(previous);
        let shift = self.shift.load(Ordering::Relaxed);
        let shift = if elapsed >= self.target {
            0
        } else if elapsed < self.target / 4 {
            (shift + 1).min(self.max_shift)
        } else {
            shift
        };
        self.shift.store(shift, Ordering::Relaxed);
    }

    /// Resets the stride back to every call at stage boundaries so entering a slower stage
    /// never inherits a large stride from an earlier dense stage.
    fn reset(&self) {
        self.shift.store(0, Ordering::Relaxed);
        self.ticks.store(0, Ordering::Relaxed);
        *self.sampled.lock().unwrap() = None;
    }

    #[cfg(test)]
    fn stride(&self) -> u32 {
        1 << self.shift.load(Ordering::Relaxed)
    }
}

/// Native snapshots awaiting Python, ordered by the first occurrence of each stage since delivery.
/// Streaming generation can switch stage after every diagram, so consecutive-only coalescing
/// would still deliver every switch.
#[derive(Default)]
struct PendingProgress {
    snapshots: Vec<GenerationProgress>,
    delivered: Option<Instant>,
}

impl PendingProgress {
    fn record(&mut self, snapshot: GenerationProgress) {
        match self
            .snapshots
            .iter_mut()
            .find(|p| p.stage == snapshot.stage)
        {
            Some(pending) => *pending = snapshot,
            None => self.snapshots.push(snapshot),
        }
    }

    fn take(&mut self, force: bool, now: Instant) -> Vec<GenerationProgress> {
        let throttled = self
            .delivered
            .is_some_and(|last| now.duration_since(last) < PROGRESS_INTERVAL);
        if self.snapshots.is_empty() || (throttled && !force) {
            return Vec::new();
        }
        self.delivered = Some(now);
        mem::take(&mut self.snapshots)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum DisplayPhase {
    Discovery,
    Stage(Stage),
}

/// Coalesced notebook display state so interleaved streaming generation stages
/// (`Skeletons`, `Dressing`, `Prepare`) render under one steady title and one
/// combined subtitle per tick instead of thrashing three titles back to back.
struct DisplayState {
    initial_title: String,
    skeletons: Option<String>,
    dressings: Option<String>,
    prepared: Option<String>,
    zero_numerator_count: Option<String>,
    last_phase: Option<DisplayPhase>,
    last_flush: Option<Instant>,
}

impl DisplayState {
    fn new(initial_title: &str) -> Self {
        Self {
            initial_title: initial_title.to_owned(),
            skeletons: None,
            dressings: None,
            prepared: None,
            zero_numerator_count: None,
            last_phase: None,
            last_flush: None,
        }
    }

    fn record_discovery(&mut self, inner: &GenerationProgress) {
        match inner.stage {
            Stage::Skeletons => self.skeletons = Some(inner.completed.to_string()),
            Stage::Dressing => self.dressings = Some(inner.completed.to_string()),
            Stage::Prepare => self.prepared = Some(inner.completed.to_string()),
            _ => {}
        }
        if inner.zero_numerator_count.bits() > 0 {
            self.zero_numerator_count = Some(inner.zero_numerator_count.to_string());
        }
    }

    fn discovery_subtitle(&self, elapsed_secs: f64) -> String {
        let mut parts = Vec::with_capacity(5);
        if let Some(skeletons) = &self.skeletons {
            parts.push(format!("{skeletons} skeletons"));
        }
        if let Some(dressings) = &self.dressings {
            parts.push(format!("{dressings} dressings"));
        }
        if let Some(prepared) = &self.prepared
            && self.dressings.as_deref() != Some(prepared.as_str())
        {
            parts.push(format!("{prepared} prepared"));
        }
        if let Some(zeros) = &self.zero_numerator_count {
            parts.push(format!("{zeros} zero graphs filtered"));
        }
        parts.push(format!("{elapsed_secs:.1}s elapsed"));
        parts.join(" · ")
    }

    fn should_flush(&self, phase: DisplayPhase, force: bool, now: Instant) -> bool {
        force
            || self.last_phase != Some(phase)
            || self
                .last_flush
                .is_none_or(|last| now.saturating_duration_since(last) >= DISPLAY_INTERVAL)
    }

    fn mark_flushed(&mut self, phase: DisplayPhase, now: Instant) {
        self.last_phase = Some(phase);
        self.last_flush = Some(now);
    }
}

/// One execution's caller-thread delivery state. The native worker only records snapshots
/// in `pending`; this method remains the sole path that invokes Python progress callbacks.
struct ProgressDelivery {
    pending: Arc<Mutex<PendingProgress>>,
    display: Option<Arc<Mutex<MarimoProgress>>>,
    display_state: Mutex<DisplayState>,
    progress: Option<Py<PyAny>>,
    progress_token: CancellationToken,
    started: Instant,
    callback_cancelled: AtomicBool,
}

fn is_discovery_stage(stage: Stage) -> bool {
    matches!(stage, Stage::Skeletons | Stage::Dressing | Stage::Prepare)
}

impl ProgressDelivery {
    fn deliver(&self, force: bool) -> PyResult<()> {
        self.deliver_at(force, Instant::now())
    }

    fn flush_sequential_stage(
        &self,
        py: Python<'_>,
        display: &Arc<Mutex<MarimoProgress>>,
        state: &mut DisplayState,
        inner: &GenerationProgress,
        force: bool,
        now: Instant,
    ) -> PyResult<()> {
        let phase = DisplayPhase::Stage(inner.stage);
        let is_done = inner.stage == Stage::Done;
        if !state.should_flush(phase, force || is_done, now) {
            return Ok(());
        }
        let title = match inner.stage {
            Stage::Skeletons => "Enumerating skeletons",
            Stage::Dressing => "Assigning interactions",
            Stage::Prepare => "Preparing physical diagrams",
            Stage::Routing => "Routing signed geometry",
            Stage::Numerators => "Constructing numerators",
            Stage::Selection => "Selecting diagrams",
            Stage::ZeroColor => "Filtering zero-color diagrams",
            Stage::GroupingPreparation => "Preparing numerators for grouping",
            Stage::GroupingSamples => "Sampling numerators for grouping",
            Stage::GroupingComparison => "Comparing numerators",
            Stage::Grouping => "Finalizing diagram groups",
            Stage::Done if self.progress_token.is_cancelled() => "Diagram generation cancelled",
            Stage::Done => "Diagram generation complete",
        };
        let counts = match (inner.stage, &inner.total) {
            (Stage::Done, _) => format!("{} diagrams retained", inner.completed),
            (_, Some(total)) => format!("{} / {total} processed", inner.completed),
            (_, None) => format!("{} processed", inner.completed),
        };
        let counts = if inner.zero_numerator_count.bits() > 0 {
            format!(
                "{counts} · {} zero graphs filtered",
                inner.zero_numerator_count
            )
        } else {
            counts
        };
        let subtitle = format!(
            "{counts} · {:.1}s elapsed",
            now.saturating_duration_since(self.started).as_secs_f64()
        );
        let (completed, total) = match (
            usize::try_from(&inner.completed).ok(),
            inner
                .total
                .as_ref()
                .and_then(|value| usize::try_from(value).ok()),
        ) {
            (Some(completed), Some(total)) if total > 0 => (completed, Some(total)),
            _ => (0, None),
        };
        let mut indicator = display.lock().unwrap();
        if is_done {
            indicator.update_active(py, title, &subtitle, completed)?;
        } else {
            indicator.update(py, title, &subtitle, completed, total)?;
        }
        state.mark_flushed(phase, now);
        Ok(())
    }

    fn deliver_at(&self, force: bool, now: Instant) -> PyResult<()> {
        let updates = self.pending.lock().unwrap().take(force, now);
        if !updates.is_empty() {
            Python::attach(|py| -> PyResult<()> {
                let mut saw_discovery = false;
                let mut sequential = Vec::new();
                for inner in updates {
                    if self.callback_cancelled.load(Ordering::Relaxed) && inner.stage != Stage::Done
                    {
                        continue;
                    }
                    if self.display.is_some() {
                        if is_discovery_stage(inner.stage) {
                            self.display_state.lock().unwrap().record_discovery(&inner);
                            saw_discovery = true;
                        } else {
                            sequential.push(inner.clone());
                        }
                    }
                    if let Some(callback) = &self.progress {
                        let reply = callback.call1(py, (PyGenerationProgress { inner },))?;
                        if !reply.is_none(py)
                            && !reply.extract::<bool>(py).map_err(|_| {
                                PyTypeError::new_err("progress must return None or bool")
                            })?
                        {
                            self.callback_cancelled.store(true, Ordering::Relaxed);
                            self.progress_token.cancel();
                            // A callback False suppresses later work batches, but not Done.
                        }
                    }
                }
                if let Some(display) = &self.display {
                    let mut state = self.display_state.lock().unwrap();
                    if saw_discovery && state.should_flush(DisplayPhase::Discovery, force, now) {
                        let subtitle = state.discovery_subtitle(
                            now.saturating_duration_since(self.started).as_secs_f64(),
                        );
                        display.lock().unwrap().update(
                            py,
                            &state.initial_title,
                            &subtitle,
                            0,
                            None,
                        )?;
                        state.mark_flushed(DisplayPhase::Discovery, now);
                    }
                    for inner in &sequential {
                        self.flush_sequential_stage(py, display, &mut state, inner, force, now)?;
                    }
                }
                Ok(())
            })?;
        }
        Ok(())
    }
}

/// Run generation with callbacks and signals on the calling Python thread.
pub(super) fn execute<T: Send>(
    py: Python<'_>,
    model: Arc<Model>,
    hooks: Option<&RequestCore>,
    controls: Option<&PyRun>,
    initial_title: Option<&str>,
    work: impl FnOnce(Option<Request>, Run) -> Result<T, GenerationError> + Send,
) -> PyResult<T> {
    let mut request = hooks.map(|v| v.inner.clone());
    #[cfg(not(target_arch = "wasm32"))]
    let thread_safe = controls.is_some_and(|v| v.thread_safe);
    #[cfg(not(target_arch = "wasm32"))]
    let worker_hooks = hooks.map(|v| v.worker_hooks).unwrap_or_default();
    let mut run = controls.map_or_else(Run::default, |v| v.inner.clone());
    if hooks.is_some_and(|v| v.check_heredity) {
        run = run.check_heredity(true);
    }
    let progress = controls.and_then(|v| v.progress.as_ref().map(|p| p.clone_ref(py)));
    let prune_skeletons = hooks.and_then(|v| v.prune_skeletons.as_ref().map(|p| p.clone_ref(py)));
    let prune_dressings = hooks.and_then(|v| v.prune_dressings.as_ref().map(|p| p.clone_ref(py)));
    let select = hooks.and_then(|v| v.select.as_ref().map(|p| p.clone_ref(py)));
    py.check_signals()?;
    let automatic = if controls.is_none() {
        initial_title.is_some()
    } else {
        initial_title.is_some()
            && progress.as_ref().is_some_and(|value| {
                value
                    .bind(py)
                    .extract::<String>()
                    .is_ok_and(|s| s == "auto")
            })
    };
    let progress = if progress.as_ref().is_some_and(|value| {
        value
            .bind(py)
            .extract::<String>()
            .is_ok_and(|s| s == "auto")
    }) {
        None
    } else {
        progress
    };
    if progress
        .as_ref()
        .is_some_and(|callback| !callback.bind(py).is_callable())
    {
        return Err(PyTypeError::new_err(
            "progress must be 'auto', callable, or None",
        ));
    }
    let callbacks = GenerationCallbacks::new(py, prune_skeletons, prune_dressings, select)?;
    let mask = callbacks.mask();
    let has_hooks = mask.skeletons || mask.dressings || mask.select;
    #[cfg(not(target_arch = "wasm32"))]
    let on_worker = move |hook| {
        thread_safe
            || match hook {
                Hook::Skeleton => worker_hooks.skeletons,
                Hook::Dressing => worker_hooks.dressings,
                Hook::Select => worker_hooks.select,
            }
    };
    #[cfg(not(target_arch = "wasm32"))]
    let has_worker_hooks = (mask.skeletons && on_worker(Hook::Skeleton))
        || (mask.dressings && on_worker(Hook::Dressing))
        || (mask.select && on_worker(Hook::Select));
    let cancelled = Arc::new(AtomicBool::new(false));
    let check = cancelled.clone();
    run = run.cancellation_check(move || check.load(Ordering::Relaxed));
    let display_title = initial_title.unwrap_or("Generating diagrams");
    let marimo_progress = if automatic {
        MarimoProgress::detect(py, display_title, "Starting")?
            .map(|display| Arc::new(Mutex::new(display)))
    } else {
        None
    };
    let interruption = Arc::new(Mutex::new(None));
    let snapshots = Arc::new(Mutex::new(PendingProgress::default()));
    let has_progress = progress.is_some() || marimo_progress.is_some();
    let deliver_progress = Arc::new(ProgressDelivery {
        pending: snapshots.clone(),
        display: marimo_progress.clone(),
        display_state: Mutex::new(DisplayState::new(display_title)),
        progress,
        progress_token: run.cancellation().clone(),
        started: Instant::now(),
        callback_cancelled: AtomicBool::new(false),
    });
    #[cfg(not(target_arch = "wasm32"))]
    let (progress_notifications, progress_receiver) =
        mpsc::sync_channel::<SyncSender<GenerationControl>>(1);
    #[cfg(not(target_arch = "wasm32"))]
    let progress_cancellation = run.cancellation().clone();
    #[cfg(target_arch = "wasm32")]
    let signal_poll = Arc::new(PollStride::new(SIGNAL_POLL_MAX_SHIFT, SIGNAL_POLL_TARGET));
    if has_progress {
        #[cfg(target_arch = "wasm32")]
        let (deliver, error, boundary_cancelled, boundary_signal_poll) = (
            deliver_progress.clone(),
            interruption.clone(),
            Arc::clone(&cancelled),
            Arc::clone(&signal_poll),
        );
        // Every native report still records its snapshot, so delivered counts stay exact;
        // only the clock read and Python delivery of coalescing reports are sampled.
        #[cfg(target_arch = "wasm32")]
        let delivery_poll = PollStride::new(PROGRESS_POLL_MAX_SHIFT, PROGRESS_INTERVAL / 2);
        run = run.progress(move |snapshot| {
            // These owner boundaries must reach Python before native completion is
            // finalized or construction/selection starts. Other updates coalesce.
            let synchronize = snapshot.stage == Stage::Done
                || (matches!(
                    snapshot.stage,
                    Stage::Routing | Stage::Numerators | Stage::Selection
                ) && snapshot.completed.bits() == 0);
            snapshots.lock().unwrap().record(snapshot);
            #[cfg(not(target_arch = "wasm32"))]
            if synchronize {
                let (reply, response) = mpsc::sync_channel(1);
                if progress_notifications.send(reply).is_err() {
                    return GenerationControl::Cancel;
                }
                return response.recv().unwrap_or(GenerationControl::Cancel);
            }
            #[cfg(target_arch = "wasm32")]
            if synchronize {
                delivery_poll.reset();
                boundary_signal_poll.reset();
                if error.lock().unwrap().is_none() {
                    if let Err(exception) = Python::attach(|py| py.check_signals()) {
                        *error.lock().unwrap() = Some(exception);
                        boundary_cancelled.store(true, Ordering::Relaxed);
                        return GenerationControl::Cancel;
                    }
                    let now = Instant::now();
                    delivery_poll.sampled(now);
                    if let Err(exception) = deliver.deliver_at(true, now) {
                        *error.lock().unwrap() = Some(exception);
                        return GenerationControl::Cancel;
                    }
                }
            } else if delivery_poll.due(false) && error.lock().unwrap().is_none() {
                let now = Instant::now();
                delivery_poll.sampled(now);
                let result = deliver.deliver_at(false, now);
                if let Err(exception) = result {
                    *error.lock().unwrap() = Some(exception);
                    return GenerationControl::Cancel;
                }
            }
            GenerationControl::Continue
        });
    }
    // The key table belongs to one compiled plan. Processes with alternative external
    // states may use several plans, so refresh it only when their sorted keys differ.
    let keys = Mutex::new(
        None::<(
            Vec<ParticleId>,
            Vec<ExternalLabel>,
            Py<PyTuple>,
            Py<PyTuple>,
        )>,
    );
    let callback_model = Arc::clone(&model);
    let token = run.cancellation().clone();
    let callback_flag = Arc::clone(&cancelled);
    let callback_cancelled: CancelCheck =
        Arc::new(move || token.is_cancelled() || callback_flag.load(Ordering::Relaxed));
    let apply_batch =
        move |requests: Vec<BatchRequest<ParticleId, ExternalLabel>>| -> PyResult<Option<Vec<Reply>>> {
            Python::attach(|py| {
                let Some(first) = requests.first() else {
                    return Ok(Some(Vec::new()));
                };
                let mut keys = keys.lock().unwrap();
                if keys.as_ref().is_none_or(|(fields, labels, ..)| {
                    fields != first.fields() || labels != first.labels()
                }) {
                    let fields = first
                        .fields()
                        .iter()
                        .map(|&id| PyParticle::new(id, Arc::clone(&callback_model)));
                    let labels = first.labels().iter().map(|label| match *label {
                        ExternalLabel::Exact { state, index } => (state.as_str(), Some(index)),
                        ExternalLabel::WithinState(state) => (state.as_str(), None),
                        ExternalLabel::AcrossStates => ("crossed", None),
                    });
                    *keys = Some((
                        first.fields().to_vec(),
                        first.labels().to_vec(),
                        PyTuple::new(py, fields)?.unbind(),
                        PyTuple::new(py, labels)?.unbind(),
                    ));
                }
                let (_, _, fields, labels) = keys.as_ref().unwrap();
                callbacks.dispatch(
                    py,
                    requests.into_iter().map(BatchRequest::into_ranked).collect(),
                    fields.bind(py),
                    labels.bind(py),
                    &callback_cancelled,
                )
            })
        };
    #[cfg(not(target_arch = "wasm32"))]
    let result = {
        let (requests, receiver) = mpsc::sync_channel(1);
        if has_hooks {
            request = request.map(|request| {
                request.deferred_hooks(mask, move |batch| {
                    let (reply, response) = mpsc::sync_channel(1);
                    if requests.send((batch, reply)).is_err() {
                        return ControlFlow::Break(());
                    }
                    response.recv().unwrap_or(ControlFlow::Break(()))
                })
            });
        }
        let interruption = interruption.clone();
        let deliver_progress = deliver_progress.clone();
        py.detach(move || {
            thread::scope(|scope| {
                // At most one callback worker belongs to this execution. The native
                // Request retains only channel handles; no Python references escape in a set.
                type Work = (
                    Vec<BatchRequest<ParticleId, ExternalLabel>>,
                    SyncSender<PyResult<Option<Vec<Reply>>>>,
                );
                let (callback_requests, callback_receiver) = mpsc::sync_channel::<Work>(1);
                let callback_worker = has_worker_hooks.then(|| {
                    let apply_batch = &apply_batch;
                    scope.spawn(move || {
                        while let Ok((batch, reply)) = callback_receiver.recv() {
                            let _ = reply.send(apply_batch(batch));
                        }
                    })
                });
                let worker = scope.spawn(|| work(request, run));
                // Native workers finish their wave before the generation coordinator
                // sends a batch here. Only that coordinator awaits a combined reply.
                let service_caller = || {
                    let progress_reply = progress_receiver.try_recv().ok();
                    if interruption.lock().unwrap().is_none() {
                        let result = Python::attach(|py| {
                            let result = py
                                .check_signals()
                                .and_then(|()| deliver_progress.deliver(progress_reply.is_some()));
                            // Publish cancellation before releasing the GIL to the predicate
                            // worker, so it cannot start another callback after a signal.
                            if result.is_err() {
                                cancelled.store(true, Ordering::Relaxed);
                            }
                            result
                        });
                        if let Err(error) = result {
                            *interruption.lock().unwrap() = Some(error);
                        }
                    }
                    if let Some(reply) = progress_reply {
                        let control = if interruption.lock().unwrap().is_some()
                            || progress_cancellation.is_cancelled()
                        {
                            GenerationControl::Cancel
                        } else {
                            GenerationControl::Continue
                        };
                        let _ = reply.send(control);
                    }
                };
                while !worker.is_finished() {
                    service_caller();
                    if let Ok((batch, reply)) = receiver.recv_timeout(Duration::from_millis(25)) {
                        let response = if interruption.lock().unwrap().is_some() {
                            ControlFlow::Break(())
                        } else {
                            let applied = (|| -> PyResult<Option<Vec<Reply>>> {
                                // Preserve native order while keeping each unmarked hook on
                                // the caller. Both routes use the same scoped batch dispatcher.
                                let mut replies = Vec::with_capacity(batch.len());
                                let mut pending = batch.into_iter().peekable();
                                while let Some(first) = pending.next() {
                                    let use_worker = on_worker(first.hook());
                                    let mut batch = vec![first];
                                    while let Some(next) =
                                        pending.next_if(|next| on_worker(next.hook()) == use_worker)
                                    {
                                        batch.push(next);
                                    }
                                    let reply = if use_worker {
                                        let (done, response) = mpsc::sync_channel(1);
                                        if callback_requests.send((batch, done)).is_err() {
                                            Err(PyRuntimeError::new_err("callback worker stopped"))
                                        } else {
                                            loop {
                                                match response
                                                    .recv_timeout(Duration::from_millis(25))
                                                {
                                                    Ok(result) => break result,
                                                    Err(RecvTimeoutError::Timeout) => {
                                                        service_caller()
                                                    }
                                                    Err(RecvTimeoutError::Disconnected) => {
                                                        break Err(PyRuntimeError::new_err(
                                                            "callback worker stopped",
                                                        ));
                                                    }
                                                }
                                            }
                                        }
                                    } else {
                                        apply_batch(batch)
                                    }?;
                                    let Some(mut reply) = reply else {
                                        return Ok(None);
                                    };
                                    replies.append(&mut reply);
                                }
                                Ok(Some(replies))
                            })();
                            match applied {
                                Ok(Some(replies)) => ControlFlow::Continue(replies),
                                Ok(None) => ControlFlow::Break(()),
                                Err(error) => {
                                    interruption.lock().unwrap().get_or_insert(error);
                                    cancelled.store(true, Ordering::Relaxed);
                                    ControlFlow::Break(())
                                }
                            }
                        };
                        let _ = reply.send(response);
                    }
                }
                drop(callback_requests);
                if let Some(callback_worker) = callback_worker {
                    callback_worker
                        .join()
                        .unwrap_or_else(|panic| panic::resume_unwind(panic));
                }
                // Native heredity diagnostics panic; keep that failure inside this binding.
                worker.join()
            })
        })
    };
    #[cfg(target_arch = "wasm32")]
    let result = {
        // Browser kernels service the same joined batch directly on their calling thread.
        let signal_error = interruption.clone();
        let signal_cancelled = Arc::clone(&cancelled);
        // Generation checks cancellation millions of times; a stored cancellation answers
        // each check at once, and Python signals are polled on a sampled subset. Stage
        // boundaries reset the stride and poll signals immediately, and the caller polls
        // signals again once generation returns.
        let signal_poll = Arc::clone(&signal_poll);
        run = run.cancellation_check(move || {
            if signal_cancelled.load(Ordering::Relaxed) {
                return true;
            }
            if signal_poll.tick() && signal_error.lock().unwrap().is_none() {
                signal_poll.sampled(Instant::now());
                if let Err(error) = Python::attach(|py| py.check_signals()) {
                    *signal_error.lock().unwrap() = Some(error);
                    signal_cancelled.store(true, Ordering::Relaxed);
                }
            }
            signal_cancelled.load(Ordering::Relaxed)
        });
        if has_hooks {
            let error = interruption.clone();
            request = request.map(|request| {
                request.deferred_hooks(mask, move |batch| match apply_batch(batch) {
                    Ok(Some(replies)) => ControlFlow::Continue(replies),
                    Ok(None) => ControlFlow::Break(()),
                    Err(exception) => {
                        *error.lock().unwrap() = Some(exception);
                        cancelled.store(true, Ordering::Relaxed);
                        ControlFlow::Break(())
                    }
                })
            });
        }
        py.detach(|| panic::catch_unwind(panic::AssertUnwindSafe(|| work(request, run))))
    };
    let result = (|| {
        if let Some(error) = interruption.lock().unwrap().take() {
            return Err(error);
        }
        deliver_progress.deliver(true)?;
        py.check_signals()?;
        result
            .map_err(|panic| {
                let message = panic
                    .downcast_ref::<String>()
                    .map(String::as_str)
                    .or_else(|| panic.downcast_ref::<&str>().copied())
                    .unwrap_or("generation panicked");
                error::GenerationError::new_err(message.to_owned())
            })?
            .map_err(error::generation)
    })();
    if let Some(display) = marimo_progress {
        display
            .lock()
            .unwrap()
            .finish(py, result.as_ref().err(), "Diagram generation stopped")?;
    }
    result
}

#[cfg(test)]
mod tests {
    use std::ffi::CString;

    use super::*;
    use pyo3::prelude::PyDictMethods;
    use pyo3::types::{PyDict, PyModule};

    #[test]
    fn callback_cancellation_suppresses_a_later_drained_batch() {
        Python::initialize();
        Python::attach(|py| {
            let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
            crate::initialize_feynkit(&module).unwrap();
            let locals = PyDict::new(py);
            locals.set_item("fk", &module).unwrap();
            py.run(
                &CString::new(
                    r#"
import threading
caller = threading.get_ident()
seen = []
def progress(update):
    assert threading.get_ident() == caller
    seen.append((update.stage, update.completed))
    return False if update.stage == fk.diagram.Stage.Skeletons else None
"#,
                )
                .unwrap(),
                Some(&locals),
                Some(&locals),
            )
            .unwrap();
            let callback = locals.get_item("progress").unwrap().unwrap().unbind();
            let token = CancellationToken::new();
            let pending = Arc::new(Mutex::new(PendingProgress::default()));
            let delivery = ProgressDelivery {
                pending: Arc::clone(&pending),
                display: None,
                display_state: Mutex::new(DisplayState::new("Generating diagrams")),
                progress: Some(callback),
                progress_token: token.clone(),
                started: Instant::now(),
                callback_cancelled: AtomicBool::new(false),
            };
            let (ready_sender, ready_receiver) = mpsc::sync_channel(0);
            let (continue_sender, continue_receiver) = mpsc::sync_channel(0);
            let worker = thread::spawn(move || {
                let snapshot = |stage, completed: u8| GenerationProgress {
                    stage,
                    completed: completed.into(),
                    total: None,
                    zero_numerator_count: 0u8.into(),
                };
                pending
                    .lock()
                    .unwrap()
                    .record(snapshot(Stage::Skeletons, 1));
                ready_sender.send(()).unwrap();
                continue_receiver.recv().unwrap();
                let mut pending = pending.lock().unwrap();
                pending.record(snapshot(Stage::Dressing, 2));
                pending.record(snapshot(Stage::Prepare, 2));
                pending.record(snapshot(Stage::Done, 2));
                drop(pending);
                ready_sender.send(()).unwrap();
            });
            ready_receiver.recv().unwrap();
            delivery.deliver(false).unwrap();
            assert!(token.is_cancelled());
            continue_sender.send(()).unwrap();
            ready_receiver.recv().unwrap();
            delivery.deliver(true).unwrap();
            worker.join().unwrap();
            delivery.deliver(true).unwrap();
            py.run(
                &CString::new("assert seen == [(fk.diagram.Stage.Skeletons, 1), (fk.diagram.Stage.Done, 2)], seen")
                    .unwrap(),
                Some(&locals),
                Some(&locals),
            )
            .unwrap();
        });
    }

    #[test]
    fn alternating_stages_reach_python_once_per_stage_and_interval() {
        let snapshot = |stage, completed: u32| GenerationProgress {
            stage,
            completed: completed.into(),
            total: None,
            zero_numerator_count: 0u8.into(),
        };
        let start = Instant::now();
        let mut pending = PendingProgress::default();
        let mut delivered = Vec::new();
        // One thread dresses and prepares every diagram in its own batch: 20,000 native stage
        // switches over 1.5 s, polled after each diagram.
        for diagram in 1..=10_000u32 {
            pending.record(snapshot(Stage::Dressing, diagram));
            pending.record(snapshot(Stage::Prepare, diagram));
            let now = start + PROGRESS_INTERVAL * diagram / 1_000;
            delivered.extend(pending.take(false, now));
        }
        pending.record(snapshot(Stage::Done, 10_000));
        delivered.extend(pending.take(true, start + PROGRESS_INTERVAL * 10));
        // The first poll, every later interval and the forced finish deliver both stages once.
        let mut stages = [Stage::Dressing, Stage::Prepare].repeat(11);
        stages.push(Stage::Done);
        assert_eq!(
            delivered.iter().map(|p| p.stage).collect::<Vec<_>>(),
            stages
        );
        // Each delivery carries the latest snapshot, so the final counts are exact.
        assert!(
            delivered[20..]
                .iter()
                .all(|p| p.completed == 10_000u32.into())
        );
    }

    #[test]
    fn poll_stride_doubles_while_dense_and_resets_after_a_gap() {
        let target = Duration::from_millis(40);
        let poll = PollStride::new(3, target);
        let mut now = Instant::now();
        // The first sample only starts the clock; later dense samples double the stride up to
        // its cap, and each stride's sample is its first tick.
        for stride in [1, 1, 2, 4, 8, 8] {
            assert_eq!(poll.stride(), stride);
            let ticks = (0..stride).map(|_| poll.tick()).collect::<Vec<_>>();
            assert!(ticks[0] && ticks[1..].iter().all(|&sampled| !sampled));
            now += target / 8;
            poll.sampled(now);
        }
        assert_eq!(poll.stride(), 8);
        // Samples between a quarter of the target and the target keep the stride.
        assert!(poll.tick());
        now += target / 2;
        poll.sampled(now);
        assert_eq!(poll.stride(), 8);
        // A gap of the full target falls back to sampling every call.
        (1..8).for_each(|_| assert!(!poll.tick()));
        assert!(poll.tick());
        now += target;
        poll.sampled(now);
        assert_eq!(poll.stride(), 1);
        assert!(poll.tick() && poll.tick());
    }

    #[test]
    fn forced_polls_always_sample_without_advancing_the_stride() {
        let poll = PollStride::new(PROGRESS_POLL_MAX_SHIFT, PROGRESS_INTERVAL / 2);
        let now = Instant::now();
        poll.sampled(now);
        poll.sampled(now);
        assert_eq!(poll.stride(), 2);
        assert!(poll.due(false));
        assert!((0..10).all(|_| poll.due(true)));
        // Forced calls are not counted, so the next unforced call stays off-stride.
        assert!(!poll.due(false));
        assert!(poll.due(false));
    }

    /// Mirrors the browser progress hook: every report is recorded, and only due reports read
    /// the clock and deliver, forced at owner boundaries.
    fn browser_progress(
        reports: &[(Stage, u32, bool, Duration)],
    ) -> (usize, Vec<(Instant, Stage, u32)>) {
        let start = Instant::now();
        let poll = PollStride::new(PROGRESS_POLL_MAX_SHIFT, PROGRESS_INTERVAL / 2);
        let mut pending = PendingProgress::default();
        let (mut now, mut clock_reads, mut delivered) = (start, 0, Vec::new());
        for &(stage, completed, synchronize, cost) in reports {
            now += cost;
            pending.record(GenerationProgress {
                stage,
                completed: completed.into(),
                total: None,
                zero_numerator_count: 0u8.into(),
            });
            if poll.due(synchronize) {
                clock_reads += 1;
                poll.sampled(now);
                delivered.extend(
                    pending
                        .take(synchronize, now)
                        .into_iter()
                        .map(|p| (now, p.stage, u32::try_from(&p.completed).unwrap())),
                );
            }
        }
        (clock_reads, delivered)
    }

    #[test]
    fn browser_progress_samples_dense_reports_and_keeps_boundaries_and_interval() {
        let dense = Duration::from_micros(2);
        let mut reports = vec![(Stage::Skeletons, 0, false, dense)];
        reports.extend((1..=500_000).map(|n| (Stage::Skeletons, n, false, dense)));
        reports.push((Stage::Routing, 0, true, dense));
        reports.extend((1..=200_000).map(|n| (Stage::Routing, n, false, dense)));
        reports.push((Stage::Done, 200_000, true, dense));
        let (clock_reads, delivered) = browser_progress(&reports);
        // Dense reports read the clock about once per maximal stride, not once per report.
        let stride = 1usize << PROGRESS_POLL_MAX_SHIFT;
        assert!(
            clock_reads < reports.len() / stride + 32,
            "{clock_reads} clock reads"
        );
        // Owner boundaries are delivered in order when reported, with exact counts.
        let at = |stage| delivered.iter().position(|&(_, s, _)| s == stage).unwrap();
        assert!(at(Stage::Skeletons) < at(Stage::Routing) && at(Stage::Routing) < at(Stage::Done));
        assert_eq!(delivered[at(Stage::Routing)].2, 0);
        assert_eq!(
            delivered.last().map(|&(_, s, n)| (s, n)),
            Some((Stage::Done, 200_000))
        );
        // Coalescing deliveries keep the interval to within one maximal stride of reports.
        let slack = dense * stride as u32;
        assert!(
            delivered
                .windows(2)
                .all(|pair| pair[1].0 - pair[0].0 <= PROGRESS_INTERVAL + slack)
        );
    }

    #[test]
    fn browser_progress_delivers_sparse_reports_every_interval() {
        let sparse = Duration::from_millis(20);
        let mut reports = (1..=100)
            .map(|n| (Stage::Selection, n, false, sparse))
            .collect::<Vec<_>>();
        reports.push((Stage::Done, 100, true, sparse));
        let (clock_reads, delivered) = browser_progress(&reports);
        // Slow reports are each sampled, so Python still sees one update per interval.
        assert_eq!(clock_reads, reports.len());
        assert!(
            delivered
                .windows(2)
                .all(|pair| pair[1].0 - pair[0].0 <= PROGRESS_INTERVAL + sparse)
        );
        assert_eq!(
            delivered.last().map(|&(_, s, n)| (s, n)),
            Some((Stage::Done, 100))
        );
    }

    #[test]
    fn signal_polls_sample_dense_cancellation_checks() {
        let poll = PollStride::new(SIGNAL_POLL_MAX_SHIFT, SIGNAL_POLL_TARGET);
        let (start, checks) = (Instant::now(), 1_000_000u32);
        let mut polls = 0;
        for check in 0..checks {
            if poll.tick() {
                polls += 1;
                poll.sampled(start + Duration::from_nanos(100) * check);
            }
        }
        assert!(
            polls < checks / (1 << SIGNAL_POLL_MAX_SHIFT) + 16,
            "{polls} signal polls"
        );
    }

    #[test]
    fn stage_boundary_reset_restores_immediate_polling_after_dense_stage() {
        let signal_poll = PollStride::new(SIGNAL_POLL_MAX_SHIFT, SIGNAL_POLL_TARGET);
        let progress_poll = PollStride::new(PROGRESS_POLL_MAX_SHIFT, PROGRESS_INTERVAL / 2);
        let mut now = Instant::now();
        // Saturate both samplers during a dense stage.
        for _ in 0..4096 {
            now += Duration::from_micros(5);
            if signal_poll.tick() {
                signal_poll.sampled(now);
            }
            if progress_poll.tick() {
                progress_poll.sampled(now);
            }
        }
        assert_eq!(signal_poll.stride(), 1 << SIGNAL_POLL_MAX_SHIFT);
        assert_eq!(progress_poll.stride(), 1 << PROGRESS_POLL_MAX_SHIFT);
        // Entering a slower stage resets both samplers so the very next check polls.
        signal_poll.reset();
        progress_poll.reset();
        assert_eq!(signal_poll.stride(), 1);
        assert_eq!(progress_poll.stride(), 1);
        for _ in 0..5 {
            now += Duration::from_millis(20);
            assert!(signal_poll.tick());
            signal_poll.sampled(now);
            assert!(progress_poll.tick());
            progress_poll.sampled(now);
        }
        assert_eq!(signal_poll.stride(), 1);
        assert_eq!(progress_poll.stride(), 1);
    }

    #[test]
    fn streaming_discovery_stages_coalesce_into_one_calm_display_flush() {
        Python::initialize();
        Python::attach(|py| {
            let locals = PyDict::new(py);
            let run =
                |code: &str| py.run(&CString::new(code).unwrap(), Some(&locals), Some(&locals));
            run(r#"
from types import SimpleNamespace
from unittest.mock import MagicMock
context = MagicMock()
indicator = context.__enter__.return_value
marimo = SimpleNamespace(
    running_in_notebook=MagicMock(return_value=True),
    status=SimpleNamespace(
        spinner=MagicMock(return_value=context),
        progress_bar=MagicMock(return_value=context)),
    output=SimpleNamespace(_output=SimpleNamespace(flush=MagicMock())))
seen_stages = []
def on_progress(snapshot):
    seen_stages.append((str(snapshot.stage), snapshot.completed))
    return True
"#)
            .unwrap();
            let modules = py.import("sys").unwrap().getattr("modules").unwrap();
            let modules = modules.cast::<PyDict>().unwrap();
            let previous = modules.get_item("marimo").unwrap();
            struct Restore<'py> {
                modules: pyo3::Bound<'py, PyDict>,
                previous: Option<pyo3::Bound<'py, PyAny>>,
            }
            impl Drop for Restore<'_> {
                fn drop(&mut self) {
                    if let Some(previous) = &self.previous {
                        let _ = self.modules.set_item("marimo", previous);
                    } else {
                        let _ = self.modules.del_item("marimo");
                    }
                }
            }
            let _restore = Restore {
                modules: modules.clone(),
                previous,
            };
            modules
                .set_item("marimo", locals.get_item("marimo").unwrap().unwrap())
                .unwrap();

            let display = MarimoProgress::detect(py, "Generating diagrams", "Starting")
                .unwrap()
                .unwrap();
            let start = Instant::now();
            let delivery = ProgressDelivery {
                pending: Arc::new(Mutex::new(PendingProgress::default())),
                display: Some(Arc::new(Mutex::new(display))),
                display_state: Mutex::new(DisplayState::new("Generating diagrams")),
                progress: Some(locals.get_item("on_progress").unwrap().unwrap().unbind()),
                progress_token: CancellationToken::new(),
                started: start,
                callback_cancelled: AtomicBool::new(false),
            };
            let snap = |stage, completed: usize, total: Option<usize>| GenerationProgress {
                stage,
                completed: completed.into(),
                total: total.map(Into::into),
                zero_numerator_count: 0usize.into(),
            };
            {
                let mut pending = delivery.pending.lock().unwrap();
                pending.record(snap(Stage::Skeletons, 1903, None));
                pending.record(snap(Stage::Dressing, 36812, None));
                pending.record(snap(Stage::Prepare, 36812, None));
            }
            delivery
                .deliver_at(false, start + Duration::from_millis(300))
                .unwrap();
            // Terminal Done with a positive total stays on the active spinner (no 1-frame bar flash).
            delivery
                .pending
                .lock()
                .unwrap()
                .record(snap(Stage::Done, 36812, Some(36812)));
            delivery
                .deliver_at(true, start + Duration::from_millis(450))
                .unwrap();
            run(r#"
assert seen_stages == [
    ("Stage.Skeletons", 1903),
    ("Stage.Dressing", 36812),
    ("Stage.Prepare", 36812),
    ("Stage.Done", 36812),
]
# Only 2 display updates total: 1 combined discovery update + 1 Done update.
assert indicator.update.call_count == 2
assert marimo.output._output.flush.call_count == 2
assert indicator.update.call_args_list[0].args == (
    "Generating diagrams",
    "1903 skeletons · 36812 dressings · 0.3s elapsed",
)
assert indicator.update.call_args_list[1].args[0] == "Diagram generation complete"
assert indicator.update.call_args_list[1].args[1].startswith("36812 diagrams retained")
marimo.status.progress_bar.assert_not_called()
"#)
            .unwrap();
        });
    }
}
