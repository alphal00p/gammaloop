//! Request-level concurrency of the p reductions of one call
//! ([`crate::VakintSettings::p_request_concurrency`]).
//!
//! A call of `reduce_folded_channels` (and of its captured variant, and the
//! stage-d reduction of a bucket over all its contexts) sends one RustRed
//! request per folded channel. By default they run one after another on the
//! calling thread, each with `n_cores` threads inside RustRed. With
//! `max_in_flight > 1` up to that many requests run at once, each on its own
//! thread, and the requests in flight never hold more than `n_cores` RustRed
//! threads together: each request takes its share of the free threads by its
//! estimated cost (largest first; at most [`MAX_AUTO_THREADS_PER_REQUEST`]),
//! or `threads_per_request` when that is set.
//!
//! A memory budget, when set, is a bound on the peak: every request carries a
//! reserve (its expected peak growth: a fixed `request_memory_bytes`, or an
//! estimate from the size of its inputs and its threads, since a request's
//! peak grows with its threads), and a request is started only while the
//! resident memory plus the reserves of every request in flight plus its own
//! (at one thread) stays within the budget; the threads it gets are then
//! lowered, from the request holding the most, until the reserves fit. The resident memory already holds what the
//! requests in flight have grown so far, so this counts them twice and errs on
//! the safe side: the peak stays within the budget as long as no request
//! outgrows its reserve and nothing else in the process grows. A request that
//! outgrows its reserve is neither stopped nor slowed: the peak may then
//! exceed the budget by what the requests in flight grew beyond their
//! reserves (the trace, `VAKINT_P_REQUEST_TRACE`, records each request's
//! reserve and the resident memory before, during and after it; inputs whose
//! requests grow more per entry need a larger `request_memory_per_input_bytes`
//! or a fixed `request_memory_bytes`). One request is always allowed (a
//! request whose reserve alone exceeds the budget runs alone). While the largest waiting request does not fit, smaller ones that
//! fit are started, and the requests started when no other can start share
//! all the free threads.
//!
//! Requests are dispatched largest first (an estimate from the size of their
//! inputs: it shortens the makespan, nothing else), and their results are
//! returned in the fixed request order. Every request is reduced exactly as on
//! the sequential path (RustRed's results do not depend on its thread count),
//! and the caller assembles the results in request order, so reductions,
//! captures, digests and the request records equal the sequential run's,
//! except RustRed's per-request work counters (`rule_applications`, ...):
//! the requests share the in-memory step cache, and which request computes a
//! shared step first depends on the execution order (values never do). On a
//! failure (an error or a panic) the requests after the first failed one in
//! request order are not started, those before it all finish, and the failure
//! of the first failed request in request order is returned (its error) or
//! raised (its panic): the sequential run's failure (requests after it may
//! have run, which the sequential run would not have done; their only trace
//! is in caches whose entries never change a value).

use std::sync::mpsc;
use std::time::{Duration, Instant};

use symbolica::utils::resources::ResourceBudget;

/// Request-level concurrency of the p reductions of one call
/// ([`crate::VakintSettings::p_request_concurrency`]). The default,
/// `max_in_flight = 1`, runs the requests one after another on the calling
/// thread with [`crate::VakintSettings::n_cores`] threads each, exactly as
/// before this setting existed. Results never depend on this setting.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PRequestConcurrency {
    /// The most requests of one call in flight at once (capped at
    /// `n_cores`); `0` and `1` run them one after another.
    pub max_in_flight: usize,
    /// RustRed threads of each request in flight; `0` (the default): each
    /// request takes its share of the free threads by its estimated cost
    /// (largest first, at least one, at most
    /// [`MAX_AUTO_THREADS_PER_REQUEST`]); with a fixed count the number in
    /// flight is lowered so that `in flight × threads ≤ n_cores`.
    pub threads_per_request: usize,
    /// The resident-memory budget of the process in bytes, `0` for none: a
    /// request is started only while the resident memory plus the reserves
    /// of every request in flight and its own stays within it, or when no
    /// request is in flight (module documentation). The peak stays within
    /// the budget as long as no request outgrows its reserve; a request that
    /// does is not stopped, and the peak exceeds the budget by its excess.
    pub memory_budget_bytes: u64,
    /// Bytes reserved per input entry of a request (its `(key, coefficient)`
    /// rows over every basis) at one RustRed thread, when
    /// `request_memory_bytes` is `0`; `0` takes
    /// [`DEFAULT_REQUEST_MEMORY_PER_INPUT_BYTES`]. A request's reserve is at
    /// least [`MIN_REQUEST_MEMORY_BYTES`].
    pub request_memory_per_input_bytes: u64,
    /// Bytes reserved in addition per input entry and per RustRed thread of
    /// the request beyond the first (a request's peak grows with its
    /// threads); `0` takes [`DEFAULT_REQUEST_MEMORY_PER_INPUT_THREAD_BYTES`].
    pub request_memory_per_input_thread_bytes: u64,
    /// The same reserve for every request in bytes; `0` (the default)
    /// estimates each request's reserve from its inputs
    /// (`request_memory_per_input_bytes`).
    pub request_memory_bytes: u64,
    /// Threads reading and parsing a bucket's captures ahead of its merge
    /// (which absorbs them in file order either way); `0` (the default)
    /// takes `n_cores`, `1` reads them in turn on the calling thread. Parsing
    /// on several threads registers the symbols the captures introduce in
    /// another order than a sequential read, which orders the channels of a
    /// context differently in memory: the requests are then sent, and listed
    /// in the statistics, in another order within a context (as they are
    /// after a sequential read of the files in another order), with the same
    /// values, the same written captures and series, and the same merge
    /// report. With `1` the order is the sequential run's.
    pub capture_readers: usize,
}

impl Default for PRequestConcurrency {
    fn default() -> Self {
        Self::sequential()
    }
}

impl PRequestConcurrency {
    /// One request at a time (the default).
    pub const fn sequential() -> Self {
        Self {
            max_in_flight: 1,
            threads_per_request: 0,
            memory_budget_bytes: 0,
            request_memory_per_input_bytes: 0,
            request_memory_per_input_thread_bytes: 0,
            request_memory_bytes: 0,
            capture_readers: 0,
        }
    }

    /// Up to `max_in_flight` requests at once, `n_cores / max_in_flight`
    /// threads each, no memory budget.
    pub const fn in_flight(max_in_flight: usize) -> Self {
        Self {
            max_in_flight,
            ..Self::sequential()
        }
    }

    /// The same with a resident-memory budget (bytes) and a fixed reserve of
    /// every request (`0`: estimated from its inputs).
    pub const fn with_memory_budget(self, budget_bytes: u64, request_bytes: u64) -> Self {
        Self {
            memory_budget_bytes: budget_bytes,
            request_memory_bytes: request_bytes,
            ..self
        }
    }

    /// The same with `readers` threads reading a bucket's captures.
    pub const fn with_capture_readers(self, readers: usize) -> Self {
        Self {
            capture_readers: readers,
            ..self
        }
    }

    /// The same with `bytes` reserved per input entry of a request at one
    /// thread and `thread_bytes` more per entry and thread beyond the first
    /// (`0`: the defaults).
    pub const fn with_request_memory_per_input(self, bytes: u64, thread_bytes: u64) -> Self {
        Self {
            request_memory_per_input_bytes: bytes,
            request_memory_per_input_thread_bytes: thread_bytes,
            ..self
        }
    }

    /// The same with a fixed number of RustRed threads per request.
    pub const fn with_threads_per_request(self, threads: usize) -> Self {
        Self {
            threads_per_request: threads,
            ..self
        }
    }

    /// Whether the requests run one after another (the default path).
    pub fn is_sequential(&self) -> bool {
        self.max_in_flight <= 1
    }
}

/// The most RustRed threads a request takes when the threads are split by
/// cost: measured on the largest request of a hard four-loop bucket, 64
/// threads were slower than 8 (its sequential merge loop slows down next to
/// many workers) and 32 slightly faster; a fixed `threads_per_request` is not
/// capped.
pub const MAX_AUTO_THREADS_PER_REQUEST: usize = 32;

/// The default reserve per input entry of a request at one thread: on the
/// four-loop requests of two hard five-loop buckets the growth at one thread
/// was 1.0 to 2.4 kB per input entry (requests above a million entries; the
/// largest, 12.9 million entries, 2.4 kB).
pub const DEFAULT_REQUEST_MEMORY_PER_INPUT_BYTES: u64 = 3 << 10;

/// The default reserve per input entry and per thread beyond the first: the
/// peak of a request grows with its threads (its replay runs on all of them);
/// measured 0.06 to 0.24 kB per entry and thread on the largest requests of
/// the same buckets (the largest: 28 GiB at one thread, about 73 GiB at 14
/// and 93 GiB at 23).
pub const DEFAULT_REQUEST_MEMORY_PER_INPUT_THREAD_BYTES: u64 = 320;

/// The smallest reserve of a request (its thread, workspace and pool).
pub const MIN_REQUEST_MEMORY_BYTES: u64 = 64 << 20;

/// How one call runs its requests concurrently ([`plan`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Plan {
    /// Requests in flight at most.
    pub in_flight: usize,
    /// RustRed threads of the requests in flight together.
    pub cores: usize,
    /// `threads_per_request` when set.
    fixed_threads: Option<usize>,
    memory: Option<MemoryPlan>,
}

/// The memory budget of a plan: the budget, a fixed reserve or the reserve
/// per input entry (at one thread, and per thread beyond the first).
#[derive(Clone, Copy, Debug, serde::Serialize)]
struct MemoryPlan {
    budget: u64,
    fixed: Option<u64>,
    per_input: u64,
    per_input_thread: u64,
}

impl Plan {
    /// The reserve of a request with `entries` input entries on `threads`
    /// RustRed threads; 0 without a budget.
    fn reserve(&self, entries: u64, threads: usize) -> u64 {
        match self.memory {
            None => 0,
            Some(MemoryPlan {
                fixed: Some(fixed), ..
            }) => fixed,
            Some(MemoryPlan {
                per_input,
                per_input_thread,
                ..
            }) => {
                let per_entry = per_input.saturating_add(
                    per_input_thread.saturating_mul(threads.saturating_sub(1) as u64),
                );
                entries
                    .saturating_mul(per_entry)
                    .max(MIN_REQUEST_MEMORY_BYTES)
            }
        }
    }

    /// Fit the requests `round` (in dispatch order, the largest first; their
    /// input `entries`) with their `threads` into `room` bytes of reserves,
    /// favouring the first, which bounds the makespan: the others are lowered
    /// to one thread (the smallest first); while the reserves still exceed
    /// `room` and the first has more than one thread, the largest of the
    /// others is deferred (removed from the round and returned, to start
    /// later); then the first is lowered until it fits, or, when others were
    /// deferred, takes the `free` threads left as long as its reserve fits
    /// (at most [`MAX_AUTO_THREADS_PER_REQUEST`]). With fixed threads
    /// (`threads_per_request`) only deferral applies. Without a budget or with
    /// a fixed reserve nothing changes. The admission put every request of
    /// the round in at one thread, so one thread each always fits.
    fn fit_round(
        &self,
        round: &mut Vec<usize>,
        threads: &mut Vec<usize>,
        entries: &[u64],
        room: u64,
        free: usize,
    ) -> Vec<usize> {
        let mut deferred = Vec::new();
        if !matches!(self.memory, Some(MemoryPlan { fixed: None, .. })) || round.is_empty() {
            return deferred;
        }
        if self.fixed_threads.is_some() {
            while round.len() > 1 && total_reserve(self, round, threads, entries) > room {
                deferred.push(round.remove(1));
                threads.remove(1);
            }
            return deferred;
        }
        let total =
            |round: &[usize], threads: &[usize]| total_reserve(self, round, threads, entries);
        for at in (1..round.len()).rev() {
            while threads[at] > 1 && total(round, threads) > room {
                threads[at] -= 1;
            }
        }
        while round.len() > 1 && threads[0] > 1 && total(round, threads) > room {
            deferred.push(round.remove(1));
            threads.remove(1);
        }
        while threads[0] > 1 && total(round, threads) > room {
            threads[0] -= 1;
        }
        if !deferred.is_empty() {
            let mut left = free.saturating_sub(threads.iter().sum());
            while left > 0 && threads[0] < MAX_AUTO_THREADS_PER_REQUEST {
                threads[0] += 1;
                if total(round, threads) > room {
                    threads[0] -= 1;
                    break;
                }
                left -= 1;
            }
        }
        deferred
    }
}

/// The reserves of the requests `round` on their `threads`.
fn total_reserve(plan: &Plan, round: &[usize], threads: &[usize], entries: &[u64]) -> u64 {
    round
        .iter()
        .zip(threads)
        .map(|(&index, &threads)| plan.reserve(entries[index], threads))
        .fold(0u64, u64::saturating_add)
}

/// The concurrent plan of a call with `jobs` requests under `settings`, or
/// `None` for the sequential path: the setting off, one core (unlicensed
/// Symbolica allows one thread), or fewer than two requests.
pub(crate) fn plan(settings: &crate::VakintSettings, jobs: usize) -> Option<Plan> {
    if settings.p_request_concurrency.is_sequential() || settings.n_cores <= 1 || jobs <= 1 {
        return None;
    }
    let cores = symbolica::license::LicenseManager::max_threads(settings.n_cores).max(1);
    plan_for(settings.p_request_concurrency, cores, jobs)
}

fn plan_for(concurrency: PRequestConcurrency, n_cores: usize, jobs: usize) -> Option<Plan> {
    if concurrency.is_sequential() {
        return None;
    }
    let cores = n_cores.max(1);
    let mut in_flight = concurrency.max_in_flight.min(cores).min(jobs);
    let fixed_threads =
        (concurrency.threads_per_request > 0).then(|| concurrency.threads_per_request.min(cores));
    if let Some(threads) = fixed_threads {
        in_flight = in_flight.min(cores / threads);
    }
    if in_flight <= 1 {
        return None;
    }
    let memory = (concurrency.memory_budget_bytes > 0).then(|| MemoryPlan {
        budget: concurrency.memory_budget_bytes,
        fixed: (concurrency.request_memory_bytes > 0).then_some(concurrency.request_memory_bytes),
        per_input: if concurrency.request_memory_per_input_bytes > 0 {
            concurrency.request_memory_per_input_bytes
        } else {
            DEFAULT_REQUEST_MEMORY_PER_INPUT_BYTES
        },
        per_input_thread: if concurrency.request_memory_per_input_thread_bytes > 0 {
            concurrency.request_memory_per_input_thread_bytes
        } else {
            DEFAULT_REQUEST_MEMORY_PER_INPUT_THREAD_BYTES
        },
    });
    Some(Plan {
        in_flight,
        cores,
        fixed_threads,
        memory,
    })
}

/// The concurrent plan of the requests of a reduction call ([`plan`]),
/// `None` while the tangent-field sweep is on
/// ([`crate::VakintSettings::rustred_p_sweep`]): the sweep groups the
/// channels of one call into units by presentation, which a per-channel
/// dispatch would split.
pub(crate) fn request_plan(settings: &crate::VakintSettings, jobs: usize) -> Option<Plan> {
    if super::p_sweep::active(settings) {
        return None;
    }
    plan(settings, jobs)
}

/// The threads reading a bucket's `inputs` captures ahead of its merge
/// ([`PRequestConcurrency::capture_readers`]); at most one (reading in turn)
/// without a concurrent plan.
pub(crate) fn capture_readers(settings: &crate::VakintSettings, inputs: usize) -> usize {
    if plan(settings, inputs).is_none() {
        return 1;
    }
    match settings.p_request_concurrency.capture_readers {
        0 => symbolica::license::LicenseManager::max_threads(settings.n_cores).max(1),
        readers => readers.min(settings.n_cores.max(1)),
    }
    .min(inputs)
}

/// The threads merging a bucket's rows (one per group of channels) when the
/// concurrency is on: `n_cores`, at most 16 (the largest channels hold a
/// quarter to a third of a hard bucket's rows, which bounds the gain).
pub(crate) fn merge_shards(settings: &crate::VakintSettings) -> usize {
    symbolica::license::LicenseManager::max_threads(settings.n_cores).clamp(1, 16)
}

/// The settings one request of a concurrent call runs with: its `threads` as
/// `n_cores` (and as the worker count of an ordered weight arithmetic that
/// fixes one, when that is larger) and the requests inside it sequential.
/// Nothing else changes; no key, digest or record reads these fields.
pub(crate) fn request_settings(
    settings: &crate::VakintSettings,
    threads: usize,
) -> crate::VakintSettings {
    let threads = threads.max(1);
    let ordered_weight_arithmetic = match settings.ordered_weight_arithmetic.threads() {
        Some(fixed) if fixed > threads => settings.ordered_weight_arithmetic.with_threads(threads),
        _ => settings.ordered_weight_arithmetic,
    };
    crate::VakintSettings {
        n_cores: threads,
        ordered_weight_arithmetic,
        p_request_concurrency: PRequestConcurrency::sequential(),
        ..settings.clone()
    }
}

/// The resident memory of the process (bytes, `VmRSS`), 0 when it cannot be
/// read.
pub(crate) fn resident_bytes() -> u64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|text| {
            text.lines()
                .find(|line| line.starts_with("VmRSS:"))
                .and_then(|line| line.split_whitespace().nth(1)?.parse::<u64>().ok())
        })
        .map_or(0, |kib| kib * 1024)
}

/// The CPU seconds of the calling thread (`/proc/thread-self/schedstat`), 0
/// when they cannot be read.
fn thread_cpu_seconds() -> f64 {
    std::fs::read_to_string("/proc/thread-self/schedstat")
        .ok()
        .and_then(|text| text.split_whitespace().next()?.parse::<u64>().ok())
        .map_or(0.0, |ns| ns as f64 * 1e-9)
}

/// The stack of a request thread: `RUST_MIN_STACK` when set, at least 64 MiB
/// (a request runs on the calling thread on the sequential path).
fn stack_bytes() -> usize {
    std::env::var("RUST_MIN_STACK")
        .ok()
        .and_then(|value| value.trim().parse::<usize>().ok())
        .unwrap_or(0)
        .max(64 << 20)
}

/// The diagnostic trace of the concurrent calls (`VAKINT_P_REQUEST_TRACE` =
/// a file the JSON lines are appended to; diagnostics only, read once).
static TRACE: std::sync::LazyLock<Option<std::sync::Mutex<std::fs::File>>> =
    std::sync::LazyLock::new(|| {
        let path = std::env::var_os("VAKINT_P_REQUEST_TRACE")?;
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)
            .ok()
            .map(std::sync::Mutex::new)
    });

pub(crate) fn trace_line(line: &serde_json::Value) {
    if let Some(file) = TRACE.as_ref() {
        use std::io::Write as _;
        let mut text = line.to_string();
        text.push('\n');
        let _ = file
            .lock()
            .unwrap_or_else(|poison| poison.into_inner())
            .write_all(text.as_bytes());
    }
}

pub(crate) fn tracing() -> bool {
    TRACE.is_some()
}

/// One finished request: its index, the task's value and route counts (or
/// the panic), and its timings.
struct Finished<T> {
    index: usize,
    outcome: std::thread::Result<(T, crate::p_integral::route_census::Counts)>,
    started: f64,
    ended: f64,
    cpu: f64,
    resident_start: u64,
    resident_end: u64,
}

/// The threads of the requests `round` (in dispatch order) started together
/// with `free` free threads: each its share of `free` by cost, at least one,
/// at most [`MAX_AUTO_THREADS_PER_REQUEST`] and at most twice its share of
/// all `cores` by its part of the `remaining` cost (so that a small request
/// started alone does not take every free thread); what is left goes to the
/// largest first. A fixed count is taken as it is. `round.len() <= free`.
fn split_threads(
    round: &[usize],
    costs: &[u64],
    free: usize,
    cores: usize,
    remaining: u128,
    fixed: Option<usize>,
) -> Vec<usize> {
    if let Some(threads) = fixed {
        return vec![threads; round.len()];
    }
    let total: u128 = round
        .iter()
        .map(|&job| u128::from(costs[job]))
        .sum::<u128>()
        .max(1);
    let remaining = remaining.max(1);
    let caps: Vec<usize> = round
        .iter()
        .map(|&job| {
            let fair = (2 * cores as u128 * u128::from(costs[job])).div_ceil(remaining);
            (fair as usize).clamp(1, MAX_AUTO_THREADS_PER_REQUEST)
        })
        .collect();
    let mut threads: Vec<usize> = round
        .iter()
        .zip(&caps)
        .map(|(&job, &cap)| {
            ((free as u128 * u128::from(costs[job]) / total) as usize).clamp(1, cap)
        })
        .collect();
    // Never more than the free threads: take back from the smallest.
    let mut used: usize = threads.iter().sum();
    for slot in threads.iter_mut().rev() {
        while used > free && *slot > 1 {
            *slot -= 1;
            used -= 1;
        }
    }
    // The rest to the largest first, up to their caps.
    let mut left = free.saturating_sub(used);
    while left > 0 {
        let mut given = false;
        for (slot, cap) in threads.iter_mut().zip(&caps) {
            if left > 0 && *slot < *cap {
                *slot += 1;
                left -= 1;
                given = true;
            }
        }
        if !given {
            break;
        }
    }
    threads
}

/// Run `task(index, threads)` for every request `0..costs.len()` under
/// `plan`: requests dispatched by decreasing `costs` (ties in request order),
/// at most `plan.in_flight` at once, their threads split by cost
/// ([`split_threads`]), and with a memory budget only while the resident
/// memory plus the reserves of the requests in flight and of the new one
/// (`entries`: the input entries of each request) stay within it (module
/// documentation; a smaller request that fits may start while a larger one
/// waits). Each request runs on its own thread with the caller's Symbolica
/// resource budgets, request scope ([`crate::Cancellation`]), strict scope
/// and route counts (`p_integral::route_census`) and key-dump context.
/// `failed` says whether a result is a failure; a panic of a request is one
/// too. The requests after the first failure in request order are not
/// started (`None` in the result); once every request in flight has finished,
/// the first failure in request order is raised if it is a panic, else the
/// results are returned. `done` is called on the calling thread after each
/// request with the number finished. `label` names the call in the trace.
pub(crate) fn run<T: Send>(
    plan: &Plan,
    label: &str,
    costs: &[u64],
    entries: &[u64],
    task: impl Fn(usize, usize) -> T + Sync,
    failed: impl Fn(&T) -> bool,
    mut done: impl FnMut(usize),
) -> Vec<Option<T>> {
    let jobs = costs.len();
    let mut pending: Vec<usize> = (0..jobs).collect();
    pending.sort_by_key(|&index| (std::cmp::Reverse(costs[index]), index));
    let entries: Vec<u64> = (0..jobs)
        .map(|index| entries.get(index).copied().unwrap_or(0))
        .collect();
    // The reserve of each request at one thread decides who may start; the
    // threads it then gets are lowered until its reserve fits.
    let least_reserves: Vec<u64> = entries.iter().map(|&n| plan.reserve(n, 1)).collect();
    let smallest_reserve = least_reserves.iter().copied().min().unwrap_or(0);
    let mut reserves = vec![0u64; jobs];
    let mut remaining: u128 = costs.iter().map(|&cost| u128::from(cost)).sum();
    let budget = ResourceBudget::capture_current();
    let request = crate::Cancellation::current();
    let census = crate::p_integral::route_census::Inherited::capture();
    let key_context = super::p_integral::key_dump_context_now();
    let clock = Instant::now();
    let stack = stack_bytes();
    let (sender, receiver) = mpsc::channel::<Finished<T>>();
    let mut results: Vec<Option<T>> = (0..jobs).map(|_| None).collect();
    let mut threads_of = vec![0usize; jobs];
    let mut first_failure: Option<usize> = None;
    let mut panics = std::collections::BTreeMap::new();
    let mut finished = 0usize;
    let mut held = vec![false; jobs];
    // The resident memory sampled while each request ran (with a budget or
    // the trace: on every admission round, at least every 200 ms).
    let sampling = plan.memory.is_some() || tracing();
    let mut resident_peak = vec![0u64; jobs];
    let mut flying: Vec<usize> = Vec::new();
    let mut held_by_memory = 0usize;
    let mut peak_in_flight = 0usize;
    let mut peak_reserved = 0u64;
    let mut peak_resident = 0u64;
    let task = &task;
    let budget = &budget;
    let request = &request;
    let key_context = &key_context;
    std::thread::scope(|scope| {
        let mut in_flight = 0usize;
        let mut threads_in_use = 0usize;
        let mut reserved = 0u64;
        loop {
            if let Some(failure) = first_failure {
                pending.retain(|&index| index < failure);
            }
            // One admission round: the requests that may start now.
            let mut memory_blocked = false;
            let mut round = Vec::new();
            let free_threads = plan.cores.saturating_sub(threads_in_use);
            let sample = sampling.then(resident_bytes);
            if let Some(sample) = sample {
                for &index in &flying {
                    resident_peak[index] = resident_peak[index].max(sample);
                }
            }
            let resident = plan.memory.and(sample);
            if let Some(resident) = resident {
                peak_resident = peak_resident.max(resident);
            }
            let mut round_reserve = 0u64;
            let mut position = 0;
            let per_request = plan.fixed_threads.unwrap_or(1);
            while in_flight + round.len() < plan.in_flight
                && (round.len() + 1) * per_request <= free_threads
                && position < pending.len()
            {
                let index = pending[position];
                let fits = match (plan.memory, resident) {
                    (Some(memory), Some(resident)) => {
                        (in_flight == 0 && round.is_empty())
                            || resident
                                .saturating_add(reserved)
                                .saturating_add(round_reserve)
                                .saturating_add(least_reserves[index])
                                <= memory.budget
                    }
                    _ => true,
                };
                if fits {
                    round_reserve += least_reserves[index];
                    round.push(pending.remove(position));
                    continue;
                }
                memory_blocked = true;
                if !held[index] {
                    held[index] = true;
                    held_by_memory += 1;
                }
                // A smaller request may fit; none does when the smallest
                // reserve does not.
                let budget = plan.memory.map_or(u64::MAX, |memory| memory.budget);
                if resident
                    .unwrap_or(0)
                    .saturating_add(reserved)
                    .saturating_add(round_reserve)
                    .saturating_add(smallest_reserve)
                    > budget
                {
                    break;
                }
                position += 1;
            }
            let mut split = split_threads(
                &round,
                costs,
                free_threads,
                plan.cores,
                remaining,
                plan.fixed_threads,
            );
            if let (Some(memory), Some(resident)) = (plan.memory, resident) {
                let room = memory
                    .budget
                    .saturating_sub(resident.saturating_add(reserved));
                let deferred = plan.fit_round(&mut round, &mut split, &entries, room, free_threads);
                // Back to the front of the queue, in dispatch order.
                for (offset, index) in deferred.into_iter().enumerate() {
                    pending.insert(offset, index);
                }
            }
            for (&index, &threads) in round.iter().zip(&split) {
                in_flight += 1;
                threads_in_use += threads;
                threads_of[index] = threads;
                reserves[index] = plan.reserve(entries[index], threads);
                flying.push(index);
                reserved += reserves[index];
                peak_in_flight = peak_in_flight.max(in_flight);
                peak_reserved = peak_reserved.max(reserved);
                let sender = sender.clone();
                std::thread::Builder::new()
                    .name(format!("vakint-p-request-{index}"))
                    .stack_size(stack)
                    .spawn_scoped(scope, move || {
                        let started = clock.elapsed().as_secs_f64();
                        let resident_start = if tracing() { resident_bytes() } else { 0 };
                        let cpu_start = thread_cpu_seconds();
                        let outcome =
                            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                census.run(|| {
                                    budget.run_captured(|| {
                                        let _keys = super::p_integral::key_dump_context_set(
                                            key_context.clone(),
                                        );
                                        match request {
                                            Some(request) => request.run(|| task(index, threads)),
                                            None => task(index, threads),
                                        }
                                    })
                                })
                            }));
                        let cpu = thread_cpu_seconds() - cpu_start;
                        let _ = sender.send(Finished {
                            index,
                            outcome,
                            started,
                            ended: clock.elapsed().as_secs_f64(),
                            cpu,
                            resident_start,
                            resident_end: if tracing() { resident_bytes() } else { 0 },
                        });
                    })
                    .expect("spawn a p request thread");
            }
            if in_flight == 0 {
                break;
            }
            let message = if memory_blocked || sampling {
                match receiver.recv_timeout(Duration::from_millis(200)) {
                    Ok(message) => message,
                    Err(mpsc::RecvTimeoutError::Timeout) => continue,
                    Err(mpsc::RecvTimeoutError::Disconnected) => break,
                }
            } else {
                match receiver.recv() {
                    Ok(message) => message,
                    Err(_) => break,
                }
            };
            let Finished {
                index,
                outcome,
                started,
                ended,
                cpu,
                resident_start,
                resident_end,
            } = message;
            in_flight -= 1;
            finished += 1;
            flying.retain(|&flown| flown != index);
            threads_in_use -= threads_of[index];
            reserved -= reserves[index];
            remaining = remaining.saturating_sub(u128::from(costs[index]));
            if tracing() {
                trace_line(&serde_json::json!({
                    "call": label,
                    "index": index,
                    "cost": costs[index],
                    "threads": threads_of[index],
                    "reserve": reserves[index],
                    "start": started,
                    "end": ended,
                    "wall": ended - started,
                    "calling_thread_cpu": cpu,
                    "resident_start": resident_start,
                    "resident_end": resident_end,
                    "resident_peak": resident_peak[index].max(resident_end),
                    "in_flight_after": in_flight,
                }));
            }
            match outcome {
                Ok((value, counts)) => {
                    crate::p_integral::route_census::merge(&counts);
                    if failed(&value) {
                        first_failure = Some(first_failure.map_or(index, |f| f.min(index)));
                    }
                    results[index] = Some(value);
                }
                Err(payload) => {
                    first_failure = Some(first_failure.map_or(index, |f| f.min(index)));
                    panics.insert(index, payload);
                }
            }
            done(finished);
        }
    });
    if tracing() {
        trace_line(&serde_json::json!({
            "call": label,
            "summary": true,
            "jobs": jobs,
            "in_flight": plan.in_flight,
            "cores": plan.cores,
            "fixed_threads": plan.fixed_threads,
            "memory": plan.memory,
            "peak_in_flight": peak_in_flight,
            "peak_reserved": peak_reserved,
            "peak_resident_at_admission": peak_resident,
            "held_by_memory": held_by_memory,
            "finished": finished,
            "wall": clock.elapsed().as_secs_f64(),
        }));
    }
    if let Some(payload) = first_failure.and_then(|failure| panics.remove(&failure)) {
        std::panic::resume_unwind(payload);
    }
    results
}

/// The state shared by an [`OrderedReader`] and its threads.
struct ReaderState<R> {
    /// Items read and not yet taken, by index, with the route counts
    /// recorded while reading them.
    ready: std::sync::Mutex<std::collections::BTreeMap<usize, std::thread::Result<(R, Counts)>>>,
    arrived: std::sync::Condvar,
    /// The number of items taken by the consumer.
    taken: std::sync::Mutex<usize>,
    room: std::sync::Condvar,
    next: std::sync::atomic::AtomicUsize,
    stop: std::sync::atomic::AtomicBool,
    /// Nanoseconds inside `init` and `read`, summed over the readers.
    read_nanos: std::sync::atomic::AtomicU64,
}

/// The route counts of one item read on a reader thread.
type Counts = crate::p_integral::route_census::Counts;

/// The items `0..count`, read by `read` on reader threads at most `window`
/// items ahead of the consumer and yielded in item order
/// ([`OrderedReader::spawn`]). Dropping the reader stops its threads (an item
/// being read is finished first). A panic of `init` or `read` is raised by
/// the iterator when it reaches that item.
pub(crate) struct OrderedReader<R> {
    state: std::sync::Arc<ReaderState<R>>,
    count: usize,
    position: usize,
}

impl<R: Send> OrderedReader<R> {
    /// Start `workers` reader threads in `scope`. Each reads with the calling
    /// thread's Symbolica resource budgets, vakint request scopes
    /// ([`crate::Cancellation`]) and route-census strict scope, calls `init`
    /// once before its first item (inside those scopes) for its own state, and
    /// returns the route counts of each item with it (added to the consuming
    /// thread's when the item is taken).
    pub(crate) fn spawn<'scope, 'env, S, I, F>(
        scope: &'scope std::thread::Scope<'scope, 'env>,
        count: usize,
        workers: usize,
        window: usize,
        init: &'scope I,
        read: &'scope F,
    ) -> Self
    where
        I: Fn() -> S + Sync,
        F: Fn(&mut S, usize) -> R + Sync,
        R: 'scope,
    {
        use std::sync::atomic::Ordering;
        let window = window.max(workers).max(1);
        let state = std::sync::Arc::new(ReaderState {
            ready: std::sync::Mutex::new(std::collections::BTreeMap::new()),
            arrived: std::sync::Condvar::new(),
            taken: std::sync::Mutex::new(0),
            room: std::sync::Condvar::new(),
            next: std::sync::atomic::AtomicUsize::new(0),
            stop: std::sync::atomic::AtomicBool::new(false),
            read_nanos: std::sync::atomic::AtomicU64::new(0),
        });
        let budget = std::sync::Arc::new(ResourceBudget::capture_current());
        let request = std::sync::Arc::new(crate::Cancellation::current());
        let census = crate::p_integral::route_census::Inherited::capture();
        for _ in 0..workers.min(count) {
            let shared = std::sync::Arc::clone(&state);
            let budget = std::sync::Arc::clone(&budget);
            let request = std::sync::Arc::clone(&request);
            std::thread::Builder::new()
                .name("vakint-capture-reader".to_owned())
                .stack_size(stack_bytes())
                .spawn_scoped(scope, move || {
                    budget.run_captured(|| {
                        let mut own: Option<S> = None;
                        loop {
                            if shared.stop.load(Ordering::Relaxed) {
                                break;
                            }
                            let index = shared.next.fetch_add(1, Ordering::Relaxed);
                            if index >= count {
                                break;
                            }
                            {
                                let mut taken =
                                    shared.taken.lock().unwrap_or_else(|p| p.into_inner());
                                while index >= *taken + window
                                    && !shared.stop.load(Ordering::Relaxed)
                                {
                                    taken =
                                        shared.room.wait(taken).unwrap_or_else(|p| p.into_inner());
                                }
                            }
                            if shared.stop.load(Ordering::Relaxed) {
                                break;
                            }
                            let clock = Instant::now();
                            let item =
                                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                    census.run(|| {
                                        let mut work = || read(own.get_or_insert_with(init), index);
                                        match &*request {
                                            Some(request) => request.run(work),
                                            None => work(),
                                        }
                                    })
                                }));
                            shared.read_nanos.fetch_add(
                                u64::try_from(clock.elapsed().as_nanos()).unwrap_or(u64::MAX),
                                Ordering::Relaxed,
                            );
                            shared
                                .ready
                                .lock()
                                .unwrap_or_else(|p| p.into_inner())
                                .insert(index, item);
                            shared.arrived.notify_all();
                        }
                    })
                })
                .expect("spawn a capture reader");
        }
        Self {
            state,
            count,
            position: 0,
        }
    }
}

impl<R> OrderedReader<R> {
    /// Seconds inside `init` and `read` so far, summed over the readers.
    pub(crate) fn read_seconds(&self) -> f64 {
        self.state
            .read_nanos
            .load(std::sync::atomic::Ordering::Relaxed) as f64
            * 1e-9
    }
}

impl<R> Iterator for OrderedReader<R> {
    type Item = R;

    fn next(&mut self) -> Option<R> {
        if self.position >= self.count {
            return None;
        }
        let index = self.position;
        let item = {
            let mut items = self.state.ready.lock().unwrap_or_else(|p| p.into_inner());
            loop {
                if let Some(item) = items.remove(&index) {
                    break item;
                }
                items = self
                    .state
                    .arrived
                    .wait(items)
                    .unwrap_or_else(|p| p.into_inner());
            }
        };
        self.position += 1;
        {
            *self.state.taken.lock().unwrap_or_else(|p| p.into_inner()) = self.position;
            self.state.room.notify_all();
        }
        match item {
            Ok((item, counts)) => {
                crate::p_integral::route_census::merge(&counts);
                Some(item)
            }
            Err(payload) => std::panic::resume_unwind(payload),
        }
    }
}

impl<R> Drop for OrderedReader<R> {
    fn drop(&mut self) {
        self.state
            .stop
            .store(true, std::sync::atomic::Ordering::Relaxed);
        let _taken = self.state.taken.lock().unwrap_or_else(|p| p.into_inner());
        self.state.room.notify_all();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_default_is_sequential_and_plans_nothing() {
        let settings = crate::VakintSettings {
            n_cores: 8,
            ..Default::default()
        };
        assert_eq!(
            settings.p_request_concurrency,
            PRequestConcurrency::sequential()
        );
        assert!(plan(&settings, 100).is_none());
    }

    #[test]
    fn the_sweep_keeps_the_requests_sequential() {
        let mut settings = crate::VakintSettings {
            n_cores: 8,
            p_request_concurrency: PRequestConcurrency::in_flight(4),
            ..Default::default()
        };
        let licensed = plan(&settings, 10).is_some();
        assert_eq!(request_plan(&settings, 10).is_some(), licensed);
        settings.rustred_p_sweep.policy = crate::RustRedPSweepPolicy::WhenRefused;
        assert!(request_plan(&settings, 10).is_none());
        assert_eq!(plan(&settings, 10).is_some(), licensed);
    }

    #[test]
    fn plans_share_the_thread_budget() {
        let shape = |plan: Plan| (plan.in_flight, plan.cores, plan.fixed_threads);
        let plan = |concurrency, cores, jobs| plan_for(concurrency, cores, jobs).map(shape);
        assert_eq!(
            plan(PRequestConcurrency::in_flight(4), 32, 100),
            Some((4, 32, None))
        );
        assert_eq!(
            plan(PRequestConcurrency::in_flight(64), 32, 100),
            Some((32, 32, None))
        );
        assert_eq!(
            plan(PRequestConcurrency::in_flight(8), 32, 3),
            Some((3, 32, None))
        );
        assert_eq!(
            plan(
                PRequestConcurrency::in_flight(8).with_threads_per_request(6),
                32,
                100
            ),
            Some((5, 32, Some(6)))
        );
        assert_eq!(plan(PRequestConcurrency::in_flight(8), 1, 100), None);
        assert_eq!(plan(PRequestConcurrency::in_flight(8), 32, 1), None);
        assert_eq!(
            plan(
                PRequestConcurrency::in_flight(8).with_threads_per_request(32),
                32,
                100
            ),
            None
        );
    }

    #[test]
    fn threads_follow_the_cost_and_never_exceed_the_free_ones() {
        let costs = [100, 50, 10, 1];
        let split = split_threads(&[0, 1, 2, 3], &costs, 32, 32, 161, None);
        assert_eq!(split, vec![20, 10, 1, 1]);
        // A small request started alone takes about its share of all the
        // work, not every free thread; the largest takes at most the cap.
        assert_eq!(split_threads(&[3], &costs, 32, 32, 161, None), vec![1]);
        assert_eq!(
            split_threads(&[0], &costs, 128, 128, 100, None),
            vec![MAX_AUTO_THREADS_PER_REQUEST]
        );
        // Equal requests, as many as free threads: one each.
        assert_eq!(split_threads(&[0; 8], &[5], 8, 64, 40, None), vec![1; 8]);
        // Never more than the free threads.
        for free in 1..=20 {
            let split = split_threads(&[0, 1, 2], &costs, free.max(3), 64, 161, None);
            assert!(split.iter().sum::<usize>() <= free.max(3), "{split:?}");
            assert!(split.iter().all(|&threads| threads >= 1));
        }
        assert_eq!(
            split_threads(&[0, 1], &costs, 12, 32, 161, Some(6)),
            vec![6, 6]
        );
    }

    #[test]
    fn the_round_fits_its_reserves_favouring_the_largest_request() {
        const GIB: u64 = 1 << 30;
        // A reserve of t GiB on t threads for a million entries.
        let plan = plan_for(
            PRequestConcurrency::in_flight(4)
                .with_memory_budget(100 * GIB, 0)
                .with_request_memory_per_input(1 << 10, 1 << 10),
            32,
            10,
        )
        .unwrap();
        let entries = [1 << 20, 1 << 20, 1 << 19, 1 << 18];
        assert_eq!(plan.reserve(entries[0], 1), GIB);
        assert_eq!(plan.reserve(entries[0], 5), 5 * GIB);
        let fit = |round: &[usize], threads: &[usize], room: u64, free: usize| {
            let (mut round, mut threads) = (round.to_vec(), threads.to_vec());
            let deferred = plan.fit_round(&mut round, &mut threads, &entries, room, free);
            (round, threads, deferred)
        };
        // Alone: lowered until it fits.
        assert_eq!(
            fit(&[0], &[16], 4 * GIB + GIB / 2, 16),
            (vec![0], vec![4], vec![])
        );
        // The others go to one thread first; the first keeps its threads.
        assert_eq!(
            fit(&[0, 2, 3], &[10, 4, 2], 11 * GIB, 16),
            (vec![0, 2, 3], vec![10, 1, 1], vec![])
        );
        // Not enough for the first's threads: the largest other is deferred,
        // and the first takes the free threads its reserve allows.
        assert_eq!(
            fit(&[0, 1, 3], &[12, 2, 2], 13 * GIB, 16),
            (vec![0, 3], vec![12, 1], vec![1])
        );
        // Enough room: unchanged.
        assert_eq!(
            fit(&[0, 2], &[20, 6], 64 * GIB, 26),
            (vec![0, 2], vec![20, 6], vec![])
        );
        // A fixed reserve does not depend on the threads: unchanged.
        let fixed = plan_for(
            PRequestConcurrency::in_flight(4).with_memory_budget(100 * GIB, 2 * GIB),
            32,
            10,
        )
        .unwrap();
        let (mut round, mut threads) = (vec![0, 1], vec![16, 8]);
        assert!(
            fixed
                .fit_round(&mut round, &mut threads, &entries, GIB, 24)
                .is_empty()
        );
        assert_eq!(threads, vec![16, 8]);
    }

    #[test]
    fn requests_take_an_explicit_arithmetic_worker_count_at_most() {
        let settings = crate::VakintSettings {
            n_cores: 16,
            ordered_weight_arithmetic: crate::OrderedWeightArithmetic::default().with_threads(16),
            ..Default::default()
        };
        let request = request_settings(&settings, 4);
        assert_eq!(request.n_cores, 4);
        assert_eq!(request.ordered_weight_arithmetic.threads(), Some(4));
        assert!(request.p_request_concurrency.is_sequential());
        let settings = crate::VakintSettings {
            ordered_weight_arithmetic: crate::OrderedWeightArithmetic::default().with_threads(2),
            ..settings
        };
        assert_eq!(
            request_settings(&settings, 4)
                .ordered_weight_arithmetic
                .threads(),
            Some(2)
        );
        let settings = crate::VakintSettings {
            ordered_weight_arithmetic: crate::OrderedWeightArithmetic::default(),
            ..settings
        };
        assert_eq!(
            request_settings(&settings, 4)
                .ordered_weight_arithmetic
                .threads(),
            None
        );
    }

    #[test]
    fn results_come_back_in_request_order_and_stop_after_the_first_failure() {
        let plan = plan_for(PRequestConcurrency::in_flight(4), 4, 40).unwrap();
        let costs: Vec<u64> = (0..40).map(|i| (i * 7 % 11) as u64).collect();
        let started = std::sync::Mutex::new(Vec::new());
        let mut seen = 0;
        let results = run(
            &plan,
            "test",
            &costs,
            &costs,
            |index, threads| {
                assert_eq!(threads, 1);
                started.lock().unwrap().push(index);
                std::thread::sleep(Duration::from_millis(costs[index] % 3));
                index * 2
            },
            |_| false,
            |finished| seen = finished,
        );
        assert_eq!(seen, 40);
        assert_eq!(
            results.into_iter().map(Option::unwrap).collect::<Vec<_>>(),
            (0..40).map(|i| i * 2).collect::<Vec<_>>()
        );
        // The first four started are among the largest.
        let started = started.into_inner().unwrap();
        assert!(started[..4].iter().all(|&i| costs[i] >= 9));

        // Index 5 fails: every index before it runs, none after it is
        // started once the failure is seen.
        let results = run(
            &plan,
            "test",
            &[0; 40],
            &[0; 40],
            |index, _| {
                std::thread::sleep(Duration::from_millis(2));
                if index == 5 { Err(index) } else { Ok(index) }
            },
            |value| value.is_err(),
            |_| {},
        );
        assert!(results[..5].iter().all(|r| matches!(r, Some(Ok(_)))));
        assert!(matches!(results[5], Some(Err(5))));
        assert!(results[12..].iter().all(Option::is_none));
    }

    /// Run `jobs` requests of `entries` input entries each (costs by the same
    /// numbers) under `plan`, each sleeping `millis`; the largest number of
    /// requests in flight at once and the pairs of requests that overlapped.
    fn overlaps(plan: &Plan, entries: &[u64], millis: u64) -> (usize, Vec<(usize, usize)>) {
        let spans = std::sync::Mutex::new(vec![(Instant::now(), Instant::now()); entries.len()]);
        let in_flight = std::sync::atomic::AtomicUsize::new(0);
        let peak = std::sync::atomic::AtomicUsize::new(0);
        run(
            plan,
            "test",
            entries,
            entries,
            |index, _| {
                let start = Instant::now();
                let now = in_flight.fetch_add(1, std::sync::atomic::Ordering::SeqCst) + 1;
                peak.fetch_max(now, std::sync::atomic::Ordering::SeqCst);
                std::thread::sleep(Duration::from_millis(millis));
                in_flight.fetch_sub(1, std::sync::atomic::Ordering::SeqCst);
                spans.lock().unwrap()[index] = (start, Instant::now());
            },
            |_| false,
            |_| {},
        );
        let spans = spans.into_inner().unwrap();
        let mut pairs = Vec::new();
        for a in 0..spans.len() {
            for b in a + 1..spans.len() {
                if spans[a].0 < spans[b].1 && spans[b].0 < spans[a].1 {
                    pairs.push((a, b));
                }
            }
        }
        (peak.into_inner(), pairs)
    }

    #[test]
    fn a_memory_budget_counts_the_reserve_of_every_request_in_flight() {
        const GIB: u64 = 1 << 30;
        // Room for three reserves of 1 GiB above what the process holds now.
        let budget = resident_bytes() + 3 * GIB + GIB / 2;
        let plan = plan_for(
            PRequestConcurrency::in_flight(8).with_memory_budget(budget, GIB),
            8,
            12,
        )
        .unwrap();
        let (peak, _) = overlaps(&plan, &[1; 12], 20);
        assert_eq!(peak, 3);
        // Reserves from the inputs: two requests of 2 GiB never run together
        // within 2.5 GiB, the small ones (the 64 MiB floor) run beside them.
        let budget = resident_bytes() + 2 * GIB + GIB / 2;
        let plan = plan_for(
            PRequestConcurrency::in_flight(4)
                .with_memory_budget(budget, 0)
                .with_request_memory_per_input(1 << 20, 0),
            4,
            10,
        )
        .unwrap();
        let mut entries = vec![2048, 2048];
        entries.extend([1; 8]);
        let (peak, pairs) = overlaps(&plan, &entries, 30);
        assert!(!pairs.contains(&(0, 1)), "{pairs:?}");
        assert!(peak >= 2, "the small requests run beside a large one");
        // A budget below every reserve: one request at a time.
        let plan = plan_for(
            PRequestConcurrency::in_flight(4).with_memory_budget(1, 1),
            4,
            10,
        )
        .unwrap();
        let (peak, pairs) = overlaps(&plan, &[0; 10], 2);
        assert_eq!((peak, pairs.len()), (1, 0));
    }

    #[test]
    fn the_first_failure_in_request_order_wins_over_a_later_panic() {
        let plan = plan_for(PRequestConcurrency::in_flight(3), 3, 8).unwrap();
        // An error before a panic: the error is returned, the panic dropped.
        let results = run(
            &plan,
            "test",
            &[0; 8],
            &[0; 8],
            |index, _| {
                std::thread::sleep(Duration::from_millis(if index == 1 { 20 } else { 1 }));
                match index {
                    1 => Err(index),
                    2 => panic!("request {index}"),
                    _ => Ok(index),
                }
            },
            |value| value.is_err(),
            |_| {},
        );
        assert!(matches!(results[0], Some(Ok(0))));
        assert!(matches!(results[1], Some(Err(1))));
        // A panic before an error: the panic is raised.
        let caught = std::panic::catch_unwind(|| {
            run(
                &plan,
                "test",
                &[0; 8],
                &[0; 8],
                |index, _| {
                    std::thread::sleep(Duration::from_millis(if index == 1 { 20 } else { 1 }));
                    match index {
                        1 => panic!("request {index}"),
                        2 => Err(index),
                        _ => Ok(index),
                    }
                },
                |value: &Result<usize, usize>| value.is_err(),
                |_| {},
            )
        });
        let payload = caught.expect_err("the panic of request 1");
        assert_eq!(
            payload.downcast_ref::<String>().map(String::as_str),
            Some("request 1")
        );
    }

    #[test]
    fn ordered_reading_keeps_the_order_and_stops_when_dropped() {
        for workers in [1, 2, 7] {
            let init = || ();
            let read = |_: &mut (), index: usize| {
                std::thread::sleep(Duration::from_micros(((index * 13) % 5) as u64 * 100));
                index * 3
            };
            let seen = std::thread::scope(|scope| {
                OrderedReader::spawn(scope, 50, workers, 4, &init, &read).collect::<Vec<_>>()
            });
            assert_eq!(seen, (0..50).map(|i| i * 3).collect::<Vec<_>>());
            let read_count = std::sync::atomic::AtomicUsize::new(0);
            let read = |_: &mut (), index: usize| {
                read_count.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                index
            };
            let first = std::thread::scope(|scope| {
                OrderedReader::spawn(scope, 500, workers, 4, &init, &read)
                    .take(10)
                    .collect::<Vec<_>>()
            });
            assert_eq!(first, (0..10).collect::<Vec<_>>());
            // At most the window (and one claimed item per reader) ahead.
            assert!(read_count.into_inner() <= 10 + 4 + workers);
        }
    }

    /// Each reader thread calls `init` once, before its first item, and
    /// keeps its state across its items.
    #[test]
    fn every_reader_has_its_own_state() {
        let inits = std::sync::atomic::AtomicUsize::new(0);
        let init = || {
            inits.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
            (std::thread::current().id(), 0usize)
        };
        let read = |state: &mut (std::thread::ThreadId, usize), index: usize| {
            assert_eq!(state.0, std::thread::current().id());
            state.1 += 1;
            (index, state.1)
        };
        let seen = std::thread::scope(|scope| {
            OrderedReader::spawn(scope, 40, 3, 8, &init, &read).collect::<Vec<_>>()
        });
        assert_eq!(
            seen.iter().map(|(index, _)| *index).collect::<Vec<_>>(),
            (0..40).collect::<Vec<_>>()
        );
        let inits = inits.into_inner();
        assert!((1..=3).contains(&inits));
        // Each reader's first item comes right after its `init`.
        assert_eq!(seen.iter().filter(|(_, nth)| *nth == 1).count(), inits);
    }
}
