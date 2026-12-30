//! Evaluates several samples at once on one thread. Every sample runs in its own coroutine with the unchanged
//! evaluation code; a call of a large f64 program suspends it. When all coroutines wait, the program with the most
//! waiting calls is evaluated for up to `LANES` of them in one pass.
use super::block::{BlockProgram, LANES, Slot};
use crate::utils::F;
use corosensei::{Coroutine, CoroutineResult, Yielder, stack::DefaultStack};
use spenso::algebra::complex::Complex;
use std::cell::{Cell, RefCell};
use std::sync::Arc;
use std::time::{Duration, Instant};

type C = Complex<F<f64>>;

struct Request {
    program: Arc<BlockProgram>,
    params: Vec<C>,
    out: Vec<C>,
}

struct Active {
    yielder: *const Yielder<(), ()>,
    request: Option<Request>,
    /// share of the block evaluation that served the last request
    share: Duration,
    /// time in which this coroutine was suspended, without its shares of the block evaluations
    excluded: Duration,
}

thread_local! {
    static ACTIVE: Cell<*mut Active> = const { Cell::new(std::ptr::null_mut()) };
    static SLOTS: RefCell<Vec<Slot>> = const { RefCell::new(Vec::new()) };
    static STACKS: RefCell<Vec<DefaultStack>> = const { RefCell::new(Vec::new()) };
}

/// Number of coroutines per thread, from GL55_FIBERS (scratch experiment).
pub(crate) fn width() -> usize {
    static WIDTH: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *WIDTH.get_or_init(|| std::env::var("GL55_FIBERS").ok().and_then(|v| v.parse().ok()).unwrap_or(0))
}

pub(crate) fn is_active() -> bool {
    !ACTIVE.get().is_null()
}

/// Suspended time of the running coroutine so far; subtract differences of it from wall-clock intervals.
pub(crate) fn excluded() -> Duration {
    let active = ACTIVE.get();
    if active.is_null() { Duration::ZERO } else { unsafe { (*active).excluded } }
}

/// Suspend the running coroutine until `program` has been evaluated for `params`.
pub(crate) fn request(program: &Arc<BlockProgram>, params: &[C]) -> Option<Vec<C>> {
    let active = ACTIVE.get();
    if active.is_null() {
        return None;
    }
    // SAFETY: `active` points to the state of the coroutine that is running, which outlives the suspension.
    unsafe {
        (*active).request = Some(Request { program: program.clone(), params: params.to_vec(), out: Vec::new() });
        let start = Instant::now();
        (*(*active).yielder).suspend(());
        (*active).excluded += start.elapsed().saturating_sub((*active).share);
        (*active).request.take().map(|r| r.out)
    }
}

/// Scratch experiment (GL55_REPORT): nanoseconds and counts summed over threads.
pub(crate) mod report {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    pub(crate) static BLOCK_NS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static BLOCK_CALLS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static BLOCK_LANES: AtomicU64 = AtomicU64::new(0);
    pub(crate) static BUILD_NS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static SCALAR_NS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static SCALAR_CALLS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static QUAD_NS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static QUAD_CALLS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static BATCH_NS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static POINTS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static DIRECT_NS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static DIRECT_CALLS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static SOCP_NS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static SOCP_CALLS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static SOCP_ITERATIONS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static SOCP_VARIABLES: AtomicU64 = AtomicU64::new(0);
    pub(crate) static SOCP_ROWS: AtomicU64 = AtomicU64::new(0);
    pub(crate) static SOCP_INFEASIBLE: AtomicU64 = AtomicU64::new(0);
    pub(crate) fn add(counter: &AtomicU64, value: u64) {
        counter.fetch_add(value, Relaxed);
    }
    pub(crate) fn print() {
        if std::env::var("GL55_REPORT").is_err() {
            return;
        }
        let g = |c: &AtomicU64| c.load(Relaxed) as f64;
        let n = g(&POINTS).max(1.0);
        eprintln!(
            "GL55 report: points {n} | ms per point: batch {:.3} block {:.3} scalar {:.3} quad and arb {:.3} build {:.3} | per point: block passes {:.2}, lanes per pass {:.2}, scalar calls {:.1}, quad calls {:.2}",
            g(&BATCH_NS) / n / 1e6, g(&BLOCK_NS) / n / 1e6, g(&SCALAR_NS) / n / 1e6, g(&QUAD_NS) / n / 1e6, g(&BUILD_NS) / n / 1e6,
            g(&BLOCK_CALLS) / n, g(&BLOCK_LANES) / g(&BLOCK_CALLS).max(1.0), g(&SCALAR_CALLS) / n, g(&QUAD_CALLS) / n
        );
        let c = g(&SOCP_CALLS).max(1.0);
        eprintln!(
            "GL55 centers: ms per point {:.3} | solves per point {:.2}, infeasible {:.2}; per solve: {:.1} us, iterations {:.1}, variables {:.1}, rows {:.1} | direct: {:.2} per point, {:.1} us each",
            g(&SOCP_NS) / n / 1e6, g(&SOCP_CALLS) / n, g(&SOCP_INFEASIBLE) / n, g(&SOCP_NS) / c / 1e3, g(&SOCP_ITERATIONS) / c, g(&SOCP_VARIABLES) / c, g(&SOCP_ROWS) / c,
            g(&DIRECT_CALLS) / n, g(&DIRECT_NS) / g(&DIRECT_CALLS).max(1.0) / 1e3
        );
    }
}

/// Evaluate `count` items with at most `width` coroutines; `task(fiber, item)` runs on coroutine `fiber`.
pub(crate) fn run<R>(count: usize, width: usize, task: &dyn Fn(usize, usize) -> R) -> Vec<R> {
    let width = width.min(count).max(1);
    let mut results: Vec<Option<R>> = (0..count).map(|_| None).collect();
    let next = Cell::new(0usize);
    let mut states: Vec<Box<Active>> = (0..width)
        .map(|_| {
            Box::new(Active {
                yielder: std::ptr::null(),
                request: None,
                share: Duration::ZERO,
                excluded: Duration::ZERO,
            })
        })
        .collect();
    let results_pointer = results.as_mut_ptr();
    let mut fibers: Vec<Coroutine<(), (), (), DefaultStack>> = Vec::with_capacity(width);
    for (fiber, state) in states.iter_mut().enumerate() {
        let state: *mut Active = &mut **state;
        let stack = STACKS
            .with_borrow_mut(Vec::pop)
            .unwrap_or_else(|| DefaultStack::new(16 << 20).expect("coroutine stack"));
        let next = &next as *const Cell<usize>;
        let body = move |yielder: &Yielder<(), ()>, _: ()| unsafe {
            (*state).yielder = yielder;
            loop {
                let item = (*next).get();
                if item >= count {
                    break;
                }
                (*next).set(item + 1);
                (*state).excluded = Duration::ZERO;
                let result = task(fiber, item);
                *results_pointer.add(item) = Some(result);
            }
        };
        // SAFETY: all coroutines are finished before this function returns, so the borrowed data outlives them.
        let body: Box<dyn FnOnce(&Yielder<(), ()>, ())> = Box::new(body);
        let body: Box<dyn FnOnce(&Yielder<(), ()>, ()) + 'static> = unsafe { std::mem::transmute(body) };
        fibers.push(Coroutine::with_stack(stack, move |y: &Yielder<(), ()>, i: ()| body(y, i)));
    }
    let mut ready: Vec<usize> = (0..width).rev().collect();
    let mut waiting: Vec<(*const BlockProgram, Vec<usize>)> = Vec::new();
    let mut live = width;
    loop {
        while let Some(f) = ready.pop() {
            ACTIVE.set(&mut *states[f]);
            let outcome = fibers[f].resume(());
            ACTIVE.set(std::ptr::null_mut());
            match outcome {
                CoroutineResult::Yield(()) => {
                    let key = Arc::as_ptr(&states[f].request.as_ref().expect("suspended on a request").program);
                    match waiting.iter_mut().find(|(k, _)| *k == key) {
                        Some((_, v)) => v.push(f),
                        None => waiting.push((key, vec![f])),
                    }
                }
                CoroutineResult::Return(()) => live -= 1,
            }
        }
        if live == 0 {
            break;
        }
        let best = (0..waiting.len()).max_by_key(|&i| waiting[i].1.len()).expect("live coroutines wait");
        let group = &mut waiting[best].1;
        let take = if group.len() >= LANES { group.len() / LANES * LANES } else { group.len() };
        let chosen: Vec<usize> = group.drain(..take).collect();
        if group.is_empty() {
            waiting.swap_remove(best);
        }
        for lanes in chosen.chunks(LANES) {
            let start = Instant::now();
            let mut requests: Vec<Request> =
                lanes.iter().map(|&f| states[f].request.take().expect("waiting request")).collect();
            let program = requests[0].program.clone();
            let mut outs: Vec<Vec<C>> = vec![Vec::new(); lanes.len()];
            {
                let params: Vec<&[C]> = requests.iter().map(|r| r.params.as_slice()).collect();
                SLOTS.with_borrow_mut(|slots| program.evaluate(slots, &params, |l, _, value| outs[l].push(value)));
            }
            let elapsed = start.elapsed();
            for ((&f, mut r), out) in lanes.iter().zip(requests.drain(..)).zip(outs) {
                r.out = out;
                states[f].request = Some(r);
                states[f].share = elapsed / lanes.len() as u32;
            }
            report::add(&report::BLOCK_NS, elapsed.as_nanos() as u64);
            report::add(&report::BLOCK_CALLS, 1);
            report::add(&report::BLOCK_LANES, lanes.len() as u64);
        }
        ready.extend(chosen.into_iter().rev());
    }
    for fiber in fibers {
        STACKS.with_borrow_mut(|s| s.push(fiber.into_stack()));
    }
    results.into_iter().map(|r| r.expect("every item was evaluated")).collect()
}
