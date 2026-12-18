//! Evaluation of compiled programs at four points per call.
//!
//! An assembly library may hold a second entry point which evaluates the
//! program at [`LANES`] points with AVX2 instructions. Large programs are
//! limited by the fetch of their instructions, so the second entry point costs
//! little more than the first one while it serves four points.
//!
//! The points of one draw are evaluated one after the other by code which
//! needs each result at once. A [`LaneBatchScope`] therefore first runs the
//! points of a draw in a recording pass: every leaf program of an evaluator
//! stack returns zeros, and those with a four-point entry point remember their
//! arguments. The first call of the evaluation proper which finds no result
//! evaluates the program for its point together with the recorded arguments,
//! and later calls find their results among the computed ones. A result is only
//! used for arguments which agree bit for bit with the recorded ones; any other
//! call is evaluated alone. Recorded arguments which the evaluation never asks
//! for only cost their evaluation.
//!
//! The evaluation proper visits the programs of a draw in turn, once per
//! channel and rotation, and a large program is evicted from the caches by the
//! others before its next call. That first call therefore evaluates every
//! recorded argument of the program in back-to-back calls of the four-point
//! entry point, while its instructions stay in the caches. A last recorded
//! argument without partners stays recorded, and its own call evaluates it
//! alone. Setting `GAMMALOOP_LANE_BATCH_FLUSH` to `0`, `off` or `false` limits
//! that first call to one call of the entry point, the point and up to three
//! recorded arguments, for comparisons.
//!
//! When the evaluation proper calls a program with its recorded arguments in
//! the recorded order, both flushes evaluate the same points in the same calls
//! of the entry point, at the same lanes, and the same points alone, so their
//! results agree bit for bit. Other sequences of calls, out of the recorded
//! order, repeated more often than recorded or not recorded at all, may be
//! grouped differently: the flush groups the recorded arguments up front, in
//! their recorded order, instead of waiting for such calls to join them. Such a
//! call may then be evaluated alone where it would otherwise have joined
//! recorded partners, or another point may be the one left alone.
//!
//! Only the leaf programs of evaluator stacks, whose values the integrand
//! combines into its result, take part in the recording pass. Every other
//! program, such as those of shell parameters, of the derivatives of threshold
//! solutions or of threshold helpers, evaluates its true value while
//! recording. Their values may decide which leaf programs run and at which
//! arguments, so the recording pass meets the leaf programs where the
//! evaluation proper does, as far as their arguments do not depend on other
//! leaf values. Values computed while recording never leave the pass.

#[cfg(target_arch = "x86_64")]
use std::arch::is_x86_feature_detected;
use std::cell::Cell;
use std::collections::VecDeque;
use std::env;
use std::path::PathBuf;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering};

use spenso::algebra::complex::Complex;
use spenso::algebra::complex::symbolica_traits::CompiledComplexEvaluatorSpenso;
use symbolica::evaluate::{CompiledCode, EvaluatorLoader};

use super::axis_program::HAS_ELF_SYSV_X64;
pub(crate) use super::axis_program::LANES;
use super::floating_point_environment::FloatingPointEnvironment;

/// Suffix of the name of the four-point entry point.
pub(crate) const BATCH_SUFFIX: &str = "_batch4";
/// Smallest program, in AVX2 instructions, which gets a four-point entry
/// point. Four points per call pay off once one call no longer runs from the
/// caches near the core. Below, the recording pass which gathers the points and
/// the larger code cost more than they save: at NNLO, programs of up to 270 000
/// instructions ran no faster, and N3LO evaluators of up to 80 000 slowed down a
/// draw. Tests batch every program.
pub(crate) const MIN_INSTRUCTIONS: usize = if cfg!(test) { 0 } else { 300_000 };
/// Recorded arguments and results kept per program, which bounds the memory
/// of a queue. Calls beyond it are evaluated alone. A four-loop integrand
/// evaluates a leaf program once per LMB channel and stability rotation, which
/// exceeded 256 calls per draw: 4096 cover 1024 channels at four rotations, for
/// a few MiB of arguments.
const MAX_PENDING: usize = 4096;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mode {
    Off,
    Record,
    Replay,
}

/// Identifiers of scopes, shared by all threads, so that a queue which moves
/// to another thread never takes a scope there for its last one. Starts at 1,
/// as 0 marks the absence of a scope; a `u64` does not wrap within the
/// lifetime of a process.
static NEXT_EPOCH: AtomicU64 = AtomicU64::new(1);

thread_local! {
    static MODE: Cell<Mode> = const { Cell::new(Mode::Off) };
    /// Identifies the active scope of this thread, unique within the process,
    /// or 0 without one. Queues forget the calls of other scopes when they
    /// meet it.
    static ACTIVE_EPOCH: Cell<u64> = const { Cell::new(0) };
    static STATISTICS: Cell<Statistics> = const { Cell::new(Statistics::new()) };
}

#[cfg(test)]
thread_local! {
    /// Calls of four-point entry points by the scopes which this thread ended.
    static BATCHES_IN_TESTS: Cell<u64> = const { Cell::new(0) };
}

/// Calls of four-point entry points by the scopes which this thread ended.
#[cfg(test)]
pub(crate) fn batches_in_tests() -> u64 {
    BATCHES_IN_TESTS.with(Cell::get)
}

/// Calls of compiled programs within one scope.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Statistics {
    /// Arguments remembered by the recording pass.
    recorded: u64,
    /// Calls of the four-point entry point.
    batches: u64,
    /// Points evaluated by those calls, padding excluded.
    batched_points: u64,
    /// Calls answered by a result computed in an earlier batch.
    reused: u64,
    /// Calls evaluated alone, for want of recorded partners.
    alone: u64,
}

impl Statistics {
    const fn new() -> Self {
        Self {
            recorded: 0,
            batches: 0,
            batched_points: 0,
            reused: 0,
            alone: 0,
        }
    }

    fn update(update: impl FnOnce(&mut Self)) {
        STATISTICS.with(|statistics| {
            let mut current = statistics.get();
            update(&mut current);
            statistics.set(current);
        });
    }
}

fn mode() -> Mode {
    MODE.with(Cell::get)
}

/// Whether the current thread runs a recording pass, in which every leaf
/// program of an evaluator stack returns zeros.
pub(crate) fn is_recording() -> bool {
    mode() == Mode::Record
}

fn active_epoch() -> u64 {
    ACTIVE_EPOCH.with(Cell::get)
}

/// Whether this process may evaluate four points per call: the target
/// assembles the generated four-point code, the processor supports AVX2 and
/// FMA, and `GAMMALOOP_LANE_BATCH` does not turn it off.
pub(crate) fn is_supported() -> bool {
    static SUPPORTED: OnceLock<bool> = OnceLock::new();
    *SUPPORTED.get_or_init(|| {
        HAS_ELF_SYSV_X64
            && is_requested(env::var("GAMMALOOP_LANE_BATCH").ok().as_deref())
            && has_avx2_fma()
    })
}

/// Whether a value of `GAMMALOOP_LANE_BATCH` asks for four points per call:
/// any value but `0`, `off` or `false`, in any case, and no value at all.
fn is_requested(value: Option<&str>) -> bool {
    value.is_none_or(|value| {
        !matches!(
            value.trim().to_ascii_lowercase().as_str(),
            "0" | "off" | "false"
        )
    })
}

/// How many recorded arguments a call evaluates when it finds no result.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Flush {
    /// One call of the four-point entry point: the point of the call and up to
    /// three recorded arguments.
    OneBatch,
    /// Every recorded argument, in back-to-back calls of the four-point entry
    /// point, while the instructions of the program stay in the caches. A last
    /// argument without partners waits for its own call, as with
    /// [`Flush::OneBatch`].
    #[default]
    AllPending,
}

impl Flush {
    /// The flush of this process: [`Flush::AllPending`], unless
    /// `GAMMALOOP_LANE_BATCH_FLUSH` turns it off.
    fn configured() -> Self {
        static FLUSH: OnceLock<Flush> = OnceLock::new();
        *FLUSH.get_or_init(|| {
            if is_requested(env::var("GAMMALOOP_LANE_BATCH_FLUSH").ok().as_deref()) {
                Self::AllPending
            } else {
                Self::OneBatch
            }
        })
    }
}

#[cfg(target_arch = "x86_64")]
fn has_avx2_fma() -> bool {
    is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma")
}

#[cfg(not(target_arch = "x86_64"))]
fn has_avx2_fma() -> bool {
    false
}

/// Evaluation of the points of one draw in common calls. Only one scope is
/// active per thread; it ends when dropped, also while unwinding.
pub(crate) struct LaneBatchScope(());

impl LaneBatchScope {
    /// A new scope, unless batching is unsupported or a scope is active
    /// already. Callers only open one for an integrand with a four-point entry
    /// point; otherwise its recording pass would only cost time.
    pub(crate) fn open() -> Option<Self> {
        is_supported().then(Self::begin).flatten()
    }

    /// A new scope, unless a scope is active already.
    pub(super) fn begin() -> Option<Self> {
        if mode() != Mode::Off {
            return None;
        }
        let epoch = NEXT_EPOCH.fetch_add(1, Ordering::Relaxed);
        ACTIVE_EPOCH.with(|active| active.set(epoch));
        MODE.with(|mode| mode.set(Mode::Replay));
        Some(Self(()))
    }

    /// Run `record` in the recording pass, in which leaf programs return zeros
    /// and remember their arguments. The scope returns to the evaluation proper
    /// afterwards, also when `record` panics.
    pub(crate) fn record<R>(&self, record: impl FnOnce() -> R) -> R {
        struct Restore;
        impl Drop for Restore {
            fn drop(&mut self) {
                MODE.with(|mode| mode.set(Mode::Replay));
            }
        }
        MODE.with(|mode| mode.set(Mode::Record));
        let _restore = Restore;
        record()
    }
}

impl Drop for LaneBatchScope {
    fn drop(&mut self) {
        let statistics = STATISTICS.with(|statistics| statistics.replace(Statistics::new()));
        crate::debug_tags!(#integration, #profile;
            recorded = statistics.recorded,
            batches = statistics.batches,
            batched_points = statistics.batched_points,
            reused = statistics.reused,
            alone = statistics.alone,
            "Compiled programs evaluated four points per call"
        );
        #[cfg(test)]
        BATCHES_IN_TESTS.with(|batches| batches.set(batches.get() + statistics.batches));
        MODE.with(|mode| mode.set(Mode::Off));
        ACTIVE_EPOCH.with(|active| active.set(0));
    }
}

/// Library and function name of a compiled program, as stored in its artifact.
/// The artifact must hold nothing else.
fn library_location(code: &CompiledCode<Complex<f64>>) -> Option<(PathBuf, String)> {
    let config = bincode::config::standard();
    let bytes = bincode::encode_to_vec(code, config).ok()?;
    let (location, consumed) = bincode::decode_from_slice(&bytes, config).ok()?;
    (consumed == bytes.len()).then_some(location)
}

/// Arguments of one point and the results computed for them.
#[derive(Debug, Default)]
struct Entry {
    key: u64,
    params: Vec<Complex<f64>>,
    out: Vec<Complex<f64>>,
}

/// The four-point entry point of an assembly library and its staging buffers.
#[derive(Clone, Debug)]
struct Kernel {
    evaluator: CompiledComplexEvaluatorSpenso,
    input_len: usize,
    output_len: usize,
    params: Vec<Complex<f64>>,
    out: Vec<Complex<f64>>,
}

impl Kernel {
    /// Evaluate the program at up to four points. Missing points repeat the first.
    ///
    /// # Panics
    /// Panics without points, with more than [`LANES`] of them, or if their
    /// lengths differ from those of the program.
    fn evaluate(&mut self, params: &[&[Complex<f64>]], out: &mut [&mut [Complex<f64>]]) {
        assert!((1..=LANES).contains(&params.len()) && params.len() == out.len());
        let (input_len, output_len) = (self.input_len, self.output_len);
        for lane in 0..LANES {
            let point = params.get(lane).unwrap_or(&params[0]);
            self.params[lane * input_len..(lane + 1) * input_len].copy_from_slice(point);
        }
        self.evaluator.evaluate(&self.params, &mut self.out);
        for (lane, out) in out.iter_mut().enumerate() {
            out.copy_from_slice(&self.out[lane * output_len..(lane + 1) * output_len]);
        }
    }
}

/// A call of the evaluation proper: the point of the program and the values
/// it returns.
#[derive(Debug)]
struct Call<'a> {
    params: &'a [Complex<f64>],
    out: &'a mut [Complex<f64>],
}

/// Calls of the current scope which wait for the kernel, and results which
/// wait for their calls.
#[derive(Debug, Default)]
struct Queue {
    flush: Flush,
    epoch: u64,
    /// Recorded arguments in the order of the recording pass, which the
    /// evaluation proper mostly follows.
    pending: VecDeque<Entry>,
    /// Computed results in the order of the recording pass, so that a call of
    /// the evaluation proper mostly finds its result at the front. They all
    /// come from `pending`.
    ready: VecDeque<Entry>,
    /// Entries of earlier calls, whose buffers are reused. A new entry is only
    /// made when none is spare, so the three lists together hold at most
    /// [`MAX_PENDING`] entries.
    spare: Vec<Entry>,
}

impl Queue {
    fn new(flush: Flush) -> Self {
        Self {
            flush,
            ..Self::default()
        }
    }

    /// Forget the calls of earlier scopes.
    fn sync(&mut self) {
        let epoch = active_epoch();
        if self.epoch != epoch {
            self.epoch = epoch;
            self.spare.extend(self.pending.drain(..));
            self.spare.extend(self.ready.drain(..));
        }
    }

    /// Remember the arguments of a call of the recording pass, unless
    /// [`MAX_PENDING`] arguments and results wait already.
    fn record(&mut self, params: &[Complex<f64>]) {
        self.sync();
        if self.pending.len() + self.ready.len() < MAX_PENDING {
            let mut entry = self.spare.pop().unwrap_or_default();
            entry.key = key(params);
            entry.params.clear();
            entry.params.extend_from_slice(params);
            self.pending.push_back(entry);
            Statistics::update(|statistics| statistics.recorded += 1);
        }
    }

    /// Serve a call of the evaluation proper, from a result computed earlier or
    /// by `evaluate` together with recorded partners, as many as the flush of
    /// the queue asks for. `evaluate` computes up to [`LANES`] points of
    /// `output_len` values each. Returns whether `out` holds the result;
    /// without partners, the caller evaluates the point.
    fn replay(
        &mut self,
        params: &[Complex<f64>],
        out: &mut [Complex<f64>],
        output_len: usize,
        mut evaluate: impl FnMut(&[&[Complex<f64>]], &mut [&mut [Complex<f64>]]),
    ) -> bool {
        self.sync();
        let key = key(params);
        let matches = |entry: &Entry| entry.key == key && same_bits(&entry.params, params);
        if let Some(entry) = take_first(&mut self.ready, matches) {
            out.copy_from_slice(&entry.out);
            self.spare.push(entry);
            Statistics::update(|statistics| statistics.reused += 1);
            return true;
        }
        // This point is evaluated now, whether or not it was recorded.
        if let Some(entry) = take_first(&mut self.pending, matches) {
            self.spare.push(entry);
        }
        if self.pending.is_empty() {
            Statistics::update(|statistics| statistics.alone += 1);
            return false;
        }
        self.evaluate_batch(Some(Call { params, out }), output_len, &mut evaluate);
        if self.flush == Flush::AllPending {
            // A last argument without partners waits for its own call, which
            // evaluates it alone, as one batch at a time would.
            while self.pending.len() > 1 {
                self.evaluate_batch(None, output_len, &mut evaluate);
            }
        }
        true
    }

    /// Evaluate the point of `call`, if any, together with the next recorded
    /// arguments, [`LANES`] points at most, and keep the results of the
    /// recorded ones in `ready`. They join it only once computed, so a panic of
    /// `evaluate` leaves no results behind which it did not compute.
    ///
    /// # Panics
    /// Panics without a call or recorded arguments, or if `evaluate` panics.
    fn evaluate_batch(
        &mut self,
        call: Option<Call<'_>>,
        output_len: usize,
        evaluate: &mut impl FnMut(&[&[Complex<f64>]], &mut [&mut [Complex<f64>]]),
    ) {
        let partners = self.pending.len().min(LANES - usize::from(call.is_some()));
        let mut batch = self.pending.drain(..partners).collect::<Vec<_>>();
        let mut points = Vec::with_capacity(LANES);
        let mut results = Vec::with_capacity(LANES);
        if let Some(Call { params, out }) = call {
            points.push(params);
            results.push(out);
        }
        for Entry { params, out, .. } in &mut batch {
            out.resize(output_len, Complex::default());
            points.push(params.as_slice());
            results.push(out.as_mut_slice());
        }
        let evaluated = points.len() as u64;
        evaluate(&points, &mut results);
        Statistics::update(|statistics| {
            statistics.batches += 1;
            statistics.batched_points += evaluated;
        });
        self.ready.extend(batch);
    }
}

/// Remove the first entry of `entries` which `matches`. The evaluation proper
/// mostly follows the recording pass, which finds the entry at the front.
fn take_first(entries: &mut VecDeque<Entry>, matches: impl Fn(&Entry) -> bool) -> Option<Entry> {
    let position = entries.iter().position(matches)?;
    entries.remove(position)
}

/// The four-point entry point of an assembly library and the calls of the
/// current scope.
#[derive(Debug)]
pub(crate) struct BatchKernel {
    kernel: Kernel,
    queue: Queue,
}

impl Clone for BatchKernel {
    fn clone(&self) -> Self {
        Self {
            kernel: self.kernel.clone(),
            queue: Queue::new(self.queue.flush),
        }
    }
}

impl BatchKernel {
    /// The four-point entry point next to `code`, if the library has one, this
    /// process can call it and it takes whole points of `output_len` outputs.
    /// Libraries without one, such as those of older states, keep evaluating
    /// one point per call.
    pub(crate) fn load(code: &CompiledCode<Complex<f64>>, output_len: usize) -> Option<Self> {
        if !is_supported() {
            return None;
        }
        let (path, function_name) = library_location(code)?;
        let name = format!("{function_name}{BATCH_SUFFIX}");
        let evaluator = FloatingPointEnvironment::preserve_across(|| {
            CompiledComplexEvaluatorSpenso::load_with_settings(&path, &name, ())
        })
        .inspect_err(|reason| {
            crate::debug_tags!(#integration, #inspect;
                reason = %reason,
                "Compiled program evaluates one point per call"
            );
        })
        .ok()?;
        let (lane_inputs, lane_outputs) = (evaluator.get_input_len(), evaluator.get_output_len());
        if !lane_inputs.is_multiple_of(LANES) || lane_outputs != LANES * output_len {
            crate::debug_tags!(#integration, #inspect;
                lane_inputs, lane_outputs, output_len,
                "Compiled program evaluates one point per call: its four-point entry point does not take whole points"
            );
            return None;
        }
        let input_len = lane_inputs / LANES;
        Some(Self {
            kernel: Kernel {
                evaluator,
                input_len,
                output_len,
                params: vec![Complex::default(); lane_inputs],
                out: vec![Complex::default(); lane_outputs],
            },
            queue: Queue::new(Flush::configured()),
        })
    }

    /// Evaluate the program at up to four points. Missing points repeat the first.
    ///
    /// # Panics
    /// Panics without points, with more than [`LANES`] of them, or if their
    /// lengths differ from those of the program.
    pub(crate) fn evaluate(&mut self, params: &[&[Complex<f64>]], out: &mut [&mut [Complex<f64>]]) {
        self.kernel.evaluate(params, out);
    }

    /// Serve one call of a leaf program under the current scope. Returns
    /// whether `out` holds the result, which is always the case while
    /// recording: it is then zero.
    pub(crate) fn intercept(&mut self, params: &[Complex<f64>], out: &mut [Complex<f64>]) -> bool {
        match mode() {
            Mode::Off => false,
            Mode::Record => {
                self.queue.record(params);
                out.fill(Complex::default());
                true
            }
            Mode::Replay => {
                let kernel = &mut self.kernel;
                self.queue
                    .replay(params, out, kernel.output_len, |points, results| {
                        kernel.evaluate(points, results);
                    })
            }
        }
    }
}

fn same_bits(left: &[Complex<f64>], right: &[Complex<f64>]) -> bool {
    left.len() == right.len()
        && left.iter().zip(right).all(|(left, right)| {
            left.re.to_bits() == right.re.to_bits() && left.im.to_bits() == right.im.to_bits()
        })
}

fn key(params: &[Complex<f64>]) -> u64 {
    params.iter().fold(params.len() as u64, |key, value| {
        [value.re.to_bits(), value.im.to_bits()]
            .into_iter()
            .fold(key, |key, bits| {
                (key.rotate_left(5) ^ bits).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95)
            })
    })
}

#[cfg(test)]
mod tests {
    use std::panic::{self, AssertUnwindSafe};
    use std::thread;

    use super::*;

    fn point(values: &[f64]) -> Vec<Complex<f64>> {
        values
            .iter()
            .map(|&value| Complex::new(value, -value))
            .collect()
    }

    /// A program of two outputs, the sum of the inputs and their count, which
    /// counts its calls and the points they evaluate.
    #[derive(Default)]
    struct Fake {
        calls: usize,
        points: usize,
        /// Points of each call.
        lanes: Vec<usize>,
    }

    impl Fake {
        fn evaluate(&mut self, params: &[&[Complex<f64>]], out: &mut [&mut [Complex<f64>]]) {
            assert!((1..=LANES).contains(&params.len()) && params.len() == out.len());
            self.calls += 1;
            self.points += params.len();
            self.lanes.push(params.len());
            for (params, out) in params.iter().zip(out.iter_mut()) {
                let sum = params
                    .iter()
                    .fold(Complex::new(0.0, 0.0), |sum, value| sum + *value);
                out.copy_from_slice(&[sum, Complex::new(params.len() as f64, 0.0)]);
            }
        }
    }

    fn replay(
        queue: &mut Queue,
        fake: &mut Fake,
        params: &[Complex<f64>],
    ) -> Option<[Complex<f64>; 2]> {
        let mut out = [Complex::new(f64::NAN, f64::NAN); 2];
        queue
            .replay(params, &mut out, 2, |points, results| {
                fake.evaluate(points, results);
            })
            .then_some(out)
    }

    fn expected(params: &[Complex<f64>]) -> [Complex<f64>; 2] {
        let mut out = [Complex::new(0.0, 0.0); 2];
        Fake::default().evaluate(&[params], &mut [&mut out]);
        out
    }

    /// The bits of `values`, which tell zeros of either sign and NaNs apart.
    fn bits(values: &[Complex<f64>]) -> Vec<[u64; 2]> {
        values
            .iter()
            .map(|value| [value.re.to_bits(), value.im.to_bits()])
            .collect()
    }

    /// Whether the front of the results waits for `params`.
    fn ready_front_is(queue: &Queue, params: &[Complex<f64>]) -> bool {
        queue
            .ready
            .front()
            .is_some_and(|entry| same_bits(&entry.params, params))
    }

    /// Whether a result for `params` waits among the computed ones.
    fn is_ready(queue: &Queue, params: &[Complex<f64>]) -> bool {
        queue
            .ready
            .iter()
            .any(|entry| same_bits(&entry.params, params))
    }

    /// Entries which the queue holds, whose number [`MAX_PENDING`] bounds.
    fn entries(queue: &Queue) -> usize {
        queue.pending.len() + queue.ready.len() + queue.spare.len()
    }

    /// The statistics of the active scope.
    fn statistics() -> Statistics {
        STATISTICS.with(Cell::get)
    }

    /// `x² - 1` for each component, as a four-point entry point computes it:
    /// with fused multiply-adds, rounded once.
    fn fused(params: &[Complex<f64>]) -> Vec<Complex<f64>> {
        params
            .iter()
            .map(|value| {
                Complex::new(
                    value.re.mul_add(value.re, -1.0),
                    value.im.mul_add(value.im, -1.0),
                )
            })
            .collect()
    }

    /// `x² - 1` for each component, as a program of one point computes it:
    /// rounded after the product and after the difference.
    fn unfused(params: &[Complex<f64>]) -> Vec<Complex<f64>> {
        params
            .iter()
            .map(|value| Complex::new(value.re * value.re - 1.0, value.im * value.im - 1.0))
            .collect()
    }

    /// A point close to one, at which the fused and unfused values differ for
    /// small positive `index`.
    fn distinguishable_point(index: usize) -> Vec<Complex<f64>> {
        point(&[1.0 + index as f64 * 2f64.powi(-30)])
    }

    /// Record `count` points whose fused and unfused values differ in a new
    /// scope, then call them in the recorded order with the flush `flush`.
    /// Returns the bits of each value, from the four-point entry point or
    /// evaluated alone, the points per call of the entry point and the
    /// statistics of the scope.
    fn replay_in_recorded_order(
        flush: Flush,
        count: usize,
    ) -> (Vec<Vec<[u64; 2]>>, Vec<usize>, Statistics) {
        let points = (1..=count).map(distinguishable_point).collect::<Vec<_>>();
        for point in &points {
            assert_ne!(bits(&fused(point)), bits(&unfused(point)), "{point:?}");
        }
        let scope = LaneBatchScope::begin().expect("no scope is active");
        let mut queue = Queue::new(flush);
        scope.record(|| points.iter().for_each(|point| queue.record(point)));
        let mut lanes = Vec::new();
        let values = points
            .iter()
            .map(|point| {
                let mut out = vec![Complex::new(f64::NAN, f64::NAN)];
                let served = queue.replay(point, &mut out, 1, |points, results| {
                    lanes.push(points.len());
                    for (point, out) in points.iter().zip(results.iter_mut()) {
                        out.copy_from_slice(&fused(point));
                    }
                });
                bits(&if served { out } else { unfused(point) })
            })
            .collect();
        assert!(queue.pending.is_empty() && queue.ready.is_empty());
        let statistics = statistics();
        drop(scope);
        (values, lanes, statistics)
    }

    /// Record `recorded` in a new scope, then serve the calls of `calls`
    /// with the flush `flush`. Returns the value of each call, evaluated
    /// alone if the queue does not serve it, and the points per call of the
    /// four-point entry point.
    fn serve_in_scope(
        flush: Flush,
        recorded: &[Vec<Complex<f64>>],
        calls: &[Vec<Complex<f64>>],
    ) -> (Vec<Vec<[u64; 2]>>, Vec<usize>) {
        let scope = LaneBatchScope::begin().expect("no scope is active");
        let mut queue = Queue::new(flush);
        scope.record(|| recorded.iter().for_each(|point| queue.record(point)));
        let mut fake = Fake::default();
        let values = calls
            .iter()
            .map(|call| {
                let value = replay(&mut queue, &mut fake, call).unwrap_or_else(|| expected(call));
                assert_eq!(bits(&value), bits(&expected(call)), "{call:?}");
                bits(&value)
            })
            .collect();
        (values, fake.lanes)
    }

    #[test]
    fn lane_batch_variable_is_read_without_regard_to_case() {
        for value in ["0", "off", "OFF", " Off ", "false", "FALSE", "False\n"] {
            assert!(!is_requested(Some(value)), "{value:?}");
        }
        for value in ["1", "on", "ON", "true", "", "yes"] {
            assert!(is_requested(Some(value)), "{value:?}");
        }
        assert!(is_requested(None));
    }

    #[test]
    fn arguments_agree_only_bit_for_bit() {
        let positive = [Complex::new(0.0, 1.0)];
        let negative = [Complex::new(-0.0, 1.0)];
        assert!(!same_bits(&positive, &negative));
        assert_ne!(key(&positive), key(&negative));
        let nan = [Complex::new(f64::NAN, 0.0)];
        assert!(same_bits(&nan, &nan));
        assert_eq!(key(&nan), key(&nan));
        let other_nan = [Complex::new(f64::from_bits(f64::NAN.to_bits() | 1), 0.0)];
        assert!(!same_bits(&nan, &other_nan));
        assert!(!same_bits(&positive, &[positive[0], positive[0]]));
        assert_ne!(key(&[]), key(&[Complex::new(0.0, 0.0)]));
        assert!(same_bits(&point(&[1.5, 2.5]), &point(&[1.5, 2.5])));
    }

    #[test]
    fn recording_keeps_a_bounded_number_of_arguments() {
        let scope = LaneBatchScope::begin().expect("no scope is active");
        let mut queue = Queue::new(Flush::OneBatch);
        scope.record(|| {
            for index in 0..MAX_PENDING + 10 {
                queue.record(&point(&[index as f64]));
            }
        });
        assert_eq!(queue.pending.len(), MAX_PENDING);
        let mut fake = Fake::default();
        // An argument beyond the cap is evaluated, together with recorded ones.
        let late = point(&[(MAX_PENDING + 5) as f64]);
        assert_eq!(replay(&mut queue, &mut fake, &late), Some(expected(&late)));
        assert_eq!(fake.points, LANES);
        assert_eq!(queue.pending.len(), MAX_PENDING - (LANES - 1));
    }

    #[test]
    fn a_flush_keeps_a_bounded_number_of_results() {
        let scope = LaneBatchScope::begin().expect("no scope is active");
        let mut queue = Queue::new(Flush::AllPending);
        scope.record(|| {
            for index in 0..MAX_PENDING + 10 {
                queue.record(&point(&[index as f64]));
            }
        });
        let mut fake = Fake::default();
        let late = point(&[(MAX_PENDING + 5) as f64]);
        assert_eq!(replay(&mut queue, &mut fake, &late), Some(expected(&late)));
        // The call takes three partners along, and the flush every other
        // recorded argument but the last one, which has no partner left.
        assert_eq!((MAX_PENDING + 1) % LANES, 1);
        assert_eq!(fake.points, MAX_PENDING);
        assert_eq!(fake.calls, MAX_PENDING / LANES);
        assert_eq!(queue.pending.len(), 1);
        assert_eq!(queue.ready.len(), MAX_PENDING - 1);
        assert_eq!(entries(&queue), MAX_PENDING);
    }

    #[test]
    fn a_flush_evaluates_every_recorded_argument_at_the_first_call() {
        // The last call of the entry point evaluates two to four points; a last
        // argument without partner, and a single recorded argument, wait for
        // their own calls, which evaluate them alone.
        for recorded in 1..=LANES + 5 {
            let scope = LaneBatchScope::begin().expect("no scope is active");
            let points = (0..recorded)
                .map(|index| point(&[index as f64, 0.5]))
                .collect::<Vec<_>>();
            let mut queue = Queue::new(Flush::AllPending);
            scope.record(|| points.iter().for_each(|point| queue.record(point)));
            let mut fake = Fake::default();
            let first = replay(&mut queue, &mut fake, &points[0]);
            if recorded == 1 {
                // Without partners, the point is evaluated alone.
                assert_eq!((first, fake.calls), (None, 0));
                continue;
            }
            assert_eq!(first, Some(expected(&points[0])));
            let alone = recorded % LANES == 1;
            assert_eq!(queue.pending.len(), usize::from(alone));
            let mut lanes = vec![LANES; recorded / LANES];
            if recorded % LANES > 1 {
                lanes.push(recorded % LANES);
            }
            assert_eq!(fake.lanes, lanes, "{recorded} recorded arguments");
            // Every later call finds its result at the front, but that of a
            // last argument without partner.
            let served = recorded - usize::from(alone);
            for point in &points[1..served] {
                assert!(ready_front_is(&queue, point));
                assert_eq!(replay(&mut queue, &mut fake, point), Some(expected(point)));
            }
            if alone {
                assert_eq!(replay(&mut queue, &mut fake, &points[served]), None);
            }
            assert_eq!(fake.calls, lanes.len());
            assert!(queue.pending.is_empty() && queue.ready.is_empty());
            drop(scope);
        }
    }

    #[test]
    fn a_flush_serves_calls_out_of_order_and_evaluates_others_alone() {
        let scope = LaneBatchScope::begin().expect("no scope is active");
        let points = [
            point(&[1.0]),
            point(&[2.0]),
            point(&[-0.0, 3.0]),
            point(&[4.0]),
            point(&[5.0]),
        ];
        let mut queue = Queue::new(Flush::AllPending);
        scope.record(|| points.iter().for_each(|point| queue.record(point)));
        let mut fake = Fake::default();
        // A call out of the recorded order evaluates every recorded argument
        // with a partner; the last one waits for its own call.
        assert_eq!(
            replay(&mut queue, &mut fake, &points[2]),
            Some(expected(&points[2]))
        );
        assert_eq!(fake.lanes, [LANES]);
        assert!(ready_front_is(&queue, &points[0]));
        assert_eq!(queue.pending.len(), 1);
        // That call evaluates it alone, as one batch at a time would.
        assert_eq!(replay(&mut queue, &mut fake, &points[4]), None);
        // The results do not depend on the order of the calls.
        for index in [0, 3, 1] {
            assert_eq!(
                replay(&mut queue, &mut fake, &points[index]),
                Some(expected(&points[index]))
            );
        }
        assert!(queue.pending.is_empty() && queue.ready.is_empty());
        // An argument of another sign of zero, a repeated call and an argument
        // which was not recorded are evaluated alone.
        for alone in [point(&[0.0, 3.0]), points[1].clone(), point(&[6.0])] {
            assert_eq!(replay(&mut queue, &mut fake, &alone), None);
        }
        assert_eq!(fake.calls, 1);
        drop(scope);
        // A new scope forgets the results of the last one and reuses their
        // entries.
        let scope = LaneBatchScope::begin().expect("the last scope ended");
        scope.record(|| queue.record(&points[0]));
        assert_eq!(queue.spare.len() + queue.pending.len(), points.len());
        assert!(queue.ready.is_empty());
        // The call is evaluated with the new recorded argument, not served
        // by a result of the last scope.
        assert_eq!(
            replay(&mut queue, &mut fake, &points[1]),
            Some(expected(&points[1]))
        );
        assert_eq!(fake.lanes, [LANES, 2]);
    }

    #[test]
    fn a_flush_leaves_the_results_unchanged() {
        let recorded = [1.0, 2.0, 3.0, 2.0, -0.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0]
            .map(|value| point(&[value, 0.25]));
        // Calls in and out of order, repeated, of another sign of zero and not
        // recorded at all.
        let calls = [0, 1, 3, 2, 6, 5, 4, 1, 10, 9, 8, 7]
            .map(|index| recorded[index].clone())
            .into_iter()
            .chain([point(&[0.0, 0.25]), point(&[11.0, 0.25])])
            .collect::<Vec<_>>();
        let (one_batch, one_batch_lanes) = serve_in_scope(Flush::OneBatch, &recorded, &calls);
        let (all_pending, all_pending_lanes) = serve_in_scope(Flush::AllPending, &recorded, &calls);
        assert_eq!(one_batch, all_pending);
        // The flush evaluates the eleven recorded arguments at the first call.
        // One batch at a time, the third call of a twice recorded argument
        // still finds partners and joins the entry point.
        assert_eq!(all_pending_lanes, [LANES, LANES, 3]);
        assert_eq!(one_batch_lanes, [LANES, LANES, LANES]);
    }

    #[test]
    fn a_panic_during_a_flush_leaves_only_computed_results() {
        let scope = LaneBatchScope::begin().expect("no scope is active");
        let points = (0..10)
            .map(|index| point(&[index as f64]))
            .collect::<Vec<_>>();
        let mut queue = Queue::new(Flush::AllPending);
        scope.record(|| points.iter().for_each(|point| queue.record(point)));
        let mut fake = Fake::default();
        let result = panic::catch_unwind(AssertUnwindSafe(|| {
            let mut out = [Complex::new(f64::NAN, f64::NAN); 2];
            queue.replay(&points[0], &mut out, 2, |points, results| {
                if fake.calls == 1 {
                    panic!("the second call of the entry point panics");
                }
                fake.evaluate(points, results);
            })
        }));
        assert!(result.is_err());
        // The first call computed three results; the arguments of the second
        // one are lost and the last two still wait.
        assert_eq!(queue.ready.len(), LANES - 1);
        assert_eq!(queue.pending.len(), 2);
        for point in &points {
            if let Some(value) = replay(&mut queue, &mut fake, point) {
                assert_eq!(bits(&value), bits(&expected(point)), "{point:?}");
            }
        }
        assert!(queue.pending.is_empty() && queue.ready.is_empty());
    }

    #[test]
    fn replay_serves_recorded_arguments_and_leaves_others_alone() {
        let scope = LaneBatchScope::begin().expect("no scope is active");
        let points = [
            point(&[1.0, 2.0]),
            point(&[3.0, 4.0]),
            point(&[1.0, 2.0]),
            point(&[-0.0, 5.0]),
            point(&[6.0, 7.0]),
        ];
        let mut queue = Queue::new(Flush::OneBatch);
        scope.record(|| points.iter().for_each(|point| queue.record(point)));
        let mut fake = Fake::default();
        // The first call takes three partners along; one of them repeats it.
        assert_eq!(
            replay(&mut queue, &mut fake, &points[0]),
            Some(expected(&points[0]))
        );
        assert_eq!((fake.calls, fake.points), (1, LANES));
        // The repeated point and the next one come from that call.
        assert_eq!(
            replay(&mut queue, &mut fake, &points[2]),
            Some(expected(&points[2]))
        );
        assert_eq!(
            replay(&mut queue, &mut fake, &points[1]),
            Some(expected(&points[1]))
        );
        assert_eq!(fake.calls, 1);
        // A zero of the other sign is a different argument, evaluated with the
        // last recorded one.
        let positive_zero = point(&[0.0, 5.0]);
        assert_eq!(
            replay(&mut queue, &mut fake, &positive_zero),
            Some(expected(&positive_zero))
        );
        assert_eq!((fake.calls, fake.points), (2, LANES + 2));
        // Both recorded points wait among the results.
        assert_eq!(
            replay(&mut queue, &mut fake, &points[3]),
            Some(expected(&points[3]))
        );
        assert_eq!(
            replay(&mut queue, &mut fake, &points[4]),
            Some(expected(&points[4]))
        );
        // Nothing waits any more, so unrecorded points are evaluated alone.
        assert_eq!(replay(&mut queue, &mut fake, &point(&[8.0])), None);
        assert_eq!(replay(&mut queue, &mut fake, &points[0]), None);
        assert_eq!(fake.calls, 2);
        drop(scope);
        // A new scope forgets the results of the last one.
        let _scope = LaneBatchScope::begin().expect("the last scope ended");
        queue.sync();
        assert!(queue.pending.is_empty() && queue.ready.is_empty());
    }

    #[test]
    fn a_panic_ends_the_recording_pass_and_the_scope() {
        let mut queue = Queue::default();
        assert_eq!(active_epoch(), 0);
        let mut abandoned = 0;
        let result = panic::catch_unwind(AssertUnwindSafe(|| {
            let scope = LaneBatchScope::begin().expect("no scope is active");
            abandoned = active_epoch();
            assert_ne!(abandoned, 0);
            assert!(LaneBatchScope::begin().is_none(), "scopes do not nest");
            scope.record(|| {
                assert!(is_recording());
                queue.record(&point(&[1.0]));
                panic!("a term panics while recording");
            })
        }));
        assert!(result.is_err());
        assert_eq!(mode(), Mode::Off);
        assert!(!is_recording());
        assert_eq!(active_epoch(), 0);
        // The arguments of the abandoned scope never serve a later one.
        let scope = LaneBatchScope::begin().expect("the scope ended while unwinding");
        assert_ne!(active_epoch(), abandoned);
        let mut fake = Fake::default();
        assert_eq!(replay(&mut queue, &mut fake, &point(&[1.0])), None);
        assert_eq!(fake.calls, 0);
        // A panic in the recording pass returns an open scope to replaying.
        let result = panic::catch_unwind(AssertUnwindSafe(|| {
            scope.record(|| panic!("a term panics while recording"));
        }));
        assert!(result.is_err());
        assert_eq!(mode(), Mode::Replay);
        drop(scope);
        assert_eq!(mode(), Mode::Off);
    }

    #[test]
    fn both_flushes_evaluate_calls_in_the_recorded_order_alike() {
        // Recorded points, the points per call of the entry point and the
        // points evaluated alone. A last point without partner is evaluated
        // alone, with the rounding of a program of one point.
        let cases: [(usize, &[usize], u64); 5] = [
            (1, &[], 1),
            (4, &[LANES], 0),
            (5, &[LANES], 1),
            (6, &[LANES, 2], 0),
            (9, &[LANES, LANES], 1),
        ];
        for (count, lanes, alone) in cases {
            let (one_batch, one_batch_lanes, one_batch_statistics) =
                replay_in_recorded_order(Flush::OneBatch, count);
            let (all_pending, all_pending_lanes, all_pending_statistics) =
                replay_in_recorded_order(Flush::AllPending, count);
            assert_eq!(all_pending, one_batch, "{count} points");
            assert_eq!(all_pending_lanes, one_batch_lanes, "{count} points");
            assert_eq!(all_pending_lanes, lanes, "{count} points");
            // The flush serves more calls from results which it computed
            // earlier, but it evaluates the same points in the same calls and
            // the same points alone.
            let counts = |statistics: Statistics| {
                (
                    statistics.recorded,
                    statistics.batches,
                    statistics.batched_points,
                    statistics.alone,
                )
            };
            let batched_points = count as u64 - alone;
            assert_eq!(
                counts(all_pending_statistics),
                counts(one_batch_statistics),
                "{count} points"
            );
            assert_eq!(
                counts(all_pending_statistics),
                (count as u64, lanes.len() as u64, batched_points, alone),
                "{count} points"
            );
            // The point evaluated alone, the last one, has the rounding of a
            // program of one point.
            let last = distinguishable_point(count);
            let expected_last = if alone == 1 {
                unfused(&last)
            } else {
                fused(&last)
            };
            assert_eq!(all_pending.last(), Some(&bits(&expected_last)));
        }
    }

    #[test]
    fn a_queue_on_another_thread_forgets_the_results_of_its_last_scope() {
        let points = (0..MAX_PENDING)
            .map(|index| point(&[index as f64]))
            .collect::<Vec<_>>();
        // The first scope of a thread flushes every recorded argument at the
        // first call and leaves their results unread, poisoned so that they
        // stand out if they were ever served.
        let (mut queue, first_epoch) = thread::scope(|threads| {
            threads
                .spawn(|| {
                    let scope = LaneBatchScope::begin().expect("a new thread has no scope");
                    let epoch = active_epoch();
                    let mut queue = Queue::new(Flush::AllPending);
                    scope.record(|| points.iter().for_each(|point| queue.record(point)));
                    let mut out = [Complex::default(); 2];
                    assert!(queue.replay(&points[0], &mut out, 2, |_, results| {
                        for out in results {
                            out.fill(Complex::new(f64::INFINITY, f64::INFINITY));
                        }
                    }));
                    assert!(queue.pending.is_empty());
                    assert_eq!(queue.ready.len(), MAX_PENDING - 1);
                    assert_eq!(entries(&queue), MAX_PENDING);
                    drop(scope);
                    assert_eq!(active_epoch(), 0);
                    (queue, epoch)
                })
                .join()
                .unwrap()
        });
        // The first scope of another thread is a new one all the same.
        thread::scope(|threads| {
            threads
                .spawn(|| {
                    let scope = LaneBatchScope::begin().expect("a new thread has no scope");
                    assert_ne!(active_epoch(), first_epoch);
                    let mut fake = Fake::default();
                    // No stale result serves a call, also without recording.
                    assert_eq!(replay(&mut queue, &mut fake, &points[1]), None);
                    assert!(queue.pending.is_empty() && queue.ready.is_empty());
                    assert_eq!(queue.spare.len(), MAX_PENDING);
                    // Recording reuses the entries and keeps their bound.
                    scope.record(|| points.iter().for_each(|point| queue.record(point)));
                    assert_eq!(queue.pending.len(), MAX_PENDING);
                    assert_eq!(entries(&queue), MAX_PENDING);
                    for point in &points {
                        let value = replay(&mut queue, &mut fake, point);
                        assert_eq!(value, Some(expected(point)), "{point:?}");
                        assert!(entries(&queue) <= MAX_PENDING);
                    }
                    assert_eq!(fake.calls, MAX_PENDING / LANES);
                })
                .join()
                .unwrap();
        });
    }

    #[test]
    fn a_panic_during_a_flush_ends_its_scope_and_leaves_the_queue_reusable() {
        let points = (0..10)
            .map(|index| point(&[index as f64, 0.5]))
            .collect::<Vec<_>>();
        let mut queue = Queue::new(Flush::AllPending);
        let mut fake = Fake::default();
        let mut abandoned = 0;
        let result = panic::catch_unwind(AssertUnwindSafe(|| {
            let scope = LaneBatchScope::begin().expect("no scope is active");
            abandoned = active_epoch();
            scope.record(|| points.iter().for_each(|point| queue.record(point)));
            let mut out = [Complex::new(f64::NAN, f64::NAN); 2];
            queue.replay(&points[0], &mut out, 2, |points, results| {
                if fake.calls == 1 {
                    panic!("the second call of the entry point panics");
                }
                fake.evaluate(points, results);
            })
        }));
        assert!(result.is_err());
        // The scope ended while unwinding.
        assert_eq!(mode(), Mode::Off);
        assert_eq!(active_epoch(), 0);
        // The first call computed three results; the arguments of the second
        // one are lost and the last two still wait.
        assert_eq!((queue.ready.len(), queue.pending.len()), (LANES - 1, 2));
        let scope = LaneBatchScope::begin().expect("the scope ended while unwinding");
        assert_ne!(active_epoch(), abandoned);
        // Neither the results nor the arguments of the abandoned scope serve
        // the new one.
        assert!(is_ready(&queue, &points[1]));
        assert_eq!(replay(&mut queue, &mut fake, &points[1]), None);
        assert!(queue.pending.is_empty() && queue.ready.is_empty());
        assert_eq!(fake.calls, 1);
        // The queue records and serves the new scope as usual.
        scope.record(|| points.iter().for_each(|point| queue.record(point)));
        assert_eq!(queue.pending.len(), points.len());
        for point in &points {
            assert_eq!(replay(&mut queue, &mut fake, point), Some(expected(point)));
        }
        assert_eq!(fake.lanes, [LANES, LANES, LANES, 2]);
        assert!(queue.pending.is_empty() && queue.ready.is_empty());
        assert!(entries(&queue) <= MAX_PENDING);
    }

    #[test]
    fn live_results_serve_only_arguments_of_the_same_bits() {
        let nan = f64::from_bits(f64::NAN.to_bits() | 1);
        let other_nan = f64::from_bits(f64::NAN.to_bits() | 2);
        let positive_zero = point(&[0.0, 1.0]);
        let nan_point = point(&[nan, 1.0]);
        let recorded = [
            point(&[1.0]),
            positive_zero.clone(),
            nan_point.clone(),
            point(&[2.0]),
            point(&[3.0]),
            point(&[4.0]),
        ];
        for flush in [Flush::OneBatch, Flush::AllPending] {
            let scope = LaneBatchScope::begin().expect("no scope is active");
            let mut queue = Queue::new(flush);
            scope.record(|| recorded.iter().for_each(|point| queue.record(point)));
            let mut fake = Fake::default();
            // The first call computes the results of both zero and NaN.
            assert_eq!(
                replay(&mut queue, &mut fake, &recorded[0]),
                Some(expected(&recorded[0]))
            );
            // Arguments which differ from them only in the sign of zero or in
            // the payload of NaN find no result, while those results wait.
            for other in [point(&[-0.0, 1.0]), point(&[other_nan, 1.0])] {
                assert!(is_ready(&queue, &positive_zero) && is_ready(&queue, &nan_point));
                let reused = statistics().reused;
                if let Some(value) = replay(&mut queue, &mut fake, &other) {
                    assert_eq!(bits(&value), bits(&expected(&other)), "{flush:?}");
                }
                assert_eq!(statistics().reused, reused, "{flush:?}: {other:?}");
            }
            // The waiting results still serve their own arguments.
            for own in [&positive_zero, &nan_point] {
                assert!(is_ready(&queue, own));
                let reused = statistics().reused;
                let value = replay(&mut queue, &mut fake, own).expect("its result waits");
                assert_eq!(bits(&value), bits(&expected(own)), "{flush:?}");
                assert_eq!(statistics().reused, reused + 1, "{flush:?}: {own:?}");
            }
            drop(scope);
        }
    }
}
