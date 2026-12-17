//! Evaluation of compiled programs at four points per call.
//!
//! An assembly library may hold a second entry point which evaluates the
//! program at [`LANES`] points with AVX2 instructions. Large programs are
//! limited by the fetch of their instructions, so the second entry point costs
//! little more than the first one while it serves four points.
//!
//! The points of one draw are evaluated one after the other by code which
//! needs each result at once. A [`LaneBatchScope`] therefore first runs the
//! points of a draw in a recording pass: every compiled program
//! returns zeros and remembers its arguments. The evaluation proper then calls
//! the program for one point together with up to three recorded arguments, and
//! later finds the results of those among the computed ones. A result is only
//! used for arguments which agree bit for bit with the recorded ones; any other
//! call is evaluated alone. Recorded arguments which the evaluation never asks
//! for only cost their evaluation.

#[cfg(target_arch = "x86_64")]
use std::arch::is_x86_feature_detected;
use std::cell::Cell;
use std::env;
use std::path::PathBuf;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicBool, Ordering};

use spenso::algebra::complex::Complex;
use spenso::algebra::complex::symbolica_traits::CompiledComplexEvaluatorSpenso;
use symbolica::evaluate::{CompiledCode, EvaluatorLoader};

pub(crate) use super::axis_program::LANES;

/// Suffix of the name of the four-point entry point.
pub(crate) const BATCH_SUFFIX: &str = "_batch4";
/// Smallest program, in AVX2 instructions, which gets a four-point entry
/// point. Four points per call pay off once one call no longer runs from the
/// caches near the core. Below, the recording pass which gathers the points and
/// the larger code cost more than they save: at NNLO, programs of up to 270 000
/// instructions ran no faster, and N3LO evaluators of up to 80 000 slowed down a
/// draw. Tests batch every program.
pub(crate) const MIN_INSTRUCTIONS: usize = if cfg!(test) { 0 } else { 300_000 };
/// Recorded arguments kept per program, which bounds the memory of a scope.
const MAX_PENDING: usize = 256;
/// Whether any four-point entry point was loaded. Without one, a recording pass
/// would only cost time.
static LOADED: AtomicBool = AtomicBool::new(false);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mode {
    Off,
    Record,
    Replay,
}

thread_local! {
    static MODE: Cell<Mode> = const { Cell::new(Mode::Off) };
    /// Identifies the current scope; stale queues are cleared when they meet a new one.
    static EPOCH: Cell<u64> = const { Cell::new(0) };
    static STATISTICS: Cell<Statistics> = const { Cell::new(Statistics::new()) };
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

/// Whether the current thread runs a recording pass, in which every compiled
/// program returns zeros.
pub(crate) fn is_recording() -> bool {
    mode() == Mode::Record
}

fn epoch() -> u64 {
    EPOCH.with(Cell::get)
}

/// Whether this process may evaluate four points per call: the processor
/// supports AVX2 and FMA, and `GAMMALOOP_LANE_BATCH` is not `0` or `off`.
pub(crate) fn is_supported() -> bool {
    static SUPPORTED: OnceLock<bool> = OnceLock::new();
    *SUPPORTED.get_or_init(|| {
        let requested = env::var("GAMMALOOP_LANE_BATCH")
            .map_or(true, |value| !matches!(value.trim(), "0" | "off" | "false"));
        requested && has_avx2_fma()
    })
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
/// active per thread; it ends when dropped.
pub(crate) struct LaneBatchScope(());

impl LaneBatchScope {
    /// A new scope, unless batching is unsupported, no four-point entry point
    /// was loaded, or a scope is active already.
    pub(crate) fn open() -> Option<Self> {
        if !is_supported() || !LOADED.load(Ordering::Relaxed) || mode() != Mode::Off {
            return None;
        }
        EPOCH.with(|epoch| epoch.set(epoch.get().wrapping_add(1)));
        MODE.with(|mode| mode.set(Mode::Replay));
        Some(Self(()))
    }

    /// Run `record` in the recording pass, in which compiled programs return
    /// zeros and remember their arguments.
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
        MODE.with(|mode| mode.set(Mode::Off));
        EPOCH.with(|epoch| epoch.set(epoch.get().wrapping_add(1)));
    }
}

/// Library and function name of a compiled program, as stored in its artifact.
fn library_location(code: &CompiledCode<Complex<f64>>) -> Option<(PathBuf, String)> {
    let config = bincode::config::standard();
    let bytes = bincode::encode_to_vec(code, config).ok()?;
    let (location, _) = bincode::decode_from_slice(&bytes, config).ok()?;
    Some(location)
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

/// Calls of the current scope which wait for the kernel, and results which
/// wait for their calls.
#[derive(Debug, Default)]
struct Queue {
    epoch: u64,
    pending: Vec<Entry>,
    ready: Vec<Entry>,
    /// Entries of earlier calls, whose buffers are reused.
    spare: Vec<Entry>,
}

impl Queue {
    /// Forget the calls of earlier scopes.
    fn sync(&mut self) {
        let epoch = epoch();
        if self.epoch != epoch {
            self.epoch = epoch;
            self.spare.append(&mut self.pending);
            self.spare.append(&mut self.ready);
        }
    }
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
            queue: Queue::default(),
        }
    }
}

impl BatchKernel {
    /// The four-point entry point next to `code`, if the library has one and
    /// this process can call it. Libraries without one, such as those of older
    /// states, keep evaluating one point per call.
    pub(crate) fn load(code: &CompiledCode<Complex<f64>>) -> Option<Self> {
        if !is_supported() {
            return None;
        }
        let (path, function_name) = library_location(code)?;
        let name = format!("{function_name}{BATCH_SUFFIX}");
        let evaluator = CompiledComplexEvaluatorSpenso::load_with_settings(&path, &name, ())
            .inspect_err(|reason| {
                crate::debug_tags!(#integration, #inspect;
                    reason = %reason,
                    "Compiled program evaluates one point per call"
                );
            })
            .ok()?;
        let input_len = evaluator.get_input_len() / LANES;
        let output_len = evaluator.get_output_len() / LANES;
        LOADED.store(true, Ordering::Relaxed);
        Some(Self {
            kernel: Kernel {
                evaluator,
                input_len,
                output_len,
                params: vec![Complex::default(); LANES * input_len],
                out: vec![Complex::default(); LANES * output_len],
            },
            queue: Queue::default(),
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

    /// Serve one call under the current scope. Returns whether `out` holds the
    /// result, which is always the case while recording: it is then zero.
    pub(crate) fn intercept(&mut self, params: &[Complex<f64>], out: &mut [Complex<f64>]) -> bool {
        match mode() {
            Mode::Off => false,
            Mode::Record => {
                let queue = &mut self.queue;
                queue.sync();
                if queue.pending.len() < MAX_PENDING {
                    let mut entry = queue.spare.pop().unwrap_or_default();
                    entry.key = key(params);
                    entry.params.clear();
                    entry.params.extend_from_slice(params);
                    queue.pending.push(entry);
                    Statistics::update(|statistics| statistics.recorded += 1);
                }
                out.fill(Complex::default());
                true
            }
            Mode::Replay => {
                self.queue.sync();
                self.replay(params, out)
            }
        }
    }

    fn replay(&mut self, params: &[Complex<f64>], out: &mut [Complex<f64>]) -> bool {
        let queue = &mut self.queue;
        let key = key(params);
        let matches = |entry: &Entry| entry.key == key && same_bits(&entry.params, params);
        if let Some(position) = queue.ready.iter().position(matches) {
            let entry = queue.ready.swap_remove(position);
            out.copy_from_slice(&entry.out);
            queue.spare.push(entry);
            Statistics::update(|statistics| statistics.reused += 1);
            return true;
        }
        // This point is evaluated now, whether or not it was recorded.
        if let Some(position) = queue.pending.iter().position(matches) {
            let entry = queue.pending.remove(position);
            queue.spare.push(entry);
        }
        if queue.pending.is_empty() {
            Statistics::update(|statistics| statistics.alone += 1);
            return false;
        }
        let partners = queue.pending.len().min(LANES - 1);
        let mut batch = queue.pending.drain(..partners).collect::<Vec<_>>();
        let mut points = Vec::with_capacity(LANES);
        let mut results = Vec::with_capacity(LANES);
        points.push(params);
        results.push(out);
        for Entry { params, out, .. } in &mut batch {
            out.resize(self.kernel.output_len, Complex::default());
            points.push(params.as_slice());
            results.push(out.as_mut_slice());
        }
        self.kernel.evaluate(&points, &mut results);
        Statistics::update(|statistics| {
            statistics.batches += 1;
            statistics.batched_points += 1 + partners as u64;
        });
        queue.ready.append(&mut batch);
        true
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
