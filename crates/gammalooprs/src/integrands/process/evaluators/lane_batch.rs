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
//! arguments. The evaluation proper then calls the program for one point
//! together with up to three recorded arguments, and later finds the results of
//! those among the computed ones. A result is only used for arguments which
//! agree bit for bit with the recorded ones; any other call is evaluated alone.
//! Recorded arguments which the evaluation never asks for only cost their
//! evaluation.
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

use spenso::algebra::complex::Complex;
use spenso::algebra::complex::symbolica_traits::CompiledComplexEvaluatorSpenso;
use symbolica::evaluate::{CompiledCode, EvaluatorLoader};

use super::axis_program::HAS_ELF_SYSV_X64;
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
/// Calls beyond it are evaluated alone. A four-loop integrand evaluates a leaf
/// program once per LMB channel and stability rotation, which exceeded 256
/// calls per draw: 4096 cover 1024 channels at four rotations, for a few MiB of
/// arguments.
const MAX_PENDING: usize = 4096;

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

fn epoch() -> u64 {
    EPOCH.with(Cell::get)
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
        EPOCH.with(|epoch| epoch.set(epoch.get().wrapping_add(1)));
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
        EPOCH.with(|epoch| epoch.set(epoch.get().wrapping_add(1)));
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

/// Calls of the current scope which wait for the kernel, and results which
/// wait for their calls.
#[derive(Debug, Default)]
struct Queue {
    epoch: u64,
    /// Recorded arguments in the order of the recording pass, which the
    /// evaluation proper mostly follows.
    pending: VecDeque<Entry>,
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
            self.spare.extend(self.pending.drain(..));
            self.spare.append(&mut self.ready);
        }
    }

    /// Remember the arguments of a call of the recording pass, unless
    /// [`MAX_PENDING`] arguments wait already.
    fn record(&mut self, params: &[Complex<f64>]) {
        self.sync();
        if self.pending.len() < MAX_PENDING {
            let mut entry = self.spare.pop().unwrap_or_default();
            entry.key = key(params);
            entry.params.clear();
            entry.params.extend_from_slice(params);
            self.pending.push_back(entry);
            Statistics::update(|statistics| statistics.recorded += 1);
        }
    }

    /// Serve a call of the evaluation proper, from a result computed earlier or
    /// by `evaluate` together with recorded partners. `evaluate` computes up to
    /// [`LANES`] points of `output_len` values each. Returns whether `out`
    /// holds the result; without partners, the caller evaluates the point.
    fn replay(
        &mut self,
        params: &[Complex<f64>],
        out: &mut [Complex<f64>],
        output_len: usize,
        evaluate: impl FnOnce(&[&[Complex<f64>]], &mut [&mut [Complex<f64>]]),
    ) -> bool {
        self.sync();
        let key = key(params);
        let matches = |entry: &Entry| entry.key == key && same_bits(&entry.params, params);
        if let Some(position) = self.ready.iter().position(matches) {
            let entry = self.ready.swap_remove(position);
            out.copy_from_slice(&entry.out);
            self.spare.push(entry);
            Statistics::update(|statistics| statistics.reused += 1);
            return true;
        }
        // This point is evaluated now, whether or not it was recorded.
        if let Some(position) = self.pending.iter().position(matches) {
            let entry = self
                .pending
                .remove(position)
                .expect("the position lies within the queue");
            self.spare.push(entry);
        }
        if self.pending.is_empty() {
            Statistics::update(|statistics| statistics.alone += 1);
            return false;
        }
        let partners = self.pending.len().min(LANES - 1);
        let mut batch = self.pending.drain(..partners).collect::<Vec<_>>();
        let mut points = Vec::with_capacity(LANES);
        let mut results = Vec::with_capacity(LANES);
        points.push(params);
        results.push(out);
        for Entry { params, out, .. } in &mut batch {
            out.resize(output_len, Complex::default());
            points.push(params.as_slice());
            results.push(out.as_mut_slice());
        }
        evaluate(&points, &mut results);
        Statistics::update(|statistics| {
            statistics.batches += 1;
            statistics.batched_points += 1 + partners as u64;
        });
        self.ready.append(&mut batch);
        true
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
        let evaluator = CompiledComplexEvaluatorSpenso::load_with_settings(&path, &name, ())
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
    }

    impl Fake {
        fn evaluate(&mut self, params: &[&[Complex<f64>]], out: &mut [&mut [Complex<f64>]]) {
            self.calls += 1;
            self.points += params.len();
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
        let mut queue = Queue::default();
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
    fn replay_serves_recorded_arguments_and_leaves_others_alone() {
        let scope = LaneBatchScope::begin().expect("no scope is active");
        let points = [
            point(&[1.0, 2.0]),
            point(&[3.0, 4.0]),
            point(&[1.0, 2.0]),
            point(&[-0.0, 5.0]),
            point(&[6.0, 7.0]),
        ];
        let mut queue = Queue::default();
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
        let before = epoch();
        let result = panic::catch_unwind(AssertUnwindSafe(|| {
            let scope = LaneBatchScope::begin().expect("no scope is active");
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
        assert_ne!(epoch(), before);
        // The arguments of the abandoned scope never serve a later one.
        let scope = LaneBatchScope::begin().expect("the scope ended while unwinding");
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
}
