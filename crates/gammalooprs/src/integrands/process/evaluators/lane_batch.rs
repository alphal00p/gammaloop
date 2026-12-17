//! Evaluation of compiled programs at four points per call.
//!
//! An assembly library may hold a second entry point which evaluates the
//! program at [`LANES`] points with AVX2 instructions. Large programs are
//! limited by the fetch of their instructions, so the second entry point costs
//! little more than the first one while it serves four points.

#[cfg(target_arch = "x86_64")]
use std::arch::is_x86_feature_detected;
use std::env;
use std::path::PathBuf;
use std::sync::OnceLock;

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

/// Library and function name of a compiled program, as stored in its artifact.
fn library_location(code: &CompiledCode<Complex<f64>>) -> Option<(PathBuf, String)> {
    let config = bincode::config::standard();
    let bytes = bincode::encode_to_vec(code, config).ok()?;
    let (location, _) = bincode::decode_from_slice(&bytes, config).ok()?;
    Some(location)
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

/// The four-point entry point of an assembly library.
#[derive(Clone, Debug)]
pub(crate) struct BatchKernel {
    kernel: Kernel,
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
        Some(Self {
            kernel: Kernel {
                evaluator,
                input_len,
                output_len,
                params: vec![Complex::default(); LANES * input_len],
                out: vec![Complex::default(); LANES * output_len],
            },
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
}
