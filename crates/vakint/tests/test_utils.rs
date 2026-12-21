use std::f64::consts::LOG2_10;

use colored::Colorize;
use log::{debug, info};
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    domains::float::{Complex, Float, RoundingDirection},
    domains::rational::Rational,
    printer::{RenderExt, RenderOptions},
    try_parse,
};

use std::collections::HashMap;
use std::env;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::OnceLock;
use vakint::{
    EvaluationMethod, MATADOptions, NumericalEvaluationResult, RustRedEvaluationOptions,
    TensorReductionMethod, Vakint, VakintError,
};
use vakint::{EvaluationOrder, LoopNormalizationFactor, Momentum, VakintSettings};

/// Exact scientific reference points retain the authored binary coordinates.
/// These helpers deliberately differ from public f64 input constructors, which
/// retain their finite input uncertainty.
#[allow(dead_code)]
pub fn reference_point_float(value: f64, requested: u32) -> Float {
    let exact = Rational::try_from(value).expect("finite reference coordinate");
    let bits = VakintSettings {
        run_time_decimal_precision: requested + 64,
        ..Default::default()
    }
    .get_binary_precision();
    let result = Float::from_rational_round(&exact, bits, RoundingDirection::Nearest);
    assert_eq!(result.to_rational(), exact, "reference point changed");
    result
}

#[allow(dead_code)]
pub fn params_at_reference_point(
    parameters: &HashMap<String, f64, ahash::RandomState>,
    precision: u32,
) -> HashMap<String, Float, ahash::RandomState> {
    parameters
        .iter()
        .map(|(name, value)| (name.clone(), reference_point_float(*value, precision)))
        .collect()
}

#[allow(dead_code)]
pub fn externals_at_reference_point(
    external: &HashMap<usize, (f64, f64, f64, f64), ahash::RandomState>,
    precision: u32,
) -> HashMap<usize, Momentum, ahash::RandomState> {
    external
        .iter()
        .map(|(&index, &(a, b, c, d))| {
            let [a, b, c, d] = [a, b, c, d].map(|value| reference_point_float(value, precision));
            (index, Momentum::Real((a, b, c, d)))
        })
        .collect()
}

/// The shipped one- to three-loop RustRed vacuum data at run time.
///
/// Relocated Nix test runners export the workspace root because the compiled-in
/// manifest directory no longer exists there; plain Cargo falls back to it.
#[allow(dead_code)]
pub fn shipped_vacuum_data_path() -> PathBuf {
    env::var_os("GAMMALOOP_WORKSPACE_ROOT")
        .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
        .map(|root| PathBuf::from(root).join("crates/vakint"))
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")))
        .join("data/rustred/vacuum")
}

/// The public retained result uses family-qualified integral identities.
/// Project through the vendored exact map only for the MATAD coefficient oracle.
#[allow(dead_code)]
pub fn retained_masters_in_matad_basis(mut expression: Atom, settings: &VakintSettings) -> Atom {
    let root = shipped_vacuum_data_path();
    for loops in 1..=3 {
        let manifest: serde_json::Value = serde_json::from_slice(
            &std::fs::read(root.join(format!("{loops}L/manifest.json"))).unwrap(),
        )
        .unwrap();
        for master in manifest["masters"].as_array().unwrap() {
            let Some(mapping) = master["exact_basis_expression"].as_str() else {
                continue;
            };
            let powers = master["powers"]
                .as_array()
                .unwrap()
                .iter()
                .map(|power| power.as_i64().unwrap().to_string())
                .collect::<Vec<_>>()
                .join(",");
            let original = vakint::vakint_parse!(format!(
                "RustRedMaster(rustred_family_{},{powers})",
                master["family_sha256"].as_str().unwrap()
            ))
            .unwrap();
            let mapped = vakint::vakint_parse!(mapping)
                .unwrap()
                .replace(vakint::vakint_parse!("ep").unwrap().to_pattern())
                .with(vakint::vakint_parse!(&settings.epsilon_symbol).unwrap());
            expression = expression.replace(original.to_pattern()).with(mapped);
        }
    }
    assert!(
        !expression.contains_symbol(vakint::vakint_symbol!("RustRedMaster")),
        "missing exact MATAD projection for retained master"
    );
    expression
}

/// The engine and root of the external-data checkout named by
/// `VAKINT_TEST_EXTERNAL_DATA` (1L-4L packs). Vakint downloads nothing: the
/// tests that need it are ignored by default and run with that variable set.
#[allow(dead_code)]
fn external_dataset() -> &'static (Vakint, PathBuf) {
    static EXTERNAL_DATASET: OnceLock<(Vakint, PathBuf)> = OnceLock::new();
    EXTERNAL_DATASET.get_or_init(|| {
        let path = PathBuf::from(env::var_os("VAKINT_TEST_EXTERNAL_DATA").expect(
            "set VAKINT_TEST_EXTERNAL_DATA to a local external-data checkout with the 1L-4L packs",
        ));
        let mut vakint = Vakint::new().unwrap();
        vakint
            .load_external_data(&path, 4)
            .expect("failed to load the 1L-4L external data");
        (vakint, path)
    })
}

#[allow(dead_code)]
pub fn external_data_path() -> PathBuf {
    external_dataset().1.clone()
}

#[allow(dead_code)]
pub fn external_vakint() -> Vakint {
    external_dataset().0.clone()
}

/// [`external_vakint`] after checking that its data covers four loops: the
/// four-loop acceptance comparisons run on this engine, never on the shipped
/// one- to three-loop data.
#[allow(dead_code)]
pub fn external_vakint_with_four_loops() -> Vakint {
    let vakint = external_vakint();
    let four_loops = vakint.master_symbols().unwrap().iter().any(|symbol| {
        vakint
            .get_master(symbol, 16)
            .is_ok_and(|master| master.loop_count() == 4)
    });
    assert!(
        four_loops,
        "VAKINT_TEST_EXTERNAL_DATA loaded no four-loop master"
    );
    vakint
}

pub struct TestVakint {
    pub vakint: Vakint,
    pub settings: VakintSettings,
}

impl std::ops::Deref for TestVakint {
    type Target = Vakint;

    fn deref(&self) -> &Self::Target {
        &self.vakint
    }
}

impl std::ops::DerefMut for TestVakint {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.vakint
    }
}

// Helpers are shared across test binaries; not every binary uses every helper, so allow dead_code.
#[allow(dead_code)]
impl TestVakint {
    pub fn to_canonical(&self, input: AtomView, short_form: bool) -> Result<Atom, VakintError> {
        self.vakint.to_canonical(&self.settings, input, short_form)
    }

    pub fn tensor_reduce(&self, input: AtomView) -> Result<Atom, VakintError> {
        self.vakint.tensor_reduce(&self.settings, input)
    }

    pub fn evaluate_integral(&self, input: AtomView) -> Result<Atom, VakintError> {
        self.vakint.evaluate_integral(&self.settings, input)
    }

    pub fn evaluate(&self, input: AtomView) -> Result<Atom, VakintError> {
        self.vakint.evaluate(&self.settings, input)
    }

    pub fn params_from_f64(
        &self,
        params: &HashMap<String, f64>,
    ) -> HashMap<String, Float, ahash::RandomState> {
        self.vakint.params_from_f64(&self.settings, params)
    }

    pub fn params_from_complex_f64(
        &self,
        params: &HashMap<String, Complex<f64>>,
    ) -> HashMap<String, Complex<Float>, ahash::RandomState> {
        self.vakint.params_from_complex_f64(&self.settings, params)
    }

    pub fn externals_from_f64(
        &self,
        externals: &HashMap<usize, (f64, f64, f64, f64)>,
    ) -> HashMap<usize, Momentum, ahash::RandomState> {
        self.vakint.externals_from_f64(&self.settings, externals)
    }

    #[allow(clippy::type_complexity)]
    pub fn externals_from_complex_f64(
        &self,
        externals: &HashMap<usize, (Complex<f64>, Complex<f64>, Complex<f64>, Complex<f64>)>,
    ) -> HashMap<usize, Momentum, ahash::RandomState> {
        self.vakint
            .externals_from_complex_f64(&self.settings, externals)
    }

    pub fn numerical_evaluation(
        &self,
        expression: AtomView,
        params_real: &HashMap<String, Float, ahash::RandomState>,
        params_complex: &HashMap<String, Complex<Float>, ahash::RandomState>,
        externals: Option<&HashMap<usize, Momentum, ahash::RandomState>>,
    ) -> Result<(NumericalEvaluationResult, Option<NumericalEvaluationResult>), VakintError> {
        self.vakint.numerical_evaluation(
            &self.settings,
            expression,
            params_real,
            params_complex,
            externals,
        )
    }
}

pub fn get_vakint(vakint_settings: VakintSettings) -> TestVakint {
    get_vakint_on(None, vakint_settings)
}

/// [`get_vakint`] on `engine`, or on the shared engine with the shipped data.
pub fn get_vakint_on(engine: Option<Vakint>, mut vakint_settings: VakintSettings) -> TestVakint {
    // Automatic tests must never select the numerical backend merely because
    // it happens to be installed on the machine.
    if !pysecdec_tests_enabled() {
        vakint_settings
            .evaluation_order
            .0
            .retain(|method| !matches!(method, EvaluationMethod::PySecDec(_)));
    }
    if let Some(vakint) = engine {
        return TestVakint {
            vakint,
            settings: vakint_settings,
        };
    }
    static VAKINT_INSTANCE: OnceLock<Vakint> = OnceLock::new();
    let vakint = VAKINT_INSTANCE
        .get_or_init(|| {
            let filter = tracing_subscriber::EnvFilter::builder()
                .with_default_directive(tracing_subscriber::filter::LevelFilter::INFO.into())
                .from_env_lossy();
            let _ = tracing_subscriber::FmtSubscriber::builder()
                .with_env_filter(filter)
                .with_writer(tracing_subscriber::fmt::TestWriter::with_stderr)
                .try_init();
            Vakint::new().expect("Failed to initialize vakint")
        })
        .clone();
    TestVakint {
        vakint,
        settings: vakint_settings,
    }
}

fn pysecdec_tests_enabled() -> bool {
    env::var("RUN_PYSECDEC_TESTS").is_ok_and(|value| {
        let value = value.trim();
        value == "1" || value.eq_ignore_ascii_case("true")
    })
}

#[allow(dead_code)]
pub fn require_pysecdec_tests() {
    assert!(
        pysecdec_tests_enabled(),
        "PySecDec validation is manual only: set RUN_PYSECDEC_TESTS=1 and explicitly select the ignored tests"
    );
}

fn pysecdec_available(python_exe: &str) -> bool {
    for probe in ["import pySecDec", "import pysecdec"] {
        let ok = Command::new(python_exe)
            .arg("-c")
            .arg(probe)
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status()
            .map(|status| status.success())
            .unwrap_or(false);
        if ok {
            return true;
        }
    }
    false
}

fn evaluation_requires_pysecdec(evaluation_order: &EvaluationOrder) -> bool {
    evaluation_order
        .0
        .iter()
        .any(|method| matches!(method, EvaluationMethod::PySecDec(_)))
}

#[allow(unused)]
pub fn compare_output(output: Result<AtomView, &VakintError>, expected_output: Atom) -> Atom {
    match output {
        Ok(r) => {
            let r_processed = try_parse!(
                r.render()
                    .with(&RenderOptions::file().hide_namespace("tests"))
                    .to_string()
                    .as_str()
            )
            .unwrap();
            let r_processed_view = r_processed.as_view();
            if r != expected_output.as_view() {
                println!(
                    "Output does not match expected output:\n{}\n!=\n{}",
                    format!("{}", r_processed_view.render().with(&RenderOptions::file())).red(),
                    format!(
                        "{}",
                        expected_output
                            .as_view()
                            .render()
                            .with(&RenderOptions::file())
                    )
                    .green()
                );
            }
            assert_eq!(r, expected_output.as_view());
            r.to_owned()
        }
        Err(err) => panic!("Error: {}", err),
    }
}

#[allow(unused)]
pub fn compare_numerical_output(
    output: Result<&NumericalEvaluationResult, &VakintError>,
    expected_output: Vec<(i64, (String, String))>,
    prec: u32,
) {
    let binary_prec: u32 = ((prec as f64) * LOG2_10).floor() as u32;

    match output {
        Ok(numerical_result) => {
            let r = numerical_result.get_epsilon_coefficients();
            if r.len() != expected_output.len() {
                println!(
                    "Output does not match expected output: length mismatch: {} != {}",
                    r.len(),
                    expected_output.len()
                );
            }
            assert!(r.len() == expected_output.len());
            for ((o_pwr, o), (e_pwr, (e_real, e_cmplx))) in r.iter().zip(expected_output) {
                if *o_pwr != e_pwr {
                    println!("Power mismatch: {} != {}", o_pwr, e_pwr);
                    assert_eq!(*o_pwr, e_pwr);
                }
                let trgt = Complex::new(
                    Float::parse(e_real.as_str(), Some(binary_prec)).unwrap(),
                    Float::parse(e_cmplx.as_str(), Some(binary_prec)).unwrap(),
                );
                let scale = if trgt.norm_squared() > Float::with_val(binary_prec, 0.0) {
                    trgt.norm_squared()
                } else {
                    Float::with_val(binary_prec, 0.0)
                };
                let o_prec = (o.clone() - trgt.clone()).norm_squared() / scale;
                let trgt_prec = Float::with_val(binary_prec, (10.0_f64).powi(-(prec as i32)));
                if o_prec > trgt_prec {
                    println!(
                        "Output does not match expected output:\n{}\n!=\n{} (error: {} > target precision {})",
                        format!("{}", o).red(),
                        format!("{}", trgt).green(),
                        o_prec,
                        trgt_prec
                    );
                }
                assert!(o_prec < trgt_prec);
            }
        }
        Err(err) => panic!("Error: {}", err),
    }
}

#[allow(dead_code)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EvaluationTestInput {
    Canonical,
    TensorReduced,
}

/// Whether the comparison prepares one shared tensor-reduced input with the
/// native, FORM-independent FeynKit projector.
#[allow(dead_code)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TensorPrepass {
    Skip,
    FeynKit,
}

/// Acceptance authority for one strict RustRed scalar lane.
///
/// A common symbolic master basis permits the stronger exact-coefficient
/// comparison.  A certified finite, nonminimal RustRed terminal basis instead
/// uses numerical parity after each backend has substituted its own masters.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(dead_code)]
pub enum RustRedParityPolicy {
    ExactMatadBasis,
    NumericalOnly,
}

/// One owned lane in the acceptance-test multi-method evaluator.
#[derive(Clone, Debug)]
pub struct EvaluationTestLane {
    evaluation_order: EvaluationOrder,
    input: EvaluationTestInput,
    forbid_form_after_prepass: bool,
    rustred_parity: Option<RustRedParityPolicy>,
    #[cfg(feature = "experimental-rustred")]
    experimental_rustred:
        Option<std::sync::Arc<vakint::rustred_evaluation::experimental::ExperimentalRustRed>>,
}

#[allow(dead_code)]
impl EvaluationTestLane {
    pub fn oracle(evaluation_order: EvaluationOrder, input: EvaluationTestInput) -> Self {
        Self {
            evaluation_order,
            input,
            forbid_form_after_prepass: false,
            rustred_parity: None,
            #[cfg(feature = "experimental-rustred")]
            experimental_rustred: None,
        }
    }

    /// Strict RustRed scalar lane with the requested acceptance authority.
    ///
    /// [`RustRedParityPolicy::NumericalOnly`] still forbids FORM and fallback in
    /// the scalar tail; it only disables an invalid raw symbolic comparison
    /// when RustRed intentionally uses a different finite master basis.
    pub fn rustred_scalar(input: EvaluationTestInput, parity: RustRedParityPolicy) -> Self {
        Self {
            evaluation_order: EvaluationOrder::rustred_only(),
            input,
            forbid_form_after_prepass: true,
            rustred_parity: Some(parity),
            #[cfg(feature = "experimental-rustred")]
            experimental_rustred: None,
        }
    }

    pub fn rustred_parity(&self) -> Option<RustRedParityPolicy> {
        self.rustred_parity
    }

    pub fn forbids_form_after_prepass(&self) -> bool {
        self.forbid_form_after_prepass
    }

    /// Explicit finite-target experiment, never production artifact acceptance.
    #[cfg(feature = "experimental-rustred")]
    pub fn experimental_rustred_scalar(
        input: EvaluationTestInput,
        evaluator: std::sync::Arc<vakint::rustred_evaluation::experimental::ExperimentalRustRed>,
    ) -> Self {
        let mut lane = Self::rustred_scalar(input, RustRedParityPolicy::NumericalOnly);
        lane.experimental_rustred = Some(evaluator);
        lane
    }
}

/// The three strict scalar-reduction peers used by the Stage-1 acceptance suite.
#[allow(dead_code)]
pub fn alphaloop_matad_lanes() -> [EvaluationTestLane; 2] {
    [
        EvaluationTestLane::oracle(
            EvaluationOrder::alphaloop_only(),
            EvaluationTestInput::TensorReduced,
        ),
        EvaluationTestLane::oracle(
            EvaluationOrder::matad_only(None),
            EvaluationTestInput::TensorReduced,
        ),
    ]
}

/// The existing AlphaLoop/MATAD oracle pair, extended by a strict RustRed lane.
#[allow(dead_code)]
pub fn alphaloop_matad_rustred_lanes(
    rustred_parity: RustRedParityPolicy,
) -> [EvaluationTestLane; 3] {
    let [alphaloop, matad] = alphaloop_matad_lanes();
    [
        alphaloop,
        matad,
        EvaluationTestLane::rustred_scalar(EvaluationTestInput::TensorReduced, rustred_parity),
    ]
}

/// The existing analytic/MATAD oracle pair.
#[allow(dead_code)]
pub fn analytic_matad_lanes() -> [EvaluationTestLane; 2] {
    [
        EvaluationTestLane::oracle(
            EvaluationOrder::analytic_only(),
            EvaluationTestInput::TensorReduced,
        ),
        EvaluationTestLane::oracle(
            EvaluationOrder::matad_only(None),
            EvaluationTestInput::TensorReduced,
        ),
    ]
}

/// Existing analytic/MATAD oracles, extended by a strict RustRed lane.
#[allow(dead_code)]
pub fn analytic_matad_rustred_lanes(
    rustred_parity: RustRedParityPolicy,
) -> [EvaluationTestLane; 3] {
    let [analytic, matad] = analytic_matad_lanes();
    [
        analytic,
        matad,
        EvaluationTestLane::rustred_scalar(EvaluationTestInput::TensorReduced, rustred_parity),
    ]
}

const FORBIDDEN_SCALAR_FORM_PATH: &str = "/this/path/must/not/be/invoked/by-rustred-acceptance";

fn adjusted_lanes(
    lanes: &[EvaluationTestLane],
    quiet: Option<bool>,
    relative_precision: f64,
    numerical_masses: &HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: &HashMap<usize, Momentum, ahash::RandomState>,
) -> Vec<EvaluationTestLane> {
    lanes
        .iter()
        .cloned()
        .map(|mut lane| {
            lane.evaluation_order
                .adjust(
                    quiet,
                    relative_precision,
                    numerical_masses,
                    &HashMap::default(),
                    numerical_external_momenta,
                )
                .unwrap();
            lane
        })
        .collect()
}

fn prepare_comparison_inputs(
    vakint: &mut TestVakint,
    integra_view: AtomView,
    tensor_prepass: TensorPrepass,
) -> (Atom, Atom) {
    let canonical = vakint.to_canonical(integra_view, true).unwrap();
    let tensor_reduced = match tensor_prepass {
        TensorPrepass::Skip => canonical.clone(),
        TensorPrepass::FeynKit => {
            let original_method = vakint.settings.tensor_reduction_method;
            let original_form_path = vakint.settings.form_exe_path.clone();
            vakint.settings.tensor_reduction_method = TensorReductionMethod::FeynKit;
            vakint.settings.form_exe_path = FORBIDDEN_SCALAR_FORM_PATH.to_owned();
            let reduced = vakint.tensor_reduce(canonical.as_view()).unwrap();
            vakint.settings.tensor_reduction_method = original_method;
            vakint.settings.form_exe_path = original_form_path;
            reduced
        }
    };
    (canonical, tensor_reduced)
}

fn evaluate_lane(
    vakint: &mut TestVakint,
    lane: &EvaluationTestLane,
    canonical: &Atom,
    tensor_reduced: &Atom,
    original_form_path: &str,
) -> Atom {
    vakint.settings.evaluation_order = lane.evaluation_order.clone();
    vakint.settings.form_exe_path = if lane.forbid_form_after_prepass {
        FORBIDDEN_SCALAR_FORM_PATH.to_owned()
    } else {
        original_form_path.to_owned()
    };
    let input = match lane.input {
        EvaluationTestInput::Canonical => canonical.as_view(),
        EvaluationTestInput::TensorReduced => tensor_reduced.as_view(),
    };
    #[cfg(feature = "experimental-rustred")]
    if let Some(experimental) = &lane.experimental_rustred {
        return experimental
            .evaluate_integral(&vakint.vakint, &vakint.settings, input)
            .unwrap_or_else(|error| panic!("experimental candidate evaluation failed: {error}"))
            .value;
    }
    vakint.evaluate_integral(input).unwrap_or_else(|error| {
        panic!(
            "integral evaluation with {} failed: {error}",
            lane.evaluation_order
        )
    })
}

fn assert_exact_raw_rustred_matad_peer(
    vakint: &mut TestVakint,
    lanes: &[EvaluationTestLane],
    canonical: &Atom,
    tensor_reduced: &Atom,
    original_form_path: &str,
) {
    let Some(rustred_input) = lanes
        .iter()
        .find(|lane| lane.rustred_parity == Some(RustRedParityPolicy::ExactMatadBasis))
        .map(|lane| lane.input)
    else {
        return;
    };
    let matad = EvaluationTestLane::oracle(
        EvaluationOrder::matad_only(Some(MATADOptions {
            expand_masters: false,
            ..MATADOptions::default()
        })),
        rustred_input,
    );
    let rustred = EvaluationTestLane {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: vakint::RustRedMasterMode::Retain,
            },
        )]),
        input: rustred_input,
        forbid_form_after_prepass: true,
        rustred_parity: Some(RustRedParityPolicy::ExactMatadBasis),
        #[cfg(feature = "experimental-rustred")]
        experimental_rustred: None,
    };
    let matad_result = evaluate_lane(
        vakint,
        &matad,
        canonical,
        tensor_reduced,
        original_form_path,
    );
    let rustred_result = evaluate_lane(
        vakint,
        &rustred,
        canonical,
        tensor_reduced,
        original_form_path,
    );
    let rustred_result = retained_masters_in_matad_basis(rustred_result, &vakint.settings);
    let difference = (rustred_result - matad_result).together().expand();
    assert!(
        difference.is_zero(),
        "RustRed and MATAD raw master coefficients differ exactly: {difference}"
    );
}

#[allow(unused, clippy::too_many_arguments)]
fn compare_evaluations_impl(
    vakint_default_settings: VakintSettings,
    lanes: &[EvaluationTestLane],
    tensor_prepass: TensorPrepass,
    integra_view: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    rel_threshold: f64,
    max_pull: f64,
    quiet: bool,
) {
    assert!(lanes.len() >= 2, "a comparison needs at least two lanes");
    let python_exe = vakint_default_settings.python_exe_path.clone();
    let lanes = adjusted_lanes(
        lanes,
        Some(quiet),
        rel_threshold * 1.0e-2,
        &numerical_masses,
        &numerical_external_momenta,
    );
    if lanes
        .iter()
        .any(|lane| evaluation_requires_pysecdec(&lane.evaluation_order))
        && !pysecdec_available(&python_exe)
    {
        eprintln!("Skipping test: PySecDec not available.");
        return;
    }

    let settings = VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        evaluation_order: lanes[0].evaluation_order.clone(),
        ..vakint_default_settings
    };
    let original_form_path = settings.form_exe_path.clone();
    let mut vakint = get_vakint(settings);
    let (canonical, tensor_reduced) =
        prepare_comparison_inputs(&mut vakint, integra_view, tensor_prepass);
    assert_exact_raw_rustred_matad_peer(
        &mut vakint,
        &lanes,
        &canonical,
        &tensor_reduced,
        &original_form_path,
    );
    let mut results = Vec::with_capacity(lanes.len());
    for lane in &lanes {
        debug!("Evaluating integral with {}", lane.evaluation_order);
        let evaluated = evaluate_lane(
            &mut vakint,
            lane,
            &canonical,
            &tensor_reduced,
            &original_form_path,
        );
        #[cfg(feature = "experimental-rustred")]
        if env::var_os("VAKINT_ACCEPTANCE_EXACT_DIAGNOSTICS").is_some() {
            log_laurent_diagnostics(
                &lane.evaluation_order.to_string(),
                evaluated.as_view(),
                &vakint.settings.epsilon_symbol,
            );
        }
        let numerical = Vakint::full_numerical_evaluation(
            &vakint.settings,
            evaluated.as_view(),
            &numerical_masses,
            &HashMap::default(),
            Some(&numerical_external_momenta),
        )
        .unwrap_or_else(|error| {
            panic!(
                "numerical evaluation of {} failed: {error}",
                lane.evaluation_order
            )
        });
        results.push((lane.evaluation_order.clone(), numerical));
    }

    let (benchmark_order, (benchmark_central, benchmark_error)) = &results[0];
    for (tested_order, (tested_central, tested_error)) in &results[1..] {
        let combined_error = match (benchmark_error, tested_error) {
            (Some(benchmark), Some(tested)) => Some(benchmark.aggregate_errors(tested).unwrap()),
            (Some(benchmark), None) => Some(benchmark.clone()),
            (None, Some(tested)) => Some(tested.clone()),
            (None, None) => None,
        };
        let (matches, message) = benchmark_central.does_approx_match(
            tested_central,
            combined_error.as_ref(),
            rel_threshold,
            max_pull,
        );
        if !matches || !quiet {
            println!("\n{}\n", "<><><><><>".green());
            println!("Benchmark {benchmark_order}:\n{benchmark_central}");
            if let Some(error) = benchmark_error {
                println!("Benchmark error:\n{error}");
            }
            println!("Tested {tested_order}:\n{tested_central}");
            if let Some(error) = tested_error {
                println!("Tested error:\n{error}");
            }
            println!("{message}");
            println!("\n{}\n", "<><><><><>".green());
        } else {
            info!("Benchmark {benchmark_order}:\n{benchmark_central}");
            info!("Tested {tested_order}:\n{tested_central}");
            info!("{message}");
        }
        assert!(
            matches,
            "{tested_order} does not match benchmark {benchmark_order}: {message}"
        );
    }
}

/// Log only: no replacement of evaluated values or comparison thresholds.
#[cfg(feature = "experimental-rustred")]
pub fn log_laurent_diagnostics(label: &str, value: AtomView, epsilon_name: &str) {
    // Approximate coefficients are not exact zero certificates. Avoid
    // `together` on floats: this pinned upstream version has a denominator-
    // exponent bug in that fallback path. Nonconstant monomials in the 4L
    // finite-part experiment are pole terms; the finite part is not dumped.
    let epsilon = vakint::vakint_parse!(epsilon_name).unwrap();
    for (power, coefficient) in value.coefficient_list::<i8>(&[epsilon]) {
        if power == Atom::num(1) {
            continue;
        }
        let expanded = coefficient.expand();
        let original = coefficient.to_canonical_string();
        let expanded_text = expanded.to_canonical_string();
        eprintln!(
            "LAURENT_DIAGNOSTIC [{label}] {}: expanded_zero={}; original_chars={}; expanded_chars={}; original={}; expanded={}",
            power.to_canonical_string(),
            expanded.is_zero(),
            original.chars().count(),
            expanded_text.chars().count(),
            original.chars().take(8192).collect::<String>(),
            expanded_text.chars().take(8192).collect::<String>(),
        );
    }
}

const MULTI_LANE_TEST_STACK_BYTES: usize = 32 * 1024 * 1024;

pub fn run_multi_lane_acceptance(work: impl FnOnce() + Send + 'static) {
    let handle = std::thread::Builder::new()
        .name("vakint-multi-lane-acceptance".to_owned())
        .stack_size(MULTI_LANE_TEST_STACK_BYTES)
        .spawn(work)
        .unwrap_or_else(|error| panic!("failed to spawn acceptance-test worker: {error}"));
    if let Err(payload) = handle.join() {
        std::panic::resume_unwind(payload);
    }
}

/// Compare multiple scalar-reduction peers on a bounded, test-local stack.
///
/// Symbolica's exact raw-expression normalization can recurse more deeply than
/// the Rust test harness's default worker stack.  Keeping this stack on one
/// short-lived acceptance worker avoids requiring a process-wide
/// `RUST_MIN_STACK` override or inflating every parallel test worker.
#[allow(unused, clippy::too_many_arguments)]
pub fn compare_evaluations(
    vakint_default_settings: VakintSettings,
    lanes: &[EvaluationTestLane],
    tensor_prepass: TensorPrepass,
    integra_view: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    rel_threshold: f64,
    max_pull: f64,
    quiet: bool,
) {
    let lanes = lanes.to_vec();
    let integral = integra_view.to_owned();
    run_multi_lane_acceptance(move || {
        compare_evaluations_impl(
            vakint_default_settings,
            &lanes,
            tensor_prepass,
            integral.as_view(),
            numerical_masses,
            numerical_external_momenta,
            rel_threshold,
            max_pull,
            quiet,
        )
    });
}

/// Compare two algebraically related inputs lane-by-lane.
///
/// This is intentionally separate from [`compare_evaluations`]: the latter
/// compares independent reduction backends for one input, while this helper
/// compares the *same* backend on two inputs.  It is used by the four-loop
/// numerator-equals-propagator probes to assert both of the following facts:
/// each input agrees with the FMFT oracle, and each input agrees with its
/// corresponding peer inside every lane (including the FORM-free RustRed
/// scalar lane).
#[allow(dead_code, clippy::too_many_arguments)]
pub fn compare_input_pair(
    vakint_default_settings: VakintSettings,
    lanes: &[(EvaluationTestLane, EvaluationTestLane)],
    tensor_prepass: TensorPrepass,
    first: AtomView,
    second: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    rel_threshold: f64,
    max_pull: f64,
) {
    compare_input_pair_on(
        None,
        vakint_default_settings,
        lanes,
        tensor_prepass,
        first,
        second,
        numerical_masses,
        numerical_external_momenta,
        rel_threshold,
        max_pull,
    );
}

/// [`compare_input_pair`] on `engine` (see [`get_vakint_on`]).
#[allow(dead_code, clippy::too_many_arguments)]
pub fn compare_input_pair_on(
    engine: Option<Vakint>,
    vakint_default_settings: VakintSettings,
    lanes: &[(EvaluationTestLane, EvaluationTestLane)],
    tensor_prepass: TensorPrepass,
    first: AtomView,
    second: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    rel_threshold: f64,
    max_pull: f64,
) {
    assert!(
        lanes.len() >= 2,
        "a pair comparison needs an independent oracle"
    );
    let lanes = lanes.to_vec();
    let first = first.to_owned();
    let second = second.to_owned();
    run_multi_lane_acceptance(move || {
        let python_exe = vakint_default_settings.python_exe_path.clone();
        let lanes = lanes
            .into_iter()
            .map(|(first, second)| {
                let mut adjusted = adjusted_lanes(
                    &[first, second],
                    Some(true),
                    rel_threshold * 1.0e-2,
                    &numerical_masses,
                    &numerical_external_momenta,
                )
                .into_iter();
                (adjusted.next().unwrap(), adjusted.next().unwrap())
            })
            .collect::<Vec<_>>();
        if lanes
            .iter()
            .flat_map(|(first, second)| [first, second])
            .any(|lane| evaluation_requires_pysecdec(&lane.evaluation_order))
            && !pysecdec_available(&python_exe)
        {
            eprintln!("Skipping pair test: PySecDec not available.");
            return;
        }
        let settings = VakintSettings {
            allow_unknown_integrals: false,
            use_dot_product_notation: true,
            evaluation_order: lanes[0].0.evaluation_order.clone(),
            ..vakint_default_settings
        };
        let original_form_path = settings.form_exe_path.clone();
        let mut vakint = get_vakint_on(engine, settings);
        let (canonical_first, tensor_first) =
            prepare_comparison_inputs(&mut vakint, first.as_view(), tensor_prepass);
        let (canonical_second, tensor_second) =
            prepare_comparison_inputs(&mut vakint, second.as_view(), tensor_prepass);

        let mut first_results = Vec::with_capacity(lanes.len());
        let mut second_results = Vec::with_capacity(lanes.len());
        for (lane, second_lane) in &lanes {
            let first_value = evaluate_lane(
                &mut vakint,
                lane,
                &canonical_first,
                &tensor_first,
                &original_form_path,
            );
            let second_value = evaluate_lane(
                &mut vakint,
                second_lane,
                &canonical_second,
                &tensor_second,
                &original_form_path,
            );
            let first_numerical = Vakint::full_numerical_evaluation(
                &vakint.settings,
                first_value.as_view(),
                &numerical_masses,
                &HashMap::default(),
                Some(&numerical_external_momenta),
            )
            .unwrap_or_else(|error| {
                panic!("numerical evaluation of first pair input failed: {error}")
            });
            let second_numerical = Vakint::full_numerical_evaluation(
                &vakint.settings,
                second_value.as_view(),
                &numerical_masses,
                &HashMap::default(),
                Some(&numerical_external_momenta),
            )
            .unwrap_or_else(|error| {
                panic!("numerical evaluation of second pair input failed: {error}")
            });
            assert!(
                first_numerical
                    .0
                    .get_epsilon_coefficients()
                    .iter()
                    .any(|(_, value)| { value.norm_squared() > Float::with_val(32, 0) }),
                "scaleless/zero numerator-pinch fixture gives vacuous coverage"
            );
            let combined_error = match (&first_numerical.1, &second_numerical.1) {
                (Some(first), Some(second)) => Some(first.aggregate_errors(second).unwrap()),
                (Some(first), None) => Some(first.clone()),
                (None, Some(second)) => Some(second.clone()),
                (None, None) => None,
            };
            let (matches, message) = first_numerical.0.does_approx_match(
                &second_numerical.0,
                combined_error.as_ref(),
                rel_threshold,
                max_pull,
            );
            assert!(
                matches,
                "numerator-equals-propagator pair differs in {}: {message}",
                lane.evaluation_order
            );
            first_results.push((lane.evaluation_order.clone(), first_numerical));
            second_results.push((lane.evaluation_order.clone(), second_numerical));
        }
        let (benchmark_order, (benchmark_central, benchmark_error)) = &first_results[0];
        for (tested_order, (tested_central, tested_error)) in &first_results[1..] {
            let combined_error = match (benchmark_error, tested_error) {
                (Some(first), Some(second)) => Some(first.aggregate_errors(second).unwrap()),
                (Some(first), None) => Some(first.clone()),
                (None, Some(second)) => Some(second.clone()),
                (None, None) => None,
            };
            let (matches, message) = benchmark_central.does_approx_match(
                tested_central,
                combined_error.as_ref(),
                rel_threshold,
                max_pull,
            );
            assert!(
                matches,
                "first pair input: {tested_order} differs from {benchmark_order}: {message}"
            );
        }
        for (tested_order, (tested_central, tested_error)) in &second_results {
            let combined_error = match (benchmark_error, tested_error) {
                (Some(first), Some(second)) => Some(first.aggregate_errors(second).unwrap()),
                (Some(first), None) => Some(first.clone()),
                (None, Some(second)) => Some(second.clone()),
                (None, None) => None,
            };
            let (matches, message) = benchmark_central.does_approx_match(
                tested_central,
                combined_error.as_ref(),
                rel_threshold,
                max_pull,
            );
            assert!(
                matches,
                "cross-backend numerator/pinch comparison {tested_order}: {message}"
            );
        }
    });
}

// EvaluationOrder::analytic_only()

#[allow(unused, clippy::too_many_arguments)]
pub fn compare_two_evaluations(
    vakint_default_settings: VakintSettings,
    evaluation_orders: ((&EvaluationOrder, bool), (&EvaluationOrder, bool)),
    integra_view: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    rel_threshold: f64,
    max_pull: f64,
    quiet: bool,
) {
    let python_exe = vakint_default_settings.python_exe_path.clone();
    let mut mod_evaluation_order_a = evaluation_orders.0.0.clone();
    let mut mod_evaluation_order_b = evaluation_orders.1.0.clone();
    for eval_order in [&mut mod_evaluation_order_a, &mut mod_evaluation_order_b] {
        eval_order
            .adjust(
                Some(quiet),
                rel_threshold * 1.0e-2,
                &numerical_masses,
                &HashMap::default(),
                &numerical_external_momenta,
            )
            .unwrap();
    }

    // First perform the first evaluation type

    let mut vakint_analytic_settings = VakintSettings {
        allow_unknown_integrals: false,
        use_dot_product_notation: true,
        mu_r_sq_symbol: "mursq".into(),
        integral_normalization_factor: LoopNormalizationFactor::pySecDec,
        evaluation_order: mod_evaluation_order_a.clone(),
        ..vakint_default_settings
    };
    if evaluation_requires_pysecdec(&mod_evaluation_order_a)
        || evaluation_requires_pysecdec(&mod_evaluation_order_b)
    {
        require_pysecdec_tests();
        assert!(
            pysecdec_available(&python_exe),
            "Manual PySecDec validation requires pySecDec in interpreter {python_exe}"
        );
    }
    let mut vakint = get_vakint(vakint_analytic_settings);

    let mut eval_params = HashMap::default();
    if numerical_masses.contains_key("user_space::muv") {
        eval_params.insert(
            "user_space::muv".into(),
            numerical_masses
                .get("user_space::muv")
                .unwrap_or_else(|| panic!("user_space::muv not found in numerical_masses"))
                .to_owned(),
        );
    } else {
        eval_params.insert(
            "muvsq".into(),
            numerical_masses
                .get("muvsq")
                .unwrap_or_else(|| panic!("muvsq not found in numerical_masses"))
                .to_owned(),
        );
    }
    eval_params.insert(
        "mursq".into(),
        numerical_masses
            .get("mursq")
            .unwrap_or_else(|| panic!("mursq not found in numerical_masses"))
            .to_owned(),
    );

    let integral = vakint.to_canonical(integra_view, true).unwrap();

    let integral_reduced = if [evaluation_orders.0, evaluation_orders.1]
        .iter()
        .any(|(_a, do_reduction)| *do_reduction)
    {
        vakint.tensor_reduce(integral.as_view()).unwrap()
    } else {
        integral.clone()
    };

    debug!(
        "Evaluating integral with evaluation order: {}",
        format!("{}", mod_evaluation_order_a).green(),
    );
    let benchmark_evaluated_integral = match vakint.evaluate_integral(if evaluation_orders.0.1 {
        integral_reduced.as_view()
    } else {
        integral.as_view()
    }) {
        Ok(eval) => eval,
        Err(e) => {
            panic!(
                "Error during benchmark integral evaluation with {} :: error :\n{}",
                format!("{}", mod_evaluation_order_a).red(),
                e
            );
        }
    };

    let (benchmark_central, benchmark_error) = match Vakint::full_numerical_evaluation(
        &vakint.settings,
        benchmark_evaluated_integral.as_view(),
        &eval_params,
        &HashMap::default(),
        Some(&numerical_external_momenta),
    ) {
        Ok(eval) => eval,
        Err(e) => {
            panic!(
                "Error during numerical evaluation of benchmark result with {} :: error:\n{}",
                format!("{}", mod_evaluation_order_a).red(),
                e
            );
        }
    };
    debug!(
        "Benchmark {} :: central :\n{}",
        format!("{}", mod_evaluation_order_a).green(),
        benchmark_central.clone()
    );
    if let Some(err) = &benchmark_error {
        debug!(
            "Benchmark {} :: error   :\n{}",
            format!("{}", mod_evaluation_order_a).green(),
            err.clone()
        );
    }

    // Now perform the second evaluation
    vakint.settings.evaluation_order = mod_evaluation_order_b.clone();
    debug!(
        "Evaluating integral with evaluation order: {}",
        format!("{}", mod_evaluation_order_b).green(),
    );
    let comparison_eval = match vakint.evaluate_integral(if evaluation_orders.1.1 {
        integral_reduced.as_view()
    } else {
        integral.as_view()
    }) {
        Ok(eval) => eval,
        Err(e) => {
            panic!(
                "Error during comparison valuation with: {} :: error :\n{}",
                format!("{}", mod_evaluation_order_b).red(),
                e
            );
        }
    };
    let (tested_central, tested_error) = match Vakint::full_numerical_evaluation(
        &vakint.settings,
        comparison_eval.as_view(),
        &eval_params,
        &HashMap::default(),
        Some(&numerical_external_momenta),
    ) {
        Ok(eval) => eval,
        Err(e) => {
            panic!(
                "Error during numerical evaluation of benchmark result with {} :: error:\n{}",
                format!("{}", mod_evaluation_order_b).red(),
                e
            );
        }
    };
    debug!(
        "Tested {} :: central :\n{}",
        format!("{}", mod_evaluation_order_b).green(),
        tested_central.clone()
    );
    if let Some(err) = &tested_error {
        debug!(
            "Tested {} :: error   :\n{}",
            format!("{}", mod_evaluation_order_b).green(),
            err.clone()
        );
    }

    let mut combined_error = match (&benchmark_error, &tested_error) {
        (Some(b), Some(t)) => Some(b.aggregate_errors(t).unwrap()),
        (Some(b), None) => Some(b.clone()),
        (None, Some(t)) => Some(t.clone()),
        (None, None) => None,
    };
    let (matches, msg) = benchmark_central.does_approx_match(
        &tested_central,
        combined_error.as_ref(),
        rel_threshold,
        max_pull,
    );
    if !matches || !quiet {
        println!("\n{}\n", "<><><><><>".green());
        println!(
            "Benchmark {} :: central :\n{}",
            format!("{}", mod_evaluation_order_a).green(),
            benchmark_central
        );
        if let Some(err) = &benchmark_error {
            println!(
                "Benchmark {} :: error   :\n{}",
                format!("{}", mod_evaluation_order_a).green(),
                err
            );
        }
        println!(
            "Tested {} :: central :\n{}",
            format!("{}", mod_evaluation_order_b).green(),
            tested_central
        );
        if let Some(err) = &tested_error {
            println!(
                "Tested {} :: error   :\n{}",
                format!("{}", mod_evaluation_order_b).green(),
                err
            );
        }
        println!("{}", msg);
        println!("\n{}\n", "<><><><><>".green());
    } else {
        println!("\n{}\n", "<><><><><>".green());
        info!(
            "Benchmark {} :: central :\n{}",
            format!("{}", mod_evaluation_order_a).green(),
            benchmark_central
        );
        if let Some(err) = &benchmark_error {
            info!(
                "Benchmark {} :: error   :\n{}",
                format!("{}", mod_evaluation_order_a).green(),
                err
            );
        }
        info!(
            "Tested {} :: central :\n{}",
            format!("{}", mod_evaluation_order_b).green(),
            tested_central
        );
        if let Some(err) = &tested_error {
            info!(
                "Tested {} :: error   :\n{}",
                format!("{}", mod_evaluation_order_b).green(),
                err
            );
        }
        info!("{}", msg);
        println!("\n{}\n", "<><><><><>".green());
    }
    assert!(matches, "Benchmark and numerical result do not match.");
}

#[allow(unused, clippy::too_many_arguments)]
fn compare_vakint_evaluations_vs_reference_impl(
    engine: Option<Vakint>,
    vakint_default_settings: VakintSettings,
    lanes: &[EvaluationTestLane],
    tensor_prepass: TensorPrepass,
    integra_view: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    expected_output: Vec<(i64, (String, String))>,
    prec: u32,
    finite_digits: u32,
    max_pull: f64,
) {
    assert!(!lanes.is_empty(), "a reference comparison needs a lane");
    assert!(
        finite_digits <= prec,
        "finite coefficients are compared to at most the pole digits"
    );
    let python_exe = vakint_default_settings.python_exe_path.clone();
    let lanes = adjusted_lanes(
        lanes,
        None,
        10.0_f64.powi(-(prec as i32)),
        &numerical_masses,
        &numerical_external_momenta,
    );
    if lanes
        .iter()
        .any(|lane| evaluation_requires_pysecdec(&lane.evaluation_order))
        && !pysecdec_available(&python_exe)
    {
        eprintln!("Skipping test: PySecDec not available.");
        return;
    }

    let settings = VakintSettings {
        allow_unknown_integrals: true,
        use_dot_product_notation: true,
        mu_r_sq_symbol: vakint_default_settings.mu_r_sq_symbol.clone(),
        run_time_decimal_precision: prec,
        evaluation_order: lanes[0].evaluation_order.clone(),
        ..vakint_default_settings
    };
    let original_form_path = settings.form_exe_path.clone();
    let mut vakint = get_vakint_on(engine, settings);
    let (canonical, tensor_reduced) =
        prepare_comparison_inputs(&mut vakint, integra_view, tensor_prepass);
    assert_exact_raw_rustred_matad_peer(
        &mut vakint,
        &lanes,
        &canonical,
        &tensor_reduced,
        &original_form_path,
    );

    let binary_prec: u32 = ((prec.max(16) as f64) * LOG2_10).floor() as u32;
    let reference = NumericalEvaluationResult::from_values(
        expected_output
            .iter()
            .map(|(epsilon_power, (real, imaginary))| {
                (
                    *epsilon_power,
                    Complex::new(
                        Float::parse(real.as_str(), Some(binary_prec)).unwrap(),
                        Float::parse(imaginary.as_str(), Some(binary_prec)).unwrap(),
                    ),
                )
            })
            .collect(),
        prec,
    );

    for lane in &lanes {
        let evaluated = evaluate_lane(
            &mut vakint,
            lane,
            &canonical,
            &tensor_reduced,
            &original_form_path,
        );
        let (result, error) = Vakint::full_numerical_evaluation(
            &vakint.settings,
            evaluated.as_view(),
            &numerical_masses,
            &HashMap::default(),
            Some(&numerical_external_momenta),
        )
        .unwrap_or_else(|evaluation_error| {
            panic!(
                "numerical evaluation of {} failed: {evaluation_error}",
                lane.evaluation_order
            )
        });
        let (matches, message) = matches_reference(
            &result,
            error.as_ref(),
            &reference,
            prec,
            finite_digits,
            max_pull,
        );
        if !matches {
            println!("Result from {}:\n{}", lane.evaluation_order, result);
            if let Some(error) = &error {
                println!("Error:\n{error}");
            }
            println!("Reference:\n{reference}");
            println!("{message}");
        } else {
            debug!("Result from {}:\n{}", lane.evaluation_order, result);
            debug!("Reference:\n{reference}");
        }
        assert!(
            matches,
            "{} does not match the Vakint reference: {message}",
            lane.evaluation_order
        );
    }
}

/// The coefficients of `value` at negative powers of ε (`finite == false`)
/// or at non-negative ones (`finite == true`), declared at `digits`.
fn epsilon_orders(
    value: &NumericalEvaluationResult,
    finite: bool,
    digits: u32,
) -> NumericalEvaluationResult {
    NumericalEvaluationResult::from_values(
        value
            .get_epsilon_coefficients()
            .into_iter()
            .filter(|(power, _)| (*power >= 0) == finite)
            .collect(),
        digits,
    )
}

/// The tracked accuracy of `result`, read on the original coefficients before
/// [`epsilon_orders`] rebuilds them from their midpoints: a coefficient
/// compared at `digits` (`prec` for the poles, `finite_digits` from ε^0 on)
/// achieves at least `digits - 2` significant digits, the precision that the
/// comparison threshold `10^(2-digits)` reads, in every component that is not
/// an exact zero or a negligible imaginary zero. A coefficient below the
/// requested precision carries its precision warning, and no warning reports
/// fewer digits than its order is compared at.
fn tracked_accuracy(
    result: &NumericalEvaluationResult,
    prec: u32,
    finite_digits: u32,
) -> Result<(), String> {
    let compared = |power: i64| if power < 0 { prec } else { finite_digits };
    for (&power, coefficient) in result.coefficients() {
        let needed = compared(power).saturating_sub(2);
        let precision = coefficient.precision();
        let negligible = coefficient.imaginary_negligible_zero();
        let mut achieved = None::<u32>;
        for (part, component, skip) in [
            ("Re", precision.real(), false),
            ("Im", precision.imaginary(), negligible),
        ] {
            if component.exact_zero() || skip {
                continue;
            }
            let digits = component.significant_digits().unwrap_or(0);
            if digits < needed {
                return Err(format!(
                    "ε^{power} {part}: {digits} significant digits achieved, {needed} needed"
                ));
            }
            achieved = Some(achieved.map_or(digits, |least| least.min(digits)));
        }
        if let Some(achieved) = achieved
            && achieved < result.requested_decimal_precision()
            && !result.warnings().iter().any(|warning| {
                warning.epsilon_power == Some(power) && warning.achieved_decimal_precision.is_some()
            })
        {
            return Err(format!(
                "ε^{power}: {achieved} digits achieved below the requested {} without a precision warning",
                result.requested_decimal_precision()
            ));
        }
    }
    for warning in result.warnings() {
        let needed = compared(warning.epsilon_power.unwrap_or(-1)).saturating_sub(2);
        if warning
            .achieved_decimal_precision
            .is_some_and(|achieved| achieved < needed)
        {
            return Err(format!("precision warning: {}", warning.message));
        }
    }
    Ok(())
}

/// Match `result` against `reference`: the poles to `prec` digits, with the
/// relative threshold `10^(2-prec)`, and the coefficients from ε^0 on to
/// `finite_digits`, with `10^(2-finite_digits)`. Both use `max_pull`. A result
/// without a separate statistical error must first pass [`tracked_accuracy`].
fn matches_reference(
    result: &NumericalEvaluationResult,
    error: Option<&NumericalEvaluationResult>,
    reference: &NumericalEvaluationResult,
    prec: u32,
    finite_digits: u32,
    max_pull: f64,
) -> (bool, String) {
    if error.is_none()
        && let Err(message) = tracked_accuracy(result, prec, finite_digits)
    {
        return (false, format!("tracked accuracy: {message}"));
    }
    for (finite, digits) in [(false, prec), (true, finite_digits)] {
        let error = error.map(|error| epsilon_orders(error, finite, digits));
        let (matches, message) = epsilon_orders(result, finite, digits).does_approx_match(
            &epsilon_orders(reference, finite, digits),
            error.as_ref(),
            0.1_f64.powi((digits as i32) - 2),
            max_pull,
        );
        if !matches {
            return (false, format!("{message} (compared to {digits} digits)"));
        }
    }
    (true, "matches!".into())
}

/// Compare multiple scalar-reduction peers to one fixed reference on the same
/// bounded, test-local stack as [`compare_evaluations`].
#[allow(unused, clippy::too_many_arguments)]
pub fn compare_vakint_evaluations_vs_reference(
    vakint_default_settings: VakintSettings,
    lanes: &[EvaluationTestLane],
    tensor_prepass: TensorPrepass,
    integra_view: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    expected_output: Vec<(i64, (String, String))>,
    prec: u32,
    max_pull: f64,
) {
    compare_vakint_evaluations_vs_reference_on(
        None,
        vakint_default_settings,
        lanes,
        tensor_prepass,
        integra_view,
        numerical_masses,
        numerical_external_momenta,
        expected_output,
        prec,
        prec,
        max_pull,
    );
}

/// [`compare_vakint_evaluations_vs_reference`] on `engine` (see
/// [`get_vakint_on`]), with the coefficients from ε^0 on compared to
/// `finite_digits` and the poles to `prec`.
#[allow(unused, clippy::too_many_arguments)]
pub fn compare_vakint_evaluations_vs_reference_on(
    engine: Option<Vakint>,
    vakint_default_settings: VakintSettings,
    lanes: &[EvaluationTestLane],
    tensor_prepass: TensorPrepass,
    integra_view: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    expected_output: Vec<(i64, (String, String))>,
    prec: u32,
    finite_digits: u32,
    max_pull: f64,
) {
    let lanes = lanes.to_vec();
    let integral = integra_view.to_owned();
    run_multi_lane_acceptance(move || {
        compare_vakint_evaluations_vs_reference_impl(
            engine,
            vakint_default_settings,
            &lanes,
            tensor_prepass,
            integral.as_view(),
            numerical_masses,
            numerical_external_momenta,
            expected_output,
            prec,
            finite_digits,
            max_pull,
        )
    });
}

#[allow(unused, clippy::too_many_arguments)]
pub fn compare_vakint_evaluation_vs_reference(
    vakint_default_settings: VakintSettings,
    evaluation_order: EvaluationOrder,
    integra_view: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    expected_output: Vec<(i64, (String, String))>,
    prec: u32,
    max_pull: f64,
) {
    compare_vakint_evaluation_vs_reference_with_finite_digits(
        vakint_default_settings,
        evaluation_order,
        integra_view,
        numerical_masses,
        numerical_external_momenta,
        expected_output,
        prec,
        prec,
        max_pull,
    );
}

/// [`compare_vakint_evaluation_vs_reference`] with the poles compared to
/// `prec` digits and the coefficients from ε^0 on to `finite_digits`.
#[allow(unused, clippy::too_many_arguments)]
pub fn compare_vakint_evaluation_vs_reference_with_finite_digits(
    vakint_default_settings: VakintSettings,
    evaluation_order: EvaluationOrder,
    integra_view: AtomView,
    numerical_masses: HashMap<String, Float, ahash::RandomState>,
    numerical_external_momenta: HashMap<usize, Momentum, ahash::RandomState>,
    expected_output: Vec<(i64, (String, String))>,
    prec: u32,
    finite_digits: u32,
    max_pull: f64,
) {
    compare_vakint_evaluations_vs_reference_on(
        None,
        vakint_default_settings,
        &[EvaluationTestLane::oracle(
            evaluation_order,
            EvaluationTestInput::TensorReduced,
        )],
        TensorPrepass::FeynKit,
        integra_view,
        numerical_masses,
        numerical_external_momenta,
        expected_output,
        prec,
        finite_digits,
        max_pull,
    );
}
