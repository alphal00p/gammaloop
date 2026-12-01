//! Replay one factorized record (the text form `pint6.factorized-numerator`)
//! through `evaluate_factorized_ports`, the entry an R* two-point row term
//! calls, with the settings of that call: a GammaLoop UV engine with the
//! RustRed method first (symbolic masters), Forcer second, MSbar, one core,
//! FeynKit, and `--terms` Laurent terms.
//!
//!   row_record_replay <record file> <p library directory> [--terms N]
//!
//! With `VAKINT_P_PHASES=1` vakint prints its stage split and the expression
//! sizes; with `VAKINT_DUMP_ORDERED_REQUEST=<dir>` and
//! `VAKINT_DUMP_ORDERED_REQUEST_ONLY=1` the first p request is written and
//! ends the evaluation (the request build alone). One line `REPLAY ...` on
//! stdout: wall seconds, peak resident memory, outcome.

use std::time::Instant;

use vakint::p_integral::factorized::{FactorizedNumerator, evaluate_factorized_ports};
use vakint::{
    EvaluationMethod, EvaluationOrder, ForcerOptions, InputFloatRationalizationPrecision,
    LoopNormalizationFactor, PMasterBasis, RustRedEvaluationOptions, RustRedMasterMode,
    TensorReductionMethod, Vakint, VakintSettings,
};

/// `VmHWM` of this process in KiB (0 when unreadable).
fn peak_kib() -> u64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|status| {
            status
                .lines()
                .find(|line| line.starts_with("VmHWM:"))
                .and_then(|line| line.split_whitespace().nth(1))
                .and_then(|value| value.parse().ok())
        })
        .unwrap_or(0)
}

/// The settings of a GammaLoop UV engine of the background-field beta
/// (`GammaVakintSettings::true_settings` with the RustRed and Forcer methods,
/// MSbar, one core), `terms` Laurent terms.
fn row_settings(terms: i64) -> VakintSettings {
    VakintSettings {
        form_exe_path: std::env::var("FORM_PATH").unwrap_or_else(|_| "form".into()),
        forcer_cache: true,
        python_exe_path: "python3".into(),
        rustred_artifact_path: None,
        n_cores: 1,
        p_master_basis: PMasterBasis::Original,
        allow_unknown_master_coefficients: vakint::allow_unknown_master_coefficients_default(),
        verify_numerator_identification: false,
        run_time_decimal_precision: 100,
        allow_unknown_integrals: false,
        clean_tmp_dir: true,
        precision_for_input_float_rationalization:
            InputFloatRationalizationPrecision::FullPrecision,
        evaluation_order: EvaluationOrder(vec![
            EvaluationMethod::RustRed(RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            }),
            EvaluationMethod::Forcer(ForcerOptions {
                master_mode: RustRedMasterMode::Symbolic,
            }),
        ]),
        tensor_reduction_method: TensorReductionMethod::FeynKit,
        use_dot_product_notation: false,
        temporary_directory: None,
        epsilon_symbol: "gammalooprs::ε".into(),
        mu_r_sq_symbol: "gammalooprs::μᵣ²".into(),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: terms,
        ..VakintSettings::default()
    }
}

fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() < 3 {
        eprintln!("usage: row_record_replay <record file> <p library directory> [--terms N]");
        std::process::exit(2);
    }
    let mut terms = 6_i64;
    let mut rest = args[3..].iter();
    while let Some(flag) = rest.next() {
        match flag.as_str() {
            "--terms" => {
                terms = rest
                    .next()
                    .and_then(|value| value.parse().ok())
                    .expect("--terms N");
            }
            other => panic!("unknown argument {other}"),
        }
    }
    let started = Instant::now();
    let text = std::fs::read_to_string(&args[1]).expect("record file");
    let record = FactorizedNumerator::from_text(&text).expect("a factorized record");
    let parsed = started.elapsed().as_secs_f64();
    let mut vakint = Vakint::new().expect("vakint");
    vakint
        .load_p_library_directory(&args[2], false)
        .expect("p library");
    let loaded = started.elapsed().as_secs_f64();
    let settings = row_settings(terms);
    let prefactor = record.prefactor.total();
    eprintln!(
        "REPLAY start record={} loops={} edges={} parse_s={parsed:.3} load_s={:.3}",
        args[1],
        record.loops(),
        record.edges.len(),
        loaded - parsed
    );
    let entered = Instant::now();
    let outcome = evaluate_factorized_ports(&vakint, &settings, &record, &prefactor);
    let wall = entered.elapsed().as_secs_f64();
    let (status, detail) = match &outcome {
        Ok(value) => (
            "ok",
            format!("value_bytes={}", value.value.as_view().get_byte_size()),
        ),
        Err(error) => (
            "error",
            format!("error={:?}", error.to_string().lines().next().unwrap_or("")),
        ),
    };
    println!(
        "REPLAY status={status} wall_s={wall:.3} peak_kib={} {detail}",
        peak_kib()
    );
}
