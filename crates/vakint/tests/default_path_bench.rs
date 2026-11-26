//! Protocol P of the stage design (section 8.4): the inline default path
//! (`RemainderBoundary::evaluate_with_stats`) on recorded boundaries, timed,
//! with the blake3 of every value's expanded canonical string. Built as an
//! integration test so that the same file compiles against the base revision
//! and the branch (it names only API that both have), and links the library
//! without `cfg(test)` code.
//!
//! Ignored; run with `--ignored --nocapture` and
//! - `VAKINT_TEST_STAGE_BOUNDARIES`: colon-separated boundary record files;
//! - `VAKINT_P_LIBRARY`: the p-library package;
//! - `VAKINT_BENCH_REPEATS` (default 3): timed rounds after one untimed
//!   warm-up round (the library load and the first RustRed requests).
//!
//! Set `VAKINT_P_REQUEST_MEMO=off` so that every round reduces its requests.

use std::time::Instant;

use symbolica::atom::AtomCore;
use vakint::p_integral::{BoundaryOptions, read_boundary_record};
use vakint::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, Vakint, VakintSettings,
};

/// The settings GammaLoop's R* records are evaluated with (as the stage
/// fixture tests use them).
fn record_settings(terms: i64) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Retain,
            },
        )]),
        form_exe_path: "/rustred-p-integrals-must-not-call-form".into(),
        epsilon_symbol: "gammalooprs::ε".into(),
        mu_r_sq_symbol: "gammalooprs::μᵣ²".into(),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: terms,
        run_time_decimal_precision: 40,
        use_dot_product_notation: false,
        n_cores: 1,
        ..VakintSettings::default()
    }
}

#[test]
#[ignore = "protocol P timing; needs VAKINT_TEST_STAGE_BOUNDARIES and VAKINT_P_LIBRARY"]
fn default_path_bench() {
    let Some(files) = std::env::var_os("VAKINT_TEST_STAGE_BOUNDARIES") else {
        eprintln!("default_path_bench: VAKINT_TEST_STAGE_BOUNDARIES unset, skipped");
        return;
    };
    let repeats = std::env::var("VAKINT_BENCH_REPEATS")
        .ok()
        .and_then(|value| value.parse::<usize>().ok())
        .unwrap_or(3);
    let vakint = Vakint::new().unwrap();
    let records = std::env::split_paths(&files)
        .map(|path| {
            let name = path.file_name().unwrap().to_string_lossy().into_owned();
            (name, read_boundary_record(&path).unwrap())
        })
        .collect::<Vec<_>>();
    let mut totals = Vec::new();
    for round in 0..=repeats {
        let mut total = 0.0;
        for (name, record) in &records {
            let settings = record_settings(record.epsilon_terms.unwrap_or(2));
            let before = vakint::timing::Snapshot::now();
            let clock = Instant::now();
            let value = record
                .boundary
                .evaluate_with_stats(&vakint, &settings, BoundaryOptions::default())
                .map(|(value, _)| value.expand().to_canonical_string());
            let wall = clock.elapsed().as_secs_f64();
            let delta = before.elapsed();
            total += wall;
            eprintln!(
                "BENCH round {round}{} {name}: wall {wall:.4} s reduce {:.4} s lower {:.4} s finalize {:.4} s value {}",
                if round == 0 { " (warm-up)" } else { "" },
                delta.reduce_seconds,
                delta.lower_seconds,
                delta.finalize_seconds(),
                match value {
                    Ok(text) => format!("blake3 {}", blake3::hash(text.as_bytes()).to_hex()),
                    Err(error) => format!("error {error}"),
                }
            );
        }
        if round > 0 {
            totals.push(total);
        }
        eprintln!("BENCH round {round} total {total:.4} s");
    }
    totals.sort_by(f64::total_cmp);
    if let Some(median) = totals.get(totals.len() / 2) {
        eprintln!(
            "BENCH median total {median:.4} s over {} rounds (min {:.4} max {:.4})",
            totals.len(),
            totals[0],
            totals[totals.len() - 1]
        );
    }
}
