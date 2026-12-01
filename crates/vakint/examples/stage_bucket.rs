//! One bucket job of the vakint stage split (A8 of the stage design): read
//! every `*.lowered.vks` capture of a directory (stage c) output, possibly
//! of many graphs), merge them, reduce once (stage d)) and finalise once
//! (stage e)), and publish `<bucket>.reduced.vks`, `<bucket>.series.txt`,
//! `<bucket>.stats.json` (`vakint.p-stage-stats.v1`) and a receipt as one
//! generation behind the link `<bucket>.current` in the output
//! directory ([`vakint::stages::run_bucket_directory`]). Nothing is written
//! when a stage refuses.
//!
//! The p library comes from `VAKINT_P_LIBRARY` (the package the captures were
//! lowered with: their headers bind the library identity), the settings are
//! RustRed only, with ε, μ², normalisation and dot notation taken from the
//! first capture's header.
//!
//! ```text
//! cargo run --profile ci-optim -p vakint --example stage_bucket -- \
//!     (--input DIR | --manifest FILE) --output DIR --bucket NAME --required-order N \
//!     [--threads N] [--master-mode symbolic|retain] [--require-stated-inputs] \
//!     [--requests-in-flight K [--threads-per-request T] [--memory-budget-gib M [--request-memory-gib R]]
//!      [--capture-readers C]]
//! ```
//!
//! `--requests-in-flight K` (default 1: one request after another) runs up to
//! `K` RustRed requests of the bucket at once, with `T` threads each (default
//! `N / K`), and reads the captures on `C` threads (default `N`) ahead of the
//! merge ([`vakint::PRequestConcurrency`]); with `--memory-budget-gib M` a request
//! is started only while the resident memory plus `R` GiB (default `M / K`)
//! stays within `M` GiB. The outputs are identical for every setting.
//!
//! Prints the statistics path; exits nonzero with the error on a refusal.

use std::path::PathBuf;
use std::process::ExitCode;

use vakint::stages::{self, FinalizeOptions, ReduceOptions};
use vakint::{
    EvaluationMethod, EvaluationOrder, PRequestConcurrency, RustRedEvaluationOptions,
    RustRedMasterMode, Vakint, VakintSettings,
};

const USAGE: &str = "usage: stage_bucket (--input DIR | --manifest FILE) --output DIR --bucket NAME \
                     --required-order N [--threads N] [--master-mode symbolic|retain] [--require-stated-inputs] \
                     [--requests-in-flight K [--threads-per-request T] [--memory-budget-gib M [--request-memory-gib R]] \
                     [--capture-readers C]]";

struct Arguments {
    /// `--input DIR` ([`stages::run_bucket_directory`]) or `--manifest FILE`
    /// ([`stages::run_bucket_manifest`]; the inputs next to it).
    input: PathBuf,
    manifest: bool,
    output: PathBuf,
    bucket: String,
    required_order: i64,
    threads: usize,
    master_mode: RustRedMasterMode,
    require_stated_inputs: bool,
    concurrency: PRequestConcurrency,
}

fn arguments() -> Result<Arguments, String> {
    let mut input = None;
    let mut manifest = None;
    let mut output = None;
    let mut bucket = None;
    let mut required_order = None;
    let mut threads = 1;
    let mut master_mode = RustRedMasterMode::Symbolic;
    let mut require_stated_inputs = false;
    let mut concurrency = PRequestConcurrency::sequential();
    let mut arguments = std::env::args().skip(1);
    while let Some(flag) = arguments.next() {
        let mut value = || {
            arguments
                .next()
                .ok_or_else(|| format!("{flag} needs a value\n{USAGE}"))
        };
        match flag.as_str() {
            "--input" => input = Some(PathBuf::from(value()?)),
            "--manifest" => manifest = Some(PathBuf::from(value()?)),
            "--output" => output = Some(PathBuf::from(value()?)),
            "--bucket" => bucket = Some(value()?),
            "--required-order" => {
                let text = value()?;
                required_order = Some(
                    text.parse()
                        .map_err(|_| format!("--required-order {text:?} is no integer"))?,
                );
            }
            "--threads" => {
                let text = value()?;
                threads = text
                    .parse()
                    .ok()
                    .filter(|threads| *threads > 0)
                    .ok_or_else(|| format!("--threads {text:?} is no positive integer"))?;
            }
            "--master-mode" => {
                master_mode = match value()?.as_str() {
                    "symbolic" => RustRedMasterMode::Symbolic,
                    "retain" => RustRedMasterMode::Retain,
                    other => return Err(format!("--master-mode {other:?}: symbolic or retain")),
                }
            }
            "--require-stated-inputs" => require_stated_inputs = true,
            "--requests-in-flight" | "--threads-per-request" | "--capture-readers" => {
                let text = value()?;
                let number = text
                    .parse::<usize>()
                    .ok()
                    .filter(|number| *number > 0)
                    .ok_or_else(|| format!("{flag} {text:?} is no positive integer"))?;
                match flag.as_str() {
                    "--requests-in-flight" => concurrency.max_in_flight = number,
                    "--threads-per-request" => concurrency.threads_per_request = number,
                    _ => concurrency.capture_readers = number,
                }
            }
            "--memory-budget-gib" | "--request-memory-gib" => {
                let text = value()?;
                let gib = text
                    .parse::<f64>()
                    .ok()
                    .filter(|gib| gib.is_finite() && *gib > 0.0)
                    .ok_or_else(|| format!("{flag} {text:?} is no positive number"))?;
                let bytes = (gib * (1u64 << 30) as f64) as u64;
                if flag == "--memory-budget-gib" {
                    concurrency.memory_budget_bytes = bytes;
                } else {
                    concurrency.request_memory_bytes = bytes;
                }
            }
            "--help" | "-h" => return Err(USAGE.to_owned()),
            other => return Err(format!("unknown argument {other:?}\n{USAGE}")),
        }
    }
    let missing = |name: &str| format!("{name} is required\n{USAGE}");
    let (input, manifest) = match (input, manifest) {
        (Some(input), None) => (input, false),
        (None, Some(manifest)) => (manifest, true),
        _ => return Err(format!("exactly one of --input and --manifest\n{USAGE}")),
    };
    Ok(Arguments {
        input,
        manifest,
        output: output.ok_or_else(|| missing("--output"))?,
        bucket: bucket.ok_or_else(|| missing("--bucket"))?,
        required_order: required_order.ok_or_else(|| missing("--required-order"))?,
        threads,
        master_mode,
        require_stated_inputs,
        concurrency,
    })
}

fn run() -> Result<PathBuf, String> {
    let arguments = arguments()?;
    let Some(package) = std::env::var_os("VAKINT_P_LIBRARY") else {
        return Err(
            "VAKINT_P_LIBRARY is unset: name the p package the captures were lowered with".into(),
        );
    };
    let vakint = Vakint::new().map_err(|error| error.to_string())?;
    let settings = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: arguments.master_mode,
            },
        )]),
        n_cores: arguments.threads,
        p_request_concurrency: arguments.concurrency,
        ..VakintSettings::default()
    };
    eprintln!(
        "stage_bucket: bucket {} from {} (p package {}, required order {}, {} threads, {:?})",
        arguments.bucket,
        arguments.input.display(),
        PathBuf::from(package).display(),
        arguments.required_order,
        arguments.threads,
        arguments.master_mode
    );
    if !arguments.concurrency.is_sequential() {
        eprintln!("stage_bucket: {:?}", arguments.concurrency);
    }
    let run = if arguments.manifest {
        stages::run_bucket_manifest
    } else {
        stages::run_bucket_directory
    };
    let stats = run(
        &vakint,
        &settings,
        &arguments.input,
        &arguments.output,
        &arguments.bucket,
        &ReduceOptions::default(),
        &if arguments.require_stated_inputs {
            FinalizeOptions::new(arguments.required_order).requiring_stated_inputs()
        } else {
            FinalizeOptions::new(arguments.required_order)
        },
    )
    .map_err(|error| error.to_string())?;
    eprintln!(
        "stage_bucket: {} captures, {} rows in, {} rows out; {} RustRed requests; exact through {}; {:.2} s",
        stats.captures,
        stats.merge.rows_in,
        stats.merge.rows_out,
        stats.reduce.requests,
        stats.finalize.exact_through,
        stats.resources.wall_seconds
    );
    Ok(arguments
        .output
        .join(format!("{}.current", arguments.bucket))
        .join(format!("{}.stats.json", arguments.bucket)))
}

fn main() -> ExitCode {
    match run() {
        Ok(path) => {
            println!("{}", path.display());
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("stage_bucket: {error}");
            ExitCode::FAILURE
        }
    }
}
