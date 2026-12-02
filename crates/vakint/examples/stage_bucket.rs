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
//!     [--requests-in-flight K [--threads-per-request T] [--memory-budget-gib M
//!      [--request-memory-gib R | --request-memory-per-input-kib P [--request-memory-per-input-thread-kib Q]]]
//!      [--capture-readers C]]
//! ```
//!
//! `--requests-in-flight K` (default 1: one request after another) runs up to
//! `K` RustRed requests of the bucket at once, their `N` threads split by cost
//! (or `T` each), and reads the captures on `C` threads (default `N`) ahead of
//! the merge ([`vakint::PRequestConcurrency`]); with `--memory-budget-gib M` a
//! request is started only while the resident memory plus the reserves of the
//! requests in flight and its own (`R` GiB each, or `P` KiB per input entry,
//! default 3, plus `Q` KiB per entry and thread beyond the first, default
//! 0.3125) stay within `M` GiB, the threads of a request lowered until its
//! reserve fits. The outputs are identical for every setting.
//!
//! `--merge-only MODE` (directory input) merges only, through the public
//! entry a caller that reads its member captures itself uses
//! ([`vakint::stages::read_in_order`] on the capture readers of the settings,
//! then [`vakint::stages::BucketMerge`]; MODE `step`, `settings` or
//! `deferred:S`); with `--split N` the bound is read after the first `N`
//! captures (the state between two phases). It writes
//! `<bucket>.merged.lowered.vks` and `<bucket>.merge.json` (report, timings,
//! bounds, fingerprint, blake3 of the written capture) into the output
//! directory, nothing else.
//!
//! Prints the statistics path; exits nonzero with the error on a refusal.

use std::path::PathBuf;
use std::process::ExitCode;

use vakint::stages::{
    self, BucketMerge, FinalizeOptions, LoweredCapture, MergeMode, ReduceOptions,
};
use vakint::{
    EvaluationMethod, EvaluationOrder, PRequestConcurrency, RustRedEvaluationOptions,
    RustRedMasterMode, Vakint, VakintSettings,
};

const USAGE: &str = "usage: stage_bucket (--input DIR | --manifest FILE) --output DIR --bucket NAME \
                     --required-order N [--threads N] [--master-mode symbolic|retain] [--require-stated-inputs] \
                     [--requests-in-flight K [--threads-per-request T] [--memory-budget-gib M \
                     [--request-memory-gib R | --request-memory-per-input-kib P \
                     [--request-memory-per-input-thread-kib Q]]] [--capture-readers C]] \
                     [--merge-only step|settings|deferred:S [--split N]]";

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
    /// `--merge-only MODE`: merge only ([`merge_only`]).
    merge_only: Option<String>,
    split: Option<usize>,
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
    let mut merge_only = None;
    let mut split = None;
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
            "--merge-only" => merge_only = Some(value()?),
            "--split" => {
                let text = value()?;
                split = Some(
                    text.parse()
                        .map_err(|_| format!("--split {text:?} is no non-negative integer"))?,
                );
            }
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
            "--request-memory-per-input-kib" | "--request-memory-per-input-thread-kib" => {
                let text = value()?;
                let kib = text
                    .parse::<f64>()
                    .ok()
                    .filter(|kib| kib.is_finite() && *kib > 0.0)
                    .ok_or_else(|| format!("{flag} {text:?} is no positive number"))?;
                let bytes = (kib * 1024.0) as u64;
                if flag == "--request-memory-per-input-kib" {
                    concurrency.request_memory_per_input_bytes = bytes;
                } else {
                    concurrency.request_memory_per_input_thread_bytes = bytes;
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
        required_order: match (required_order, &merge_only) {
            (Some(order), _) => order,
            (None, Some(_)) => i64::MIN,
            (None, None) => return Err(missing("--required-order")),
        },
        threads,
        master_mode,
        require_stated_inputs,
        concurrency,
        merge_only,
        split,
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
    if let Some(mode) = &arguments.merge_only {
        return merge_only(&vakint, &settings, &arguments, mode);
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

/// `--merge-only MODE`: the `*.lowered.vks` files of the input directory in
/// name order, read on the capture readers of the settings and pushed into a
/// [`BucketMerge`] in that order, as a caller that reads, verifies and admits
/// its members itself does.
fn merge_only(
    vakint: &Vakint,
    settings: &VakintSettings,
    arguments: &Arguments,
    mode: &str,
) -> Result<PathBuf, String> {
    if arguments.manifest {
        return Err("--merge-only takes --input DIR".to_owned());
    }
    let mode = match mode {
        "step" => MergeMode::Step,
        "settings" => MergeMode::from_settings(settings),
        other => other
            .strip_prefix("deferred:")
            .and_then(|shards| shards.parse().ok())
            .map(|shards| MergeMode::Deferred { shards })
            .ok_or_else(|| format!("--merge-only {other:?}: step, settings or deferred:S"))?,
    };
    let mut files = std::fs::read_dir(&arguments.input)
        .map_err(|error| format!("cannot list {}: {error}", arguments.input.display()))?
        .map(|entry| {
            entry
                .map(|entry| entry.path())
                .map_err(|error| error.to_string())
        })
        .collect::<Result<Vec<_>, _>>()?;
    files.retain(|path| path.to_string_lossy().ends_with(".lowered.vks"));
    files.sort();
    if files.is_empty() {
        return Err("empty bucket".to_owned());
    }
    let split = arguments.split.unwrap_or(files.len()).min(files.len());
    let mut merge = BucketMerge::with_mode(mode);
    let (outcome, read) = stages::read_in_order(
        settings,
        files.len(),
        || (),
        |_: &mut (), index| -> Result<LoweredCapture, String> {
            let path = &files[index];
            let bytes = std::fs::read(path)
                .map_err(|error| format!("cannot read {}: {error}", path.display()))?;
            LoweredCapture::read(vakint, &mut bytes.as_slice())
                .map_err(|error| format!("{}: {error}", path.display()))
        },
        |captures| -> Result<Option<i64>, String> {
            let mut between = None;
            for (index, capture) in captures.enumerate() {
                if index == split {
                    between = merge.exact_through_bound();
                }
                merge.push(capture?).map_err(|error| error.to_string())?;
            }
            if split == files.len() {
                between = merge.exact_through_bound();
            }
            Ok(between)
        },
    );
    let between = outcome?;
    let merged = merge.finish().map_err(|error| error.to_string())?;
    let mut bytes = Vec::new();
    merged
        .capture
        .write(&mut bytes)
        .map_err(|error| error.to_string())?;
    std::fs::create_dir_all(&arguments.output).map_err(|error| error.to_string())?;
    let capture_path = arguments
        .output
        .join(format!("{}.merged.lowered.vks", arguments.bucket));
    std::fs::write(&capture_path, &bytes).map_err(|error| error.to_string())?;
    let summary = serde_json::json!({
        "mode": mode.name(),
        "captures": files.len(),
        "split": split,
        "bound_between": between,
        "bound": merged.capture.exact_through_bound(),
        "report": merged.report,
        "timings": merged.timings,
        "read": read,
        "fingerprint": merged.capture.fingerprint(),
        "blake3": blake3::hash(&bytes).to_hex().to_string(),
    });
    let summary_path = arguments
        .output
        .join(format!("{}.merge.json", arguments.bucket));
    std::fs::write(&summary_path, format!("{summary:#}\n")).map_err(|error| error.to_string())?;
    eprintln!("stage_bucket: {summary}");
    Ok(summary_path)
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
