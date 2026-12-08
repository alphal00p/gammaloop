//! Diagram-generation workloads for instruction-count gates; `bin/generation_ir.py` runs them
//! under callgrind and attributes the instructions to the generation stages.
//!
//! ```text
//! cargo run -p feynkit-generator --release --example generation_workloads -- MODE CASE
//! ```
//!
//! - `full CASE` runs the whole pipeline: enumeration, interaction filters, numerators,
//!   selection and grouping, with Named output.
//! - `generation CASE` completes the physical request and retains its compact diagrams without
//!   building numerators, names or canonical IDs. This includes compact physics preparation;
//!   its timing boundary differs from the former enumeration-only cancellation gate.
//! - `list [reference]` prints the case names.
//! - `benchmark MODE auto|none CASE [DUMP] [--threads N]` emits Gammabench JSON and separate generation
//!   and completion counter markers. Optional DUMP retains official diagram JSON outside
//!   the measured regions, including a validation-only build in generation mode.
//!   Completion excludes observation and destruction; whole-process counters include both.
//!   The twelve workloads measured for the generation counter gate install no user hooks.
//!   Those counters do not measure the cost of deferring particle-only dressing hooks
//!   until class refinement.
//!
//! Runs default to one generation thread (`--threads N` overrides it) and print one `RESULT`
//! line with the report counts; an incomplete run is an error. The cases are those of the generation oracle tests
//! (`tests/generation_oracle/cases.rs`).

#[path = "../tests/generation_oracle/cases.rs"]
mod cases;

use cases::{CASES, Case, REFERENCE};
use feynkit_generator::{Classes, Grouping, Naming, Run};
use serde_json::json;
use std::env;
use std::error::Error;
use std::fs::File;
use std::hint;
use std::io::{BufWriter, Write};
use std::process;
use std::sync::Arc;
use std::time::Instant;

fn main() -> Result<(), Box<dyn Error>> {
    let mut args: Vec<String> = env::args().skip(1).collect();
    let threads = if args.len() >= 2 && args[args.len() - 2] == "--threads" {
        let threads = args.pop().expect("thread count follows flag").parse()?;
        args.pop();
        threads
    } else {
        1
    };
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    match args.as_slice() {
        ["list"] => CASES.iter().for_each(|case| println!("{}", case.name)),
        ["list", "reference"] => REFERENCE.iter().for_each(|name| println!("{name}")),
        [mode @ ("full" | "generation"), name] => {
            run(Case::named(name), *mode == "generation", threads)
        }
        [
            "benchmark",
            mode @ ("full" | "generation"),
            classes @ ("auto" | "none"),
            name,
        ] => {
            benchmark(Case::named(name), mode, classes, None, threads)?;
        }
        [
            "benchmark",
            mode @ ("full" | "generation"),
            classes @ ("auto" | "none"),
            name,
            dump,
        ] => {
            benchmark(Case::named(name), mode, classes, Some(dump), threads)?;
        }
        _ => {
            eprintln!(
                "usage: generation_workloads (full|generation) CASE | list [reference] | \
                 benchmark (full|generation) (auto|none) CASE [DUMP] [--threads N]"
            );
            process::exit(2);
        }
    }
    Ok(())
}

fn run(case: &Case, generation_only: bool, threads: usize) {
    let model = case.model();
    let run = Run::default().threads(threads);
    let prepared = case
        .request(&model)
        .generate(model.into(), &run)
        .unwrap_or_else(|error| panic!("{}: {error}", case.name));
    let report = if generation_only {
        prepared.report().clone()
    } else {
        prepared
            .build(&case.numerators().with_naming(Naming::prefix("D")), &run)
            .and_then(|built| built.group(&case.grouping(), &run))
            .unwrap_or_else(|error| panic!("{}: {error}", case.name))
            .report()
            .clone()
    };
    assert!(
        report.completed,
        "{}: incomplete benchmark workload",
        case.name
    );
    println!(
        "RESULT case={} mode={} topologies={} assignments={} retained={} completed={}",
        case.name,
        if generation_only {
            "generation"
        } else {
            "full"
        },
        report.topology_count,
        report.interaction_assignment_count,
        report.retained_count,
        report.completed,
    );
}

// Stable region markers consumed by Gammabench's existing Callgrind capture owner.
#[unsafe(no_mangle)]
#[inline(never)]
fn gammabench_region_generation(body: &mut dyn FnMut()) {
    body();
    // Distinct opaque values prevent identical-code folding of the two markers.
    hint::black_box(0_u8);
}

#[unsafe(no_mangle)]
#[inline(never)]
fn gammabench_region_completion(body: &mut dyn FnMut()) {
    body();
    hint::black_box(1_u8);
}

/// The counter gate uses the oracle's exact requests, rather than substituting the separate
/// rich-model fixture suite. No clocks or counts qualify correctness:
/// the untimed validation invocation retains every official diagram serialization.
fn benchmark(
    case: &Case,
    mode: &str,
    classes: &str,
    dump: Option<&str>,
    threads: usize,
) -> Result<(), Box<dyn Error>> {
    let classes_mode = match classes {
        "auto" => Classes::Auto,
        "none" => Classes::None,
        _ => unreachable!("validated class mode"),
    };
    let run = Run::default().threads(threads).classes(classes_mode);
    let mut completed = None;
    let start = Instant::now();
    let mut generation_ns = 0;
    gammabench_region_completion(&mut || {
        let model = case.model();
        let request = case.request(&model);
        let model = Arc::new(model);
        let mut prepared = None;
        let start = Instant::now();
        gammabench_region_generation(&mut || {
            prepared = Some(request.generate(Arc::clone(&model), &run));
        });
        generation_ns = start.elapsed().as_nanos();
        completed = Some(
            prepared
                .expect("generation marker executes its callback once")
                .and_then(|prepared| {
                    assert!(
                        prepared.report().completed,
                        "{}: incomplete generation",
                        case.name
                    );
                    let built = (mode == "full")
                        .then(|| {
                            prepared
                                .build(&case.numerators().with_naming(Naming::prefix("D")), &run)
                                .and_then(|built| built.group(&case.grouping(), &run))
                        })
                        .transpose()?;
                    Ok((prepared, built))
                }),
        );
    });
    let completion_ns = start.elapsed().as_nanos();
    let (prepared, built) = completed.expect("completion marker executes its callback once")?;
    let count = built.as_ref().map_or(prepared.len(), |built| built.len());
    if let Some(path) = dump {
        // Qualification only: completing the same prepared set also exposes its
        // identities, signs, weights and local/aggregate numerators for exact comparison.
        assert!(
            matches!(case.grouping(), Grouping::None),
            "the counter gate requires ungrouped reference workloads"
        );
        let built = match built {
            Some(built) => built,
            None => prepared.build(&case.numerators().with_naming(Naming::prefix("D")), &run)?,
        };
        built.validate_groups()?;
        assert!(built.report().completed);
        assert!(built.groups().iter().all(|group| group.members.len() == 1));
        let mut output = BufWriter::new(File::create(path)?);
        for diagram in built.iter() {
            writeln!(output, "{}", diagram.to_json()?)?;
        }
        output.flush()?;
    }
    println!(
        "RESULT {}",
        json!({"status": "ok", "case": case.name,
        "mode": mode, "classes": classes, "retained": count,
        "generation_ns": generation_ns, "completion_ns": completion_ns,
        "driver_pid": process::id()})
    );
    Ok(())
}
