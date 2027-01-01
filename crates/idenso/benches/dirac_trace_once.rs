//! Wall-clock report of the Dirac trace workloads with their output shapes.
//!
//! ```text
//! cargo bench --package idenso --bench dirac_trace_once --profile release -- [filter]
//! ```
//!
//! The pipelines are listed in `dirac_trace::PIPELINES`. Each timed run
//! borrows a freshly admitted tensor prepared before the clock starts and
//! drops its output after the clock stops, so the times exclude outer
//! admission, input clone and output drop.
//!
//! Each workload runs once cold. Warm runs follow until their times add up to
//! `WARM_TARGET` or `MAX_WARM_RUNS` complete, unless the cold run exceeds
//! `WARM_COLD_LIMIT`; warm statistics then read `n/a`. The first workload of
//! each arity also pays for generating the cached four-dimensional trace
//! recipes in its cold run. The report gives the cold time, the warm minimum
//! and median, and the output facts of the last run (the cold run when no
//! warm run executes).

use std::env;
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::time::{Duration, Instant};

use spenso::network::library::symbolic::ETS;
use spenso::network::parsing::AtomStructureExt;
use spenso::network::tags::SPENSO_TAG as T;
use symbolica::atom::{Atom, AtomCore, AtomView};

mod dirac_trace;

use dirac_trace::{PIPELINES, Pipeline, Tensor, Workload};

const WARM_TARGET: Duration = Duration::from_millis(500);
const MAX_WARM_RUNS: usize = 15;
/// Workloads whose cold run is slower than this skip the warm runs.
const WARM_COLD_LIMIT: Duration = Duration::from_secs(2);

struct WarmStats {
    min: Duration,
    median: Duration,
    runs: usize,
}

struct Timing {
    cold: Duration,
    warm: Option<WarmStats>,
    /// The output of the last run.
    output: Tensor,
}

/// Time one simplification of a freshly admitted `input`. Admission happens
/// before the clock starts; the admitted input and the output are dropped
/// after it stops.
fn timed_run(input: &Atom, pipeline: Pipeline) -> (Duration, Tensor) {
    let tensor = dirac_trace::admit(input);
    let start = Instant::now();
    let output = pipeline(&tensor);
    let elapsed = start.elapsed();
    (elapsed, output)
}

fn measure(input: &Atom, pipeline: Pipeline) -> Timing {
    let (cold, mut output) = timed_run(input, pipeline);
    let mut samples = Vec::new();
    let mut spent = Duration::ZERO;
    while cold <= WARM_COLD_LIMIT && samples.len() < MAX_WARM_RUNS && spent < WARM_TARGET {
        let (elapsed, warm_output) = timed_run(input, pipeline);
        // The replaced output is dropped here, outside the timed region.
        output = warm_output;
        samples.push(elapsed);
        spent += elapsed;
    }
    samples.sort_unstable();
    let warm = match samples.as_slice() {
        [] => None,
        warm => {
            let mid = warm.len() / 2;
            let median = if warm.len() % 2 == 1 {
                warm[mid]
            } else {
                (warm[mid - 1] + warm[mid]) / 2
            };
            Some(WarmStats {
                min: warm[0],
                median,
                runs: warm.len(),
            })
        }
    };
    Timing { cold, warm, output }
}

/// A duration column that reads `n/a` when no warm run executed.
struct OptionalDuration(Option<Duration>);

impl Display for OptionalDuration {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self.0 {
            Some(duration) => write!(f, "{duration:.3?}"),
            None => f.write_str("n/a"),
        }
    }
}

fn row(workload: &Workload, pipeline: &str, timing: &Timing) {
    let summary = OutputSummary::new(timing.output.expression());
    println!(
        "| {} | {pipeline} | {:.3?} | {} | {} | {} | {} |",
        workload.name,
        timing.cold,
        OptionalDuration(timing.warm.as_ref().map(|warm| warm.min)),
        OptionalDuration(timing.warm.as_ref().map(|warm| warm.median)),
        timing.warm.as_ref().map_or(0, |warm| warm.runs),
        summary,
    );
}

fn main() {
    let filter = env::args().nth(1).filter(|argument| argument != "--bench");
    println!(
        "| workload | pipeline | cold | warm min | warm median | warm runs | shape | expanded terms | bytes | traces | chains | metrics | repeated indices |"
    );
    println!("|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    for workload in dirac_trace::all_workloads() {
        if filter
            .as_deref()
            .is_some_and(|filter| !workload.name.contains(filter))
        {
            continue;
        }
        println!(
            "| {} | input | | | | | {} |",
            workload.name,
            OutputSummary::new(&workload.expression),
        );
        for (pipeline, simplify) in PIPELINES {
            row(
                &workload,
                pipeline,
                &measure(&workload.expression, simplify),
            );
        }
    }
}

/// Output facts reported next to each timing.
struct OutputSummary {
    /// Top-level sum/product structure, e.g. `prod(sum[15],sum[15])`.
    shape: String,
    /// Terms of the fully expanded expression.
    expanded_terms: usize,
    bytes: usize,
    traces: usize,
    chains: usize,
    metrics: usize,
    repeated_indices: bool,
}

impl OutputSummary {
    fn new(expression: &Atom) -> Self {
        let mut traces = 0;
        let mut chains = 0;
        let mut metrics = 0;
        count_heads(expression.as_view(), &mut traces, &mut chains, &mut metrics);
        Self {
            shape: shape(expression.as_view()),
            expanded_terms: expression.expand().nterms(),
            bytes: expression.as_view().get_byte_size(),
            traces,
            chains,
            metrics,
            repeated_indices: expression.has_repeated_explicit_indices(),
        }
    }
}

fn count_heads(view: AtomView<'_>, traces: &mut usize, chains: &mut usize, metrics: &mut usize) {
    match view {
        AtomView::Fun(function) => {
            let head = function.get_symbol();
            if head == T.trace {
                *traces += 1;
            } else if head == T.chain {
                *chains += 1;
            } else if head == ETS.metric {
                *metrics += 1;
            }
            for argument in function.iter() {
                count_heads(argument, traces, chains, metrics);
            }
        }
        AtomView::Add(sum) => sum
            .iter()
            .for_each(|term| count_heads(term, traces, chains, metrics)),
        AtomView::Mul(product) => product
            .iter()
            .for_each(|factor| count_heads(factor, traces, chains, metrics)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            count_heads(base, traces, chains, metrics);
            count_heads(exponent, traces, chains, metrics);
        }
        AtomView::Num(_) | AtomView::Var(_) => {}
    }
}

/// Describe how sums nest in products, ignoring non-sum factors.
fn shape(view: AtomView<'_>) -> String {
    match view {
        AtomView::Add(sum) => format!("sum[{}]", sum.get_nargs()),
        AtomView::Mul(product) => {
            let sums: Vec<_> = product
                .iter()
                .filter(|factor| matches!(factor, AtomView::Add(_)))
                .map(shape)
                .collect();
            match sums.len() {
                0 => "monomial".to_owned(),
                1 => sums.into_iter().next().expect("one sum factor"),
                _ => format!("prod({})", sums.join(",")),
            }
        }
        AtomView::Num(_) => "number".to_owned(),
        _ => "monomial".to_owned(),
    }
}

/// The table cells from `shape` to `repeated indices`.
impl Display for OutputSummary {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(
            f,
            "{} | {} | {} | {} | {} | {} | {}",
            self.shape,
            self.expanded_terms,
            self.bytes,
            self.traces,
            self.chains,
            self.metrics,
            if self.repeated_indices { "yes" } else { "no" },
        )
    }
}
