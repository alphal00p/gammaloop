//! Replay one logged vacuum `evaluate_integral` call outside the caller.
//!
//! A call file holds the terms handed to `VakintExpression::evaluate_integral`
//! after tensor reduction, one per line:
//!   TERM <tab> <integral, canonical string> <tab> <numerator, canonical string>
//! and optionally `NTERMS <tab> <n>` (the caller's epsilon depth). Lines of any
//! other kind (for example a caller's `CALL` timing line) are ignored. With
//! `--call K` only the terms of the K-th group (terms up to the K-th `CALL`
//! line, 1-based) are replayed.
//!
//! The settings are those of a GammaLoop UV forest with the RustRed method,
//! symbolic masters, MSbar normalisation and one core.
//!
//!   vacuum_call_replay run <call file> <result file> [--call K] [--nterms N]
//!   vacuum_call_replay compare <result file A> <result file B>
//!
//! `run` prints one JSON line with the wall time, the sizes and the vakint
//! stage split (the `vakint::stage_timing` events, summed per stage), and
//! writes the value as a canonical string. `compare` decides whether two
//! values are equal as rational functions.

use std::collections::BTreeMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use symbolica::atom::{Atom, AtomCore};
use tracing::field::{Field, Visit};
use vakint::{
    EvaluationMethod, EvaluationOrder, InputFloatRationalizationPrecision, LoopNormalizationFactor,
    PMasterBasis, RustRedEvaluationOptions, RustRedMasterMode, TensorReductionMethod, Vakint,
    VakintExpression, VakintSettings, VakintTerm,
};

#[derive(Default)]
struct StageTotals {
    exclusive: BTreeMap<String, (f64, u64)>,
}

static TOTALS: Mutex<Option<StageTotals>> = Mutex::new(None);
static NEXT_SPAN: AtomicU64 = AtomicU64::new(1);

#[derive(Default)]
struct StageEvent {
    stage: Option<String>,
    exclusive: Option<f64>,
}

impl Visit for StageEvent {
    fn record_f64(&mut self, field: &Field, value: f64) {
        if field.name() == "exclusive_seconds" {
            self.exclusive = Some(value);
        }
    }
    fn record_str(&mut self, field: &Field, value: &str) {
        if field.name() == "stage" {
            self.stage = Some(value.to_owned());
        }
    }
    fn record_debug(&mut self, field: &Field, value: &dyn std::fmt::Debug) {
        if field.name() == "stage" && self.stage.is_none() {
            self.stage = Some(format!("{value:?}").trim_matches('"').to_owned());
        }
    }
}

/// Collects only the stage-timing events of vakint.
struct StageCollector;

impl tracing::Subscriber for StageCollector {
    fn enabled(&self, metadata: &tracing::Metadata<'_>) -> bool {
        metadata.target() == "vakint::stage_timing"
    }
    fn new_span(&self, _: &tracing::span::Attributes<'_>) -> tracing::span::Id {
        tracing::span::Id::from_u64(NEXT_SPAN.fetch_add(1, Ordering::Relaxed))
    }
    fn record(&self, _: &tracing::span::Id, _: &tracing::span::Record<'_>) {}
    fn record_follows_from(&self, _: &tracing::span::Id, _: &tracing::span::Id) {}
    fn event(&self, event: &tracing::Event<'_>) {
        let mut visit = StageEvent::default();
        event.record(&mut visit);
        if let (Some(stage), Some(exclusive)) = (visit.stage, visit.exclusive)
            && let Ok(mut totals) = TOTALS.lock()
        {
            let entry = totals
                .get_or_insert_with(StageTotals::default)
                .exclusive
                .entry(stage)
                .or_default();
            entry.0 += exclusive;
            entry.1 += 1;
        }
    }
    fn enter(&self, _: &tracing::span::Id) {}
    fn exit(&self, _: &tracing::span::Id) {}
}

fn forest_settings(nterms: i64) -> VakintSettings {
    VakintSettings {
        form_exe_path: "/nonexistent/vacuum_call_replay/form".into(),
        forcer_cache: true,
        python_exe_path: "python3".into(),
        rustred_artifact_path: None,
        rustred_resources: Default::default(),
        n_cores: 1,
        p_request_concurrency: Default::default(),
        ordered_weight_arithmetic: Default::default(),
        rustred_application_options: Default::default(),
        ordered_cache: Default::default(),
        rustred_scalar_numerator_limits: Default::default(),
        rustred_product_limits: Default::default(),
        rustred_momentum_match_limits: Default::default(),
        rustred_p_uncovered: Default::default(),
        rustred_p_relation_cache: Default::default(),
        rustred_p_outside: Default::default(),
        rustred_p_sweep: Default::default(),
        p_checkpoint_dir: None,
        p_master_basis: PMasterBasis::Original,
        allow_unknown_master_coefficients: vakint::allow_unknown_master_coefficients_default(),
        verify_numerator_identification: false,
        run_time_decimal_precision: 100,
        allow_unknown_integrals: false,
        clean_tmp_dir: true,
        precision_for_input_float_rationalization:
            InputFloatRationalizationPrecision::FullPrecision,
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        tensor_reduction_method: TensorReductionMethod::FeynKit,
        use_dot_product_notation: false,
        temporary_directory: None,
        epsilon_symbol: "gammalooprs::ε".into(),
        mu_r_sq_symbol: "gammalooprs::μᵣ²".into(),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: nterms,
    }
}

fn status_kb(key: &str) -> u64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with(key))
                .and_then(|l| l.split_whitespace().nth(1).and_then(|v| v.parse().ok()))
        })
        .unwrap_or(0)
}

fn parse(text: &str) -> Atom {
    symbolica::try_parse!(text).unwrap_or_else(|error| panic!("parse: {error}"))
}

fn read_call(path: &str, call: Option<usize>) -> (Vec<(String, String)>, Option<i64>) {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut groups = vec![Vec::new()];
    let mut nterms = None;
    for line in text.lines() {
        let mut parts = line.splitn(3, '\t');
        match parts.next() {
            Some("TERM") => {
                let integral = parts.next().expect("TERM integral").to_owned();
                let numerator = parts.next().expect("TERM numerator").to_owned();
                groups.last_mut().unwrap().push((integral, numerator));
            }
            Some("CALL") => groups.push(Vec::new()),
            Some("NTERMS") => nterms = parts.next().and_then(|n| n.trim().parse().ok()),
            _ => {}
        }
    }
    let terms = match call {
        Some(k) => groups
            .get(k - 1)
            .cloned()
            .unwrap_or_else(|| panic!("{path}: no call {k}")),
        None => groups.into_iter().flatten().collect(),
    };
    (terms, nterms)
}

fn run(call_file: &str, result_file: &str, call: Option<usize>, nterms: Option<i64>) {
    let (terms, file_nterms) = read_call(call_file, call);
    let nterms = nterms
        .or(file_nterms)
        .expect("epsilon depth: NTERMS line or --nterms");
    let vakint = Vakint::new().expect("vakint");
    let settings = forest_settings(nterms);
    let input_bytes: usize = terms.iter().map(|(a, b)| a.len() + b.len()).sum();
    let mut expression = VakintExpression(
        terms
            .iter()
            .map(|(integral, numerator)| VakintTerm {
                integral: parse(integral),
                numerator: parse(numerator),
                vectors: Vec::new(),
            })
            .collect(),
    );
    let numerator_bytes: usize = expression
        .0
        .iter()
        .map(|t| t.numerator.as_view().get_byte_size())
        .sum();
    *TOTALS.lock().unwrap() = Some(StageTotals::default());
    let rss0 = status_kb("VmRSS:");
    let started = Instant::now();
    expression
        .evaluate_integral(&vakint, &settings)
        .unwrap_or_else(|e| panic!("evaluate_integral: {e}"));
    let seconds = started.elapsed().as_secs_f64();
    let peak = status_kb("VmHWM:");
    let value: Atom = expression.into();
    let text = value.to_canonical_string();
    std::fs::write(result_file, &text).unwrap_or_else(|e| panic!("{result_file}: {e}"));
    let totals = TOTALS.lock().unwrap().take().unwrap_or_default();
    let mut stages = totals
        .exclusive
        .into_iter()
        .map(|(stage, (s, n))| (stage, s, n))
        .collect::<Vec<_>>();
    stages.sort_by(|a, b| b.1.total_cmp(&a.1));
    let stages = stages
        .iter()
        .map(|(stage, s, n)| format!("\"{stage}\":[{s:.4},{n}]"))
        .collect::<Vec<_>>()
        .join(",");
    println!(
        "{{\"call_file\":{:?},\"call\":{},\"terms\":{},\"nterms\":{nterms},\"input_chars\":{input_bytes},\"numerator_bytes\":{numerator_bytes},\"seconds\":{seconds:.4},\"rss_before_kb\":{rss0},\"peak_kb\":{peak},\"result_chars\":{},\"stages_exclusive\":{{{stages}}}}}",
        call_file,
        call.map_or("null".into(), |k| k.to_string()),
        terms.len(),
        text.len()
    );
}

fn compare(a: &str, b: &str) {
    let read = |path: &str| {
        parse(&std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}")))
    };
    let (a, b) = (read(a), read(b));
    let started = Instant::now();
    let identical = a == b;
    let difference = (&a - &b).expand();
    let expanded_zero = difference.is_zero();
    let equal = expanded_zero || difference.together().expand().is_zero();
    println!(
        "{{\"identical_atoms\":{identical},\"difference_expands_to_zero\":{expanded_zero},\"equal_as_rational_functions\":{equal},\"seconds\":{:.3}}}",
        started.elapsed().as_secs_f64()
    );
    if !equal {
        std::process::exit(1);
    }
}

fn main() {
    tracing::subscriber::set_global_default(StageCollector).expect("subscriber");
    let args: Vec<String> = std::env::args().collect();
    let flag = |name: &str| {
        args.iter()
            .position(|a| a == name)
            .and_then(|i| args.get(i + 1))
            .map(|v| v.parse().unwrap_or_else(|_| panic!("{name} {v}")))
    };
    match args.get(1).map(String::as_str) {
        Some("run") if args.len() >= 4 => run(
            &args[2],
            &args[3],
            flag("--call").map(|k: i64| k as usize),
            flag("--nterms"),
        ),
        Some("compare") if args.len() == 4 => compare(&args[2], &args[3]),
        _ => {
            eprintln!(
                "usage: vacuum_call_replay run <call file> <result file> [--call K] [--nterms N]\n       vacuum_call_replay compare <A> <B>"
            );
            std::process::exit(2);
        }
    }
}
