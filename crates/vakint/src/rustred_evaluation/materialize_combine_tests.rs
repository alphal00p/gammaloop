//! Old (whole-sum) against new (per-master) combine on the two- and
//! three-loop ordered path: the final output of `evaluate_integral` and the
//! combined stage output, text and exact value, and the cost of both.
//!
//! `VAKINT_COMBINE_REPORT=<path>` writes the per-case report there.
//! The heavy-spectator case is ignored by default; it runs one mode per
//! process (`VAKINT_COMBINE_MODE=old|new`, `VAKINT_COMBINE_TERMS=<n>`) so that
//! each process's peak RSS belongs to one mode.
use super::legacy_combine;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, Vakint, VakintError, VakintSettings, vakint_parse,
};
use std::time::{Duration, Instant};
use symbolica::atom::{Atom, AtomCore};

const SUNSET: &str = "topo(prop(1,edge(1,2),k(1),muvsq,2)*prop(2,edge(1,2),k(2),muvsq,1)*prop(3,edge(2,1),k(1)+k(2),muvsq,1))";

fn settings(mode: RustRedMasterMode, terms: i64) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { master_mode: mode },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::FMFTandMATAD,
        form_exe_path: "/combine-comparison-must-not-use-form".into(),
        number_of_terms_in_epsilon_expansion: terms,
        // One thread: the switch and the stage clock are thread-local.
        n_cores: 1,
        ..Default::default()
    }
}

/// The two- and three-loop inputs: those of the vacuum byte-identity and
/// scalar evaluation tests, several mass channels, tensor numerators with
/// external momenta, opaque symbols and functions.
fn inputs() -> Vec<String> {
    let mut inputs: Vec<String> = [
        // vakint's own 2L / 3L inputs (vacuum_byte_identity, rustred_scalar_evaluation_tests)
        "dot(k(1),k(1))*topo(I2L(muvsq,2,1,1))",
        "topo(I2L(muvsq,1,1,1))",
        "topo(I2L(muvsq,2,2,1))",
        "topo(I2L(muvsq,3,1,1))",
        "topo(I2L(muvsq,-1,2,2))",
        "topo(I2L(muvsq,0,2,1))",
        "topo(I2L_pinch_3(muvsq,2,1,0))",
        "dot(k(1),k(2))*topo(I2L(muvsq,1,1,1))",
        "topo(I3L(muvsq,2,1,1,1,1,1))",
        "topo(I3L(muvsq,1,1,1,1,1,1))",
        "topo(I3L(muvsq,2,2,2,1,1,1))",
        "dot(k(1),k(2))*topo(I3L(muvsq,1,1,1,2,1,1))",
        "dot(k(1),k(2))*dot(k(2),k(3))*topo(I3L(muvsq,2,1,1,1,1,1))",
        "topo(I3L(muvsq,2,1,1,1,1,1))+dot(k(1),k(2))*topo(I3L(muvsq,1,1,1,2,1,1))",
        "topo(I3L_pinch_6(muvsq,1,1,1,1,1,0))",
        "topo(I1L(muvsq,2))+2*topo(I2L(muvsq,1,1,1))",
        "user_space::c*topo(I2L(user_space::mass_squared,2,1,1))",
        // several masses / mass channels in one call
        "topo(I2L(user_space::m1sq,2,1,1))+topo(I2L(user_space::m2sq,1,2,1))",
        "dot(k(1),k(2))*topo(I2L(user_space::m1sq,1,1,1))+user_space::a*topo(I2L(user_space::m2sq,2,1,1))+topo(I3L(user_space::m1sq,2,1,1,1,1,1))",
        "topo(I3L(user_space::m1sq,2,1,1,1,1,1))+dot(k(1),k(3))*topo(I3L(user_space::m2sq,1,1,1,1,1,2))",
        // tensor numerators with external momenta
        "k(1,1)*k(2,2)*p(1,1)*p(1,2)*topo(I2L(muvsq,2,1,1))",
        "k(1,1)*k(1,2)*k(2,3)*k(2,4)*p(1,1)*p(1,2)*p(2,3)*p(2,4)*topo(I2L(muvsq,1,1,1))",
        "dot(k(1),p(1))*dot(k(2),p(2))*topo(I2L(muvsq,2,1,1))",
        "dot(k(1),p(1))*dot(k(3),p(1))*dot(k(2),k(3))*topo(I3L(muvsq,2,1,1,1,1,1))",
        "k(1,1)*k(3,2)*p(1,1)*p(2,2)*topo(I3L(muvsq,1,1,1,2,1,1))",
        // opaque symbols and functions as spectators
        "(user_space::a+user_space::b^2)*dot(k(1),k(2))*topo(I2L(muvsq,2,1,1))+user_space::f(user_space::x,3)*dot(k(1),k(1))*topo(I2L(muvsq,1,2,1))",
        "(user_space::a*dot(k(1),k(1))+user_space::g(2)*dot(k(1),k(2))+user_space::b/(user_space::a+1)*dot(k(2),k(2)))*topo(I2L(muvsq,2,1,1))",
        "(user_space::a-user_space::b)^3*dot(k(1),p(1))*dot(k(2),p(1))*topo(I2L(muvsq,2,2,1))",
        "(user_space::a*dot(k(1),k(3))+user_space::h(user_space::y)*dot(k(2),k(3))^2+user_space::b)*topo(I3L(muvsq,2,1,1,1,1,1))",
        "user_space::c*ep*dot(k(1),k(2))*topo(I3L(user_space::m1sq,1,1,1,2,1,1))+user_space::c^2*topo(I3L(user_space::m2sq,2,2,2,1,1,1))",
    ]
    .map(str::to_owned)
    .to_vec();
    inputs.push(SUNSET.to_owned());
    inputs.push(format!("dot(k(1),k(2))*{SUNSET}"));
    inputs.push(format!("k(1,1)*k(2,1)*{SUNSET}"));
    inputs.push(format!(
        "user_space::a*k(1,1)*k(2,2)*p(1,1)*p(2,2)*{SUNSET}"
    ));
    inputs
}

fn render(result: &Result<Atom, VakintError>) -> String {
    match result {
        Ok(value) => format!("Ok {}", value.to_canonical_string()),
        Err(error) => format!("Err {error}"),
    }
}

/// How two outputs relate: "identical" text, the same expanded form, equal
/// exact value, or "DIFFERENT".
fn relation(old: &Atom, new: &Atom) -> &'static str {
    if old.to_canonical_string() == new.to_canonical_string() {
        return "identical";
    }
    if old.expand() == new.expand() {
        return "same-expanded-form";
    }
    if super::super::combine_exact(old - new).is_zero() {
        return "value-equal";
    }
    "DIFFERENT"
}

struct Run {
    output: Result<Atom, VakintError>,
    stages: Vec<Atom>,
    stage_count: usize,
    stage: Duration,
    call: Duration,
}

fn run(vakint: &Vakint, settings: &VakintSettings, input: &Atom, whole_sum: bool) -> Run {
    legacy_combine::set_whole_sum(whole_sum);
    legacy_combine::take_stage();
    legacy_combine::capture(true);
    let started = Instant::now();
    // The whole public pipeline: canonical form, tensor reduction, integral.
    let output = vakint.evaluate(settings, input.as_view());
    let call = started.elapsed();
    let stages = legacy_combine::capture(false);
    let (stage_count, stage) = legacy_combine::take_stage();
    legacy_combine::set_whole_sum(false);
    Run {
        output,
        stages,
        stage_count,
        stage,
        call,
    }
}

#[test]
fn whole_sum_and_per_master_combine_agree_on_two_and_three_loops() {
    let vakint = Vakint::new().unwrap();
    let rounds: u32 = std::env::var("VAKINT_COMBINE_ROUNDS")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(1);
    let mut report = String::from(
        "mode\tterms\tinput\tfinal\tstage_outputs\tstages\told_stage_s\tnew_stage_s\told_call_s\tnew_call_s\n",
    );
    let mut counts = std::collections::BTreeMap::<String, usize>::new();
    let (mut old_stage, mut new_stage, mut old_call, mut new_call) = (
        Duration::ZERO,
        Duration::ZERO,
        Duration::ZERO,
        Duration::ZERO,
    );
    let mut different = Vec::new();
    for mode in [
        RustRedMasterMode::Retain,
        RustRedMasterMode::Symbolic,
        RustRedMasterMode::Numerical,
    ] {
        for terms in [3, 4, 5] {
            let settings = settings(mode, terms);
            for input in inputs() {
                let atom = vakint_parse!(&input).unwrap();
                // Warm caches, then old / new / new / old (side by side);
                // further rounds only add to the clocks.
                drop(run(&vakint, &settings, &atom, false));
                let old_a = run(&vakint, &settings, &atom, true);
                let new_a = run(&vakint, &settings, &atom, false);
                let mut new_b = run(&vakint, &settings, &atom, false);
                let mut old_b = run(&vakint, &settings, &atom, true);
                for _ in 1..rounds {
                    for whole_sum in [true, false, false, true] {
                        let extra = run(&vakint, &settings, &atom, whole_sum);
                        let kept = if whole_sum { &mut old_b } else { &mut new_b };
                        kept.stage += extra.stage;
                        kept.call += extra.call;
                    }
                }
                assert_eq!(old_a.stage_count, new_a.stage_count, "{input}");
                assert_eq!(
                    render(&old_a.output),
                    render(&old_b.output),
                    "old repeat {input}"
                );
                assert_eq!(
                    render(&new_a.output),
                    render(&new_b.output),
                    "new repeat {input}"
                );
                let final_relation = match (&old_a.output, &new_a.output) {
                    (Ok(old), Ok(new)) => relation(old, new).to_owned(),
                    (Err(old), Err(new)) if old.to_string() == new.to_string() => {
                        "identical-error".to_owned()
                    }
                    _ => "DIFFERENT-outcome".to_owned(),
                };
                let stage_relation = if old_a.stages.len() != new_a.stages.len() {
                    "DIFFERENT-count".to_owned()
                } else {
                    let mut kinds = old_a
                        .stages
                        .iter()
                        .zip(&new_a.stages)
                        .map(|(old, new)| relation(old, new))
                        .collect::<Vec<_>>();
                    kinds.sort();
                    kinds.dedup();
                    if kinds.is_empty() {
                        "none".to_owned()
                    } else {
                        kinds.join("+")
                    }
                };
                if final_relation.contains("DIFFERENT") || stage_relation.contains("DIFFERENT") {
                    different.push(format!(
                        "{mode} {terms} {input}: {final_relation} / {stage_relation}"
                    ));
                }
                *counts.entry(format!("final {final_relation}")).or_default() += 1;
                *counts.entry(format!("stage {stage_relation}")).or_default() += 1;
                old_stage += old_a.stage + old_b.stage;
                new_stage += new_a.stage + new_b.stage;
                old_call += old_a.call + old_b.call;
                new_call += new_a.call + new_b.call;
                report.push_str(&format!(
                    "{mode}\t{terms}\t{input}\t{final_relation}\t{stage_relation}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\n",
                    old_a.stage_count,
                    (old_a.stage + old_b.stage).as_secs_f64() / (2 * rounds) as f64,
                    (new_a.stage + new_b.stage).as_secs_f64() / (2 * rounds) as f64,
                    (old_a.call + old_b.call).as_secs_f64() / (2 * rounds) as f64,
                    (new_a.call + new_b.call).as_secs_f64() / (2 * rounds) as f64,
                ));
                if final_relation != "identical" {
                    report.push_str(&format!(
                        "#old\t{}\n#new\t{}\n",
                        render(&old_a.output),
                        render(&new_a.output)
                    ));
                }
            }
        }
    }
    let summary = format!(
        "# counts {counts:?}\n# totals ({} runs per mode and case) stage old {:.3} s new {:.3} s ratio new/old {:.3}; call old {:.3} s new {:.3} s ratio new/old {:.3}\n",
        2 * rounds,
        old_stage.as_secs_f64(),
        new_stage.as_secs_f64(),
        new_stage.as_secs_f64() / old_stage.as_secs_f64(),
        old_call.as_secs_f64(),
        new_call.as_secs_f64(),
        new_call.as_secs_f64() / old_call.as_secs_f64(),
    );
    report.push_str(&summary);
    eprint!("{summary}");
    if let Some(path) = std::env::var_os("VAKINT_COMBINE_REPORT") {
        std::fs::write(path, &report).unwrap();
    }
    assert!(
        different.is_empty(),
        "value differences:\n{}",
        different.join("\n")
    );
}

/// A deterministic expanded polynomial with `terms` monomials of degree up to
/// four in 24 opaque symbols, with distinct rational coefficients.
fn heavy_coefficient(terms: usize, seed: u64) -> String {
    let mut state = seed;
    let mut next = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        state >> 33
    };
    let mut monomials = Vec::with_capacity(terms);
    for _ in 0..terms {
        let numerator = next() % 997 + 1;
        let denominator = next() % 89 + 1;
        let mut monomial = format!("{numerator}/{denominator}");
        for _ in 0..(next() % 4 + 1) {
            monomial.push_str(&format!("*user_space::s{}", next() % 24));
        }
        monomials.push(monomial);
    }
    format!("({})", monomials.join("+"))
}

/// A heavy spectator: three loop-dot monomials of a three-loop integral, each
/// with its own large expanded loop-free coefficient. One mode per process.
#[test]
#[ignore]
fn heavy_spectator_combine_cost() {
    let mode = std::env::var("VAKINT_COMBINE_MODE").unwrap_or_else(|_| "new".into());
    let terms: usize = std::env::var("VAKINT_COMBINE_TERMS")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(2000);
    let loops: usize = std::env::var("VAKINT_COMBINE_LOOPS")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(3);
    let whole_sum = match mode.as_str() {
        "old" => true,
        "new" => false,
        other => panic!("VAKINT_COMBINE_MODE={other}"),
    };
    let input = if loops == 2 {
        format!(
            "({}*dot(k(1),k(2))+{}*dot(k(1),k(1))^2+{})*topo(I2L(muvsq,2,2,1))",
            heavy_coefficient(terms, 1),
            heavy_coefficient(terms, 2),
            heavy_coefficient(terms, 3),
        )
    } else {
        format!(
            "({}*dot(k(1),k(2))*dot(k(2),k(3))+{}*dot(k(1),k(3))+{})*topo(I3L(muvsq,2,1,1,1,1,1))",
            heavy_coefficient(terms, 1),
            heavy_coefficient(terms, 2),
            heavy_coefficient(terms, 3),
        )
    };
    let atom = vakint_parse!(&input).unwrap();
    let vakint = Vakint::new().unwrap();
    let settings = settings(RustRedMasterMode::Retain, 4);
    let result = run(&vakint, &settings, &atom, whole_sum);
    let output = result.output.unwrap();
    let text = output.to_canonical_string();
    let digest = {
        use std::hash::{Hash, Hasher};
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        text.hash(&mut hasher);
        hasher.finish()
    };
    let peak_rss = std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|status| {
            status
                .lines()
                .find(|line| line.starts_with("VmHWM:"))
                .map(|line| line["VmHWM:".len()..].trim().to_owned())
        })
        .unwrap_or_default();
    let line = format!(
        "HEAVY mode={mode} loops={loops} terms={terms} input_bytes={} stages={} stage_s={:.3} call_s={:.3} peak_rss=\"{peak_rss}\" output_bytes={} output_hash={digest:016x}\n",
        input.len(),
        result.stage_count,
        result.stage.as_secs_f64(),
        result.call.as_secs_f64(),
        text.len(),
    );
    eprint!("{line}");
    if let Some(path) = std::env::var_os("VAKINT_COMBINE_OUTPUT") {
        std::fs::write(path, &text).unwrap();
    }
}
