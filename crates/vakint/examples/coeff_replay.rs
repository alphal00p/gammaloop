//! Replays a captured vacuum `evaluate_integral` call with every loop-momentum-free
//! coefficient hidden behind ONE fresh scalar symbol.
//!
//! Per TERM: the numerator is rewritten as  sum_j m_j * C_j  with m_j the distinct monomials
//! (k1.k1)^a (k1.k2)^b (k2.k2)^c of the loop scalar products (written as Vakint writes them,
//! `k(i,dot_dummy_ind(n))` pairs) and C_j everything else; C_j is replaced by `g1::c<t>_<j>`.
//! Those terms go to the same `evaluate_integral` (same settings as `vacuum_call_replay`),
//! together or one call per term. The value is then rebuilt: the result is linear in the c's,
//! sum_c c * L_c(eps); each L_c is a Laurent polynomial in eps (the orders Vakint keeps), and
//! c -> C is put back as the Taylor polynomial of C in eps truncated so that the product keeps
//! exactly the orders of L_c (the same truncation Vakint applies when it multiplies a numerator's
//! scalar eps dependence into the series; exact when C is regular at eps = 0, checked: a
//! division by zero at eps = 0 aborts). The full-dimensional index labels `mink(4-2eps, .)` are
//! labels, not scalar eps dependence: they are renamed to `mink(g1::DD, .)` before the Taylor
//! step, in the coefficients and in the captured reference value alike.
//! Finally the rebuilt value is compared with the captured in-graph value: (A - B).expand() == 0.
//!
//!   coeff_replay <call file> <in-graph value file> <together|split> <out dir> [--no-compare]
//!
//! Prints JSON lines: preparation (sizes, monomials, seconds), evaluation (seconds, peak RSS of the
//! evaluation alone: VmHWM reset through /proc/self/clear_refs, stages), rebuild and comparison.

use std::collections::BTreeMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::{function, symbol};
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

/// The settings of `vacuum_call_replay` (a GammaLoop UV forest: RustRed, symbolic masters,
/// MSbar normalisation, one core).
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

fn reset_hwm() {
    let _ = std::fs::write("/proc/self/clear_refs", "5");
}

fn parse(text: &str) -> Atom {
    symbolica::try_parse!(text).unwrap_or_else(|error| panic!("parse: {error}"))
}

fn read_text(path: &str) -> String {
    if path.ends_with(".gz") {
        let out = std::process::Command::new("gzip")
            .args(["-dc", path])
            .output()
            .unwrap_or_else(|e| panic!("gzip {path}: {e}"));
        String::from_utf8(out.stdout).expect("utf8")
    } else {
        std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"))
    }
}

/// The full-dimensional index labels written with the scalar eps (as captured, and as Vakint
/// writes them back), renamed to `g1::DD`.
fn rename_labels(text: &str) -> String {
    let eps = "gammalooprs::{}::ε";
    let dd = "g1::{}::DD";
    text.replace(&format!("(((-2*{eps}+4)*-1+4)*-1+4,"), &format!("({dd},"))
        .replace(&format!("((-2*{eps}+4)*-1+4)*-1+4,"), &format!("{dd},"))
        .replace(&format!("(-2*{eps}+4,"), &format!("({dd},"))
}

fn read_call(path: &str) -> (Vec<(String, String)>, i64) {
    let text = read_text(path);
    let mut terms = Vec::new();
    let mut nterms = None;
    for line in text.lines() {
        let mut parts = line.splitn(3, '\t');
        match parts.next() {
            Some("TERM") => {
                let integral = parts.next().expect("TERM integral").to_owned();
                let numerator = parts.next().expect("TERM numerator").to_owned();
                terms.push((integral, numerator));
            }
            Some("NTERMS") => nterms = parts.next().and_then(|n| n.trim().parse().ok()),
            _ => {}
        }
    }
    (terms, nterms.expect("NTERMS line"))
}

struct Loop {
    k: Symbol,
    ddi: Symbol,
    x: [Symbol; 3], // k1.k1, k1.k2, k2.k2
}

/// `k(i, dot_dummy_ind(n))` -> (i, n).
fn loop_factor(l: &Loop, v: AtomView<'_>) -> Option<(i64, Atom)> {
    if let AtomView::Fun(f) = v
        && f.get_symbol() == l.k
        && f.get_nargs() == 2
    {
        let args: Vec<_> = f.iter().collect();
        if let AtomView::Fun(g) = args[1]
            && g.get_symbol() == l.ddi
        {
            let i = small_int(args[0])?;
            return Some((i, args[1].to_owned()));
        }
    }
    None
}

/// A small integer written as a number.
fn small_int(v: AtomView<'_>) -> Option<i64> {
    (-16i64..=16).find(|i| Atom::num(*i).as_view() == v)
}

fn x_of(l: &Loop, i: i64, j: i64) -> Atom {
    match (i.min(j), i.max(j)) {
        (1, 1) => Atom::var(l.x[0]),
        (1, 2) => Atom::var(l.x[1]),
        (2, 2) => Atom::var(l.x[2]),
        other => panic!("loop momenta {other:?}"),
    }
}

/// Every pair of loop momenta contracted through a `dot_dummy_ind` -> its scalar-product symbol.
/// Panics (fail closed) on a loop momentum that is not in such a pair within one product.
fn scalarize(l: &Loop, v: AtomView<'_>) -> Atom {
    match v {
        AtomView::Add(a) => {
            let mut out = Atom::Zero;
            for t in a.iter() {
                out += scalarize(l, t);
            }
            out
        }
        AtomView::Mul(m) => {
            let mut rest = Atom::num(1);
            let mut open: BTreeMap<String, Vec<i64>> = BTreeMap::new();
            for f in m.iter() {
                if let Some((i, n)) = loop_factor(l, f) {
                    open.entry(n.to_canonical_string()).or_default().push(i);
                    continue;
                }
                if let AtomView::Pow(p) = f {
                    let (b, e) = p.get_base_exp();
                    if let Some((i, _)) = loop_factor(l, b) {
                        assert_eq!(e, Atom::num(2).as_view(), "power of a loop momentum");
                        rest = rest * x_of(l, i, i);
                        continue;
                    }
                }
                rest = rest * scalarize(l, f);
            }
            for (n, is) in open {
                assert_eq!(is.len(), 2, "loop momentum with index {n} not paired in its product");
                rest = rest * x_of(l, is[0], is[1]);
            }
            rest
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            assert!(loop_factor(l, b).is_none(), "loop momentum outside a product");
            scalarize(l, b).pow(e.to_owned())
        }
        AtomView::Fun(_) => {
            assert!(loop_factor(l, v).is_none(), "lone loop momentum");
            assert!(!v.contains_symbol(l.k), "loop momentum inside a function");
            v.to_owned()
        }
        _ => v.to_owned(),
    }
}

/// (a, b, c) of a monomial in the three scalar-product symbols.
fn exponents(l: &Loop, m: AtomView<'_>) -> [u32; 3] {
    let mut e = [0u32; 3];
    let mut one = |v: AtomView<'_>| match v {
        AtomView::Var(s) => {
            let k = l.x.iter().position(|x| *x == s.get_symbol()).expect("monomial var");
            e[k] += 1;
        }
        AtomView::Pow(p) => {
            let (b, x) = p.get_base_exp();
            let AtomView::Var(s) = b else { panic!("monomial base") };
            let k = l.x.iter().position(|y| *y == s.get_symbol()).expect("monomial var");
            e[k] += u32::try_from(small_int(x).expect("exp")).unwrap();
        }
        AtomView::Num(_) => {}
        other => panic!("monomial factor {other}"),
    };
    match m {
        AtomView::Mul(mm) => mm.iter().for_each(&mut one),
        other => one(other),
    }
    e
}

/// The monomial written as Vakint writes loop scalar products, fresh dummies.
fn loop_monomial(l: &Loop, e: [u32; 3], next: &mut i64) -> Atom {
    let mut out = Atom::num(1);
    let mut k = |i: i64, n: i64| function!(l.k, i, function!(l.ddi, n));
    for _ in 0..e[0] {
        *next += 1;
        out = out * k(1, *next).pow(Atom::num(2));
    }
    for _ in 0..e[1] {
        *next += 1;
        out = out * k(1, *next) * k(2, *next);
    }
    for _ in 0..e[2] {
        *next += 1;
        out = out * k(2, *next).pow(Atom::num(2));
    }
    out
}

fn stage_json() -> String {
    let totals = TOTALS.lock().unwrap().take().unwrap_or_default();
    let mut stages = totals
        .exclusive
        .into_iter()
        .map(|(stage, (s, n))| (stage, s, n))
        .collect::<Vec<_>>();
    stages.sort_by(|a, b| b.1.total_cmp(&a.1));
    stages
        .iter()
        .map(|(stage, s, n)| format!("\"{stage}\":[{s:.4},{n}]"))
        .collect::<Vec<_>>()
        .join(",")
}

fn main() {
    tracing::subscriber::set_global_default(StageCollector).expect("subscriber");
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 5 {
        eprintln!("usage: coeff_replay <call> <in-graph value> <together|split> <out dir> [--no-compare]");
        std::process::exit(2);
    }
    let (call_file, value_file, mode, out_dir) = (&args[1], &args[2], &args[3], &args[4]);
    let compare = !args.iter().any(|a| a == "--no-compare");
    std::fs::create_dir_all(out_dir).expect("out dir");
    let vakint = Vakint::new().expect("vakint");
    let (terms, nterms) = read_call(call_file);
    let settings = forest_settings(nterms);
    let s = &vakint::symbols::S;
    let l = Loop {
        k: s.k,
        ddi: s.dot_dummy_ind,
        x: [symbol!("g1::x11"), symbol!("g1::x12"), symbol!("g1::x22")],
    };
    let eps = symbol!("gammalooprs::ε");

    // Preparation: per term the distinct loop monomials and one symbol per coefficient.
    let started = Instant::now();
    let mut hidden = Vec::new(); // (term, symbol, C)
    let mut scalar_checks = Vec::new(); // (alias, integral, monomial alone)
    let mut expression = VakintExpression(Vec::new());
    let mut next = 900_000i64;
    let mut per_term = Vec::new();
    let mut original_bytes = 0usize;
    for (t, (integral, numerator)) in terms.iter().enumerate() {
        let num = parse(&rename_labels(numerator));
        original_bytes += num.as_view().get_byte_size();
        let scal = scalarize(&l, num.as_view());
        assert!(!scal.contains_symbol(l.k), "term {t}: a loop momentum is left");
        let xs: Vec<Atom> = l.x.iter().map(|x| Atom::var(*x)).collect();
        let list = scal.coefficient_list::<u8>(&xs);
        let mut new_num = Atom::Zero;
        let mut mons = Vec::new();
        let mut coeff_bytes = 0usize;
        for (j, (mono, coeff)) in list.into_iter().enumerate() {
            let e = exponents(&l, mono.as_view());
            assert!(!coeff.contains_symbol(l.x[0]) && !coeff.contains_symbol(l.x[1]) && !coeff.contains_symbol(l.x[2]));
            // The alias: a function of our own namespace with an integer argument (an opaque
            // spectator at every step of the two-loop path).
            let c = function!(symbol!("g1::C"), hidden.len() as i64);
            coeff_bytes += coeff.as_view().get_byte_size();
            let monomial = loop_monomial(&l, e, &mut next);
            new_num += &monomial * &c;
            scalar_checks.push((c.clone(), parse(integral), monomial));
            mons.push(format!("[{},{},{}]", e[0], e[1], e[2]));
            hidden.push((t, c, coeff));
        }
        per_term.push(format!(
            "{{\"term\":{t},\"monomials\":{},\"which\":[{}],\"coefficient_bytes\":{coeff_bytes},\"new_numerator_bytes\":{}}}",
            mons.len(),
            mons.join(","),
            new_num.as_view().get_byte_size()
        ));
        expression.0.push(VakintTerm {
            integral: parse(integral),
            numerator: new_num,
            vectors: Vec::new(),
        });
    }
    println!(
        "{{\"phase\":\"prepare\",\"terms\":{},\"nterms\":{nterms},\"original_numerator_bytes\":{original_bytes},\"aliases\":{},\"seconds\":{:.3},\"hwm_kb\":{},\"per_term\":[{}]}}",
        terms.len(),
        hidden.len(),
        started.elapsed().as_secs_f64(),
        status_kb("VmHWM:"),
        per_term.join(",")
    );

    // Evaluation, together or one call per term.
    *TOTALS.lock().unwrap() = Some(StageTotals::default());
    reset_hwm();
    let rss0 = status_kb("VmRSS:");
    let started = Instant::now();
    let value: Atom = if mode == "split" {
        let mut sum = Atom::Zero;
        for term in expression.0 {
            let mut one = VakintExpression(vec![term]);
            one.evaluate_integral(&vakint, &settings)
                .unwrap_or_else(|e| panic!("evaluate_integral: {e}"));
            sum += Atom::from(one);
        }
        sum
    } else {
        expression
            .evaluate_integral(&vakint, &settings)
            .unwrap_or_else(|e| panic!("evaluate_integral: {e}"));
        expression.into()
    };
    let seconds = started.elapsed().as_secs_f64();
    let peak = status_kb("VmHWM:");
    std::fs::write(format!("{out_dir}/hidden_value_{mode}.txt"), value.to_canonical_string()).ok();
    println!(
        "{{\"phase\":\"evaluate\",\"mode\":\"{mode}\",\"seconds\":{seconds:.3},\"rss_before_kb\":{rss0},\"peak_kb\":{peak},\"result_bytes\":{},\"stages_exclusive\":{{{}}}}}",
        value.as_view().get_byte_size(),
        stage_json()
    );

    // For every alias, the scalar integral of its loop monomial alone (plain call, no alias, no
    // tensor) equals the alias's coefficient in the aliased result.
    if args.iter().any(|a| a == "--scalar-check") {
        let started = Instant::now();
        let csyms: Vec<Atom> = scalar_checks.iter().map(|(c, _, _)| c.clone()).collect();
        let by_c: BTreeMap<String, Atom> = value
            .expand()
            .coefficient_list::<u8>(&csyms)
            .into_iter()
            .map(|(m, l)| (m.to_canonical_string(), l))
            .collect();
        let mut equal = 0usize;
        let mut differ = Vec::new();
        for (c, integral, monomial) in &scalar_checks {
            let mut one = VakintExpression(vec![VakintTerm {
                integral: integral.clone(),
                numerator: monomial.clone(),
                vectors: Vec::new(),
            }]);
            one.evaluate_integral(&vakint, &settings)
                .unwrap_or_else(|e| panic!("evaluate_integral (scalar): {e}"));
            let plain: Atom = one.into();
            let lc = by_c.get(&c.to_canonical_string()).cloned().unwrap_or(Atom::Zero);
            if (&lc - &plain).expand().is_zero() {
                equal += 1;
            } else {
                differ.push(c.to_canonical_string());
            }
        }
        println!(
            "{{\"phase\":\"scalar_check\",\"aliases_compared\":{},\"equal\":{equal},\"differences\":{},\"differing\":{:?},\"seconds\":{:.3}}}",
            scalar_checks.len(),
            differ.len(),
            differ,
            started.elapsed().as_secs_f64()
        );
    }

    // Rebuild: sum over c of (Laurent polynomial of c's coefficient) x (Taylor polynomial of C),
    // keeping the orders Vakint kept.
    let started = Instant::now();
    let value_text = value.to_canonical_string();
    assert!(!value_text.contains("tensor_scalar_coefficient"), "a tensor_scalar_coefficient is left");
    let csyms: Vec<Atom> = hidden.iter().map(|(_, c, _)| c.clone()).collect();
    let by_c = value.expand().coefficient_list::<u8>(&csyms);
    let lowest = -(2i64); // two loops: the series starts at eps^-2
    let mut rebuilt = Atom::Zero;
    let mut seen = 0usize;
    let shift = Atom::var(eps).pow(Atom::num(-lowest));
    for (cmono, lc) in by_c {
        if cmono == Atom::num(1) {
            assert!(lc.expand().is_zero(), "a part of the value without any hidden coefficient");
            continue;
        }
        // linear in the aliases, none in a denominator: every alias monomial is one alias to power 1
        let (_, _, c_atom) = hidden
            .iter()
            .find(|(_, c, _)| *c == cmono)
            .unwrap_or_else(|| panic!("not linear in the aliases: {cmono}"));
        seen += 1;
        // L_c = eps^lowest * sum_k l_k eps^k, k = 0..kmax
        let shifted = (&lc * &shift).expand();
        let lk = shifted.coefficient_list::<u8>(&[Atom::var(eps)]);
        let mut orders = BTreeMap::new();
        for (m, coeff) in lk {
            let k = if m == Atom::num(1) {
                0
            } else if m == Atom::var(eps) {
                1
            } else if let AtomView::Pow(p) = m.as_view() {
                small_int(p.get_base_exp().1).expect("eps power")
            } else {
                panic!("eps monomial {m}")
            };
            orders.insert(k, coeff);
        }
        let kmax = *orders.keys().max().unwrap_or(&0);
        // Taylor coefficients of C in eps up to kmax.
        let mut taylor = Vec::new();
        let mut der = c_atom.clone();
        let mut fact = 1i64;
        for m in 0..=kmax {
            if m > 0 {
                der = der.derivative(eps);
                fact *= m;
            }
            let at0 = der.replace(Atom::var(eps)).with(Atom::Zero);
            taylor.push(at0 / Atom::num(fact));
        }
        for (k, l_k) in &orders {
            for (m, c_m) in taylor.iter().enumerate() {
                let m = m as i64;
                if k + m <= kmax {
                    rebuilt += l_k * c_m * Atom::var(eps).pow(Atom::num(k + m + lowest));
                }
            }
        }
    }
    println!(
        "{{\"phase\":\"rebuild\",\"coefficients_seen\":{seen},\"of\":{},\"seconds\":{:.3}}}",
        hidden.len(),
        started.elapsed().as_secs_f64()
    );
    if !compare {
        return;
    }
    let started = Instant::now();
    let reference = parse(&rename_labels(&read_text(value_file)));
    let difference = (&reference - &rebuilt).expand();
    let zero = difference.is_zero();
    std::fs::write(format!("{out_dir}/difference_{mode}.txt"), difference.to_canonical_string()).ok();
    println!(
        "{{\"phase\":\"compare\",\"difference_expands_to_zero\":{zero},\"difference_bytes\":{},\"seconds\":{:.3},\"hwm_kb\":{}}}",
        difference.as_view().get_byte_size(),
        started.elapsed().as_secs_f64(),
        status_kb("VmHWM:")
    );
    if !zero {
        std::process::exit(1);
    }
}
