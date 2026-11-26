//! Review 2 of the reciprocal line squares (`astra-impl-2`): the reviewer's
//! probes as tests, on every entry they name (public evaluation, ordinary
//! closures, the direct closure path with its decline to the ordinary path,
//! the strict remainder boundary with single and block sources, batched
//! Forcer closures), each against an explicitly written control.
//!
//! Settings that are fixed once per process (`BETA_RUSTRED_MAX_RANK`,
//! `VAKINT_P_BOUNDARY_BLOCKS`) are varied by running an ignored test of this
//! module in a child process of the test binary.

use symbolica::atom::{Atom, AtomCore};

use super::RustRedMasterMode;
use crate::p_integral::{
    BoundaryOptions, BoundaryPattern, DirectClosureInput, ForcerOptions, MassiveClosure,
    RemainderBoundary,
};
use crate::utils::vakint_macros::vk_parse;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions, Vakint,
    VakintSettings,
};

pub(super) fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

pub(super) fn is_exact_zero(difference: Atom) -> bool {
    let difference = difference.expand();
    difference.is_zero() || difference.together().expand().is_zero()
}

pub(super) fn assert_equal_nonzero(left: &Atom, right: &Atom, what: &str) {
    assert!(
        is_exact_zero(left - right),
        "{what}: values differ:\n{left}\n{right}"
    );
    assert!(
        !right.expand().is_zero(),
        "{what}: a zero value proves nothing"
    );
}

/// Public evaluation settings (RustRed, symbolic masters, G scheme).
pub(super) fn settings() -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        form_exe_path: "/rustred-p-integrals-must-not-call-form".into(),
        integral_normalization_factor: LoopNormalizationFactor::GScheme,
        number_of_terms_in_epsilon_expansion: 5,
        run_time_decimal_precision: 40,
        use_dot_product_notation: true,
        n_cores: 1,
        ..VakintSettings::default()
    }
}

/// FORM 5 for Forcer (`VAKINT_TEST_FORM5`, else the default FORM when it is
/// version 5).
fn form5() -> Option<String> {
    std::env::var("VAKINT_TEST_FORM5").ok().or_else(|| {
        let form = crate::default_form_exe_path();
        crate::p_integral::forcer::forcer_form_version(&form)
            .is_ok()
            .then_some(form)
    })
}

/// The closure settings of the reviewer's probes (as the closure-file tests:
/// retained masters, MSbar, three ε terms); `forcer_first` puts Forcer before
/// RustRed in the evaluation order.
pub(super) fn closure_settings(forcer_first: bool, form: Option<String>) -> VakintSettings {
    let rustred = EvaluationMethod::RustRed(RustRedEvaluationOptions {
        master_mode: RustRedMasterMode::Retain,
    });
    let order = if forcer_first {
        vec![
            EvaluationMethod::Forcer(ForcerOptions {
                master_mode: RustRedMasterMode::Retain,
            }),
            rustred,
        ]
    } else {
        vec![rustred]
    };
    VakintSettings {
        evaluation_order: EvaluationOrder(order),
        form_exe_path: form.unwrap_or_else(|| "/rustred-p-integrals-must-not-call-form".into()),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: 3,
        run_time_decimal_precision: 40,
        use_dot_product_notation: false,
        n_cores: 1,
        ..VakintSettings::default()
    }
}

pub(super) fn closing(power: i64) -> MassiveClosure {
    MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("M2"),
        power,
    }
}

pub(super) fn identity_routing(loops: i64) -> Vec<(Atom, Atom)> {
    let mut routing = (1..=loops)
        .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
        .collect::<Vec<_>>();
    routing.push((parse("p(1)"), parse("p(1)")));
    routing
}

pub(super) fn direct_input(topology: &str, numerator: &str, loops: i64) -> DirectClosureInput {
    DirectClosureInput {
        topology: parse(topology),
        routing: identity_routing(loops),
        numerator: parse(numerator),
    }
}

/// The closure value through the ordinary closure batch.
pub(super) fn ordinary(
    engine: &Vakint,
    settings: &VakintSettings,
    input: &DirectClosureInput,
) -> Result<Atom, String> {
    MassiveClosure::evaluate_batch(engine, settings, &[(closing(2), input.ordinary())])
        .map(|mut values| values.pop().unwrap())
        .map_err(|error| error.to_string())
}

/// The closure value through the direct path (declines go to the ordinary
/// path).
pub(super) fn direct(
    engine: &Vakint,
    settings: &VakintSettings,
    input: &DirectClosureInput,
) -> Result<Atom, String> {
    MassiveClosure::evaluate_direct_batch(engine, settings, &[(closing(2), input.clone())])
        .map(|mut values| values.pop().unwrap())
        .map_err(|error| error.to_string())
}

/// The closure value through the strict remainder boundary (no ordinary
/// fallback).
pub(super) fn strict(
    engine: &Vakint,
    settings: &VakintSettings,
    input: &DirectClosureInput,
) -> Result<Atom, String> {
    RemainderBoundary::from_direct(&closing(2), input)
        .evaluate(engine, settings, BoundaryOptions { strict: true })
        .map_err(|error| error.to_string())
}

/// Runs the ignored test `name` of this module in a child process of the
/// test binary with `env` set (`None` removes a variable).
fn in_child(name: &str, env: &[(&str, Option<&str>)]) {
    let module = module_path!()
        .split_once("::")
        .map(|(_, path)| path)
        .unwrap();
    let test = format!("{module}::{name}");
    let mut command = std::process::Command::new(std::env::current_exe().unwrap());
    command.args([
        "--exact",
        &test,
        "--include-ignored",
        "--nocapture",
        "--test-threads",
        "1",
    ]);
    for (key, value) in env {
        match value {
            Some(value) => command.env(key, value),
            None => command.env_remove(key),
        };
    }
    let output = command.output().unwrap();
    let text = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        output.status.success() && text.contains("1 passed"),
        "{test} with {env:?}:\n{text}"
    );
}

// ---------------------------------------------------------------- finding 1

/// The cut of finding 1: a massless tadpole `k(1)` and the tree line `p(1)`.
pub(super) const TADPOLE_CUT: &str = "topo(prop(1,edge(1,1),k(1),0,1)*prop(2,edge(1,2),p(1),0,1))";
/// P1L with its second line pinched, in long form.
pub(super) const PINCHED_CUT: &str =
    "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),p(1)-k(1),0,0))";

/// Finding 1, direct closure with a rational input: the extra denominator
/// `1/dot(k(1)-p(1),k(1)-p(1))` is no line of the cut, so the cut is not
/// scaleless for this integrand (it is the bubble over `p²`). Every closure
/// route refuses it with the same typed error; the bubble over `dot(p,p)`
/// (the control) is nonzero and equal on every route.
#[test]
fn a_rational_input_on_a_scaleless_cut_is_refused_on_every_route() {
    let engine = Vakint::new().unwrap();
    let settings = closure_settings(false, None);
    let rational = direct_input(TADPOLE_CUT, "1/dot(k(1)-p(1),k(1)-p(1))", 1);
    let routes: [(
        &str,
        fn(&Vakint, &VakintSettings, &DirectClosureInput) -> Result<Atom, String>,
    ); 3] = [
        ("ordinary", ordinary),
        ("direct", direct),
        ("strict", strict),
    ];
    for (route, evaluate) in routes {
        let error = evaluate(&engine, &settings, &rational)
            .err()
            .unwrap_or_else(|| panic!("{route}: the rational input was not refused"));
        assert!(
            error.contains("reciprocal numerator factor"),
            "{route}: {error}"
        );
        assert!(error.contains("dot(p(1),k(1))"), "{route}: {error}");
    }
    assert!(
        closing(2)
            .lower_direct(&engine, &settings, &rational)
            .is_err(),
        "lower_direct must refuse, not lower to an empty closure"
    );
    let bubble = direct_input("topo(P1L(p(1),1,1))", "1/dot(p(1),p(1))", 1);
    let control = ordinary(&engine, &settings, &bubble).unwrap();
    for (route, evaluate) in routes {
        let value = evaluate(&engine, &settings, &bubble).unwrap();
        assert_equal_nonzero(&value, &control, route);
    }
}

/// Finding 1, residual numerators: a graph scaleless by its powers (or one
/// that a reciprocal leaves scaleless) vanishes only with a polynomial
/// residual and loop-free spectators. An exponential of a loop momentum, a
/// reciprocal hidden in a function, and a vanishing shift with such a
/// residual are refused by name, publicly and through every closure route;
/// polynomial zeros and loop-free spectators stay zero; a mixed sum with one
/// vanishing and one surviving shift keeps the surviving one.
#[test]
fn scaleless_graphs_need_a_certified_polynomial_residual() {
    let engine = Vakint::new().unwrap();
    let settings = settings();
    let evaluate = |text: &str| {
        engine
            .evaluate(&settings, parse(text).as_view())
            .map_err(|error| error.to_string())
    };
    let bubble = evaluate("topo(P1L(p(1),1,1))").unwrap();
    for (text, named) in [
        (
            "topo(P1L(p(1),1,0))*exp(x*dot(k(1),p(1)))/dot(k(1),k(1))",
            "^(x*dot(p(1),k(1)))",
        ),
        ("topo(P1L(p(1),1,0))*f(1/dot(k(1)-p(1),k(1)-p(1)))", "f("),
        ("topo(P1L(p(1),1,1))*f(1/dot(k(1)-p(1),k(1)-p(1)))", "f("),
        (
            "topo(P1L(p(1),1,0))*exp(x*dot(k(1),p(1)))",
            "^(x*dot(p(1),k(1)))",
        ),
        ("topo(P1L(p(1),0,0))*g(dot(k(1),k(1)))", "g("),
        (
            "topo(P1L(p(1),1,0))*(exp(x*dot(k(1),p(1)))/dot(k(1),k(1)) + y/dot(k(1)-p(1),k(1)-p(1)))",
            "^(x*dot(p(1),k(1)))",
        ),
    ] {
        let error = evaluate(text)
            .err()
            .unwrap_or_else(|| panic!("{text}: not refused"));
        assert!(error.contains(named), "{text}: {error}");
    }
    // Polynomial zeros (indexed and dot spellings) and loop-free spectators.
    for text in [
        "topo(P1L(p(1),1,0))*(1+x*dot(k(1),p(1))+dot(k(1),k(1))^2)",
        "topo(P1L(p(1),1,0))*k(1,mu)*p(1,mu)*exp(x*dot(p(1),p(1)))",
        "topo(P1L(p(1),0,0))*(dot(k(1),k(1))+1)^3*h(dot(p(1),p(1)))",
    ] {
        assert!(evaluate(text).unwrap().is_zero(), "{text}");
    }
    // One vanishing shift (line 1 of the tadpole) and one surviving shift.
    let mixed =
        evaluate("topo(P1L(p(1),1,0))*(x/dot(k(1),k(1)) + y/dot(k(1)-p(1),k(1)-p(1)))").unwrap();
    assert_equal_nonzero(&mixed, &(parse("y") * &bubble), "mixed");

    // The same residuals as closures, on every route.
    let settings = closure_settings(false, None);
    let routes: [(
        &str,
        fn(&Vakint, &VakintSettings, &DirectClosureInput) -> Result<Atom, String>,
    ); 3] = [
        ("ordinary", ordinary),
        ("direct", direct),
        ("strict", strict),
    ];
    for numerator in [
        "exp(x*dot(k(1),p(1)))/dot(k(1),k(1))",
        "f(1/dot(k(1)-p(1),k(1)-p(1)))",
        "exp(x*dot(k(1),p(1)))",
    ] {
        let input = direct_input(PINCHED_CUT, numerator, 1);
        for (route, evaluate) in routes {
            assert!(
                evaluate(&engine, &settings, &input).is_err(),
                "{route} {numerator}: not refused"
            );
        }
    }
    let mixed = direct_input(
        PINCHED_CUT,
        "x/dot(k(1),k(1)) + y/dot(k(1)-p(1),k(1)-p(1))",
        1,
    );
    let control = ordinary(
        &engine,
        &settings,
        &direct_input("topo(P1L(p(1),1,1))", "y", 1),
    )
    .unwrap();
    for (route, evaluate) in [
        ("ordinary", ordinary as fn(_, _, _) -> _),
        ("direct", direct),
    ] {
        let value = evaluate(&engine, &settings, &mixed).unwrap();
        assert_equal_nonzero(&value, &control, route);
    }
}

// ---------------------------------------------------------------- finding 2

/// Finding 2: `P2L` with line 4 (`k(1)+σp(1)`) at power 0 or -1 and the
/// numerator raising exactly that line is the all-ones kite (and the second
/// pair of the review), publicly and through the ordinary and direct closure
/// routes, for both heads and both numerator spellings (dot and contracted
/// index), against explicitly shifted controls.
#[test]
fn a_pinched_line_raised_by_its_reciprocal_survives_normalization() {
    let engine = Vakint::new().unwrap();
    let public = settings();
    let evaluate = |text: &str| engine.evaluate(&public, parse(text).as_view());
    for (head, sign) in [("p(1)", "+"), ("-p(1)", "-")] {
        let q4 = format!("k(1){sign}p(1)");
        let dot = format!("dot({q4},{q4})");
        let index = format!("(k(1,mu)^2{sign}2*k(1,mu)*p(1,mu)+p(1,mu)^2)");
        let kite = evaluate(&format!("topo(P2L({head},1,1,1,1,1))")).unwrap();
        for (power, n) in [(0, 1), (-1, 2)] {
            for square in [&dot, &index] {
                let text = format!("topo(P2L({head},1,1,1,{power},1))/{square}^{n}");
                let value = evaluate(&text).unwrap_or_else(|error| panic!("{text}: {error}"));
                assert_equal_nonzero(&value, &kite, &text);
            }
        }
        let text = format!("topo(P2L({head},1,3,0,0,2))/{dot}");
        let value = evaluate(&text).unwrap_or_else(|error| panic!("{text}: {error}"));
        let control = evaluate(&format!("topo(P2L({head},1,3,0,1,2))")).unwrap();
        assert_equal_nonzero(&value, &control, &text);
    }
    // Closures (head p(1)): ordinary and direct.
    let settings = closure_settings(false, None);
    let control = ordinary(
        &engine,
        &settings,
        &direct_input("topo(P2L(p(1),1,1,1,1,1))", "x", 2),
    )
    .unwrap();
    for (power, numerator) in [
        (0, "x/dot(k(1)+p(1),k(1)+p(1))"),
        (
            -1,
            "x/((k(1,mu)^2+2*k(1,mu)*p(1,mu)+p(1,mu)^2)*dot(k(1)+p(1),k(1)+p(1)))",
        ),
    ] {
        let input = direct_input(&format!("topo(P2L(p(1),1,1,1,{power},1))"), numerator, 2);
        for (route, evaluate) in [
            ("ordinary", ordinary as fn(_, _, _) -> _),
            ("direct", direct),
        ] {
            let value = evaluate(&engine, &settings, &input)
                .unwrap_or_else(|error| panic!("{route} {numerator}: {error}"));
            assert_equal_nonzero(&value, &control, &format!("{route} {numerator}"));
        }
    }
}

// ---------------------------------------------------------------- finding 3

/// Finding 3: the strict boundary (single numerator and blocks, the block
/// reuse on and off) and the direct path keep the polynomial zero of a
/// pinched cut with and without the rank limit; a reciprocal that lifts the
/// same topology is evaluated (strict: refused with its reason, never zero),
/// and an unmatched one is refused by name on every route.
#[test]
fn the_strict_boundary_keeps_a_polynomial_zero_under_every_rank_setting() {
    for rank in [None, Some("40"), Some("0")] {
        for blocks in [None, Some("off")] {
            in_child(
                "child_strict_boundary_polynomial_zero",
                &[
                    ("BETA_RUSTRED_MAX_RANK", rank),
                    ("VAKINT_P_BOUNDARY_BLOCKS", blocks),
                ],
            );
        }
    }
}

#[test]
#[ignore = "run by the_strict_boundary_keeps_a_polynomial_zero_under_every_rank_setting"]
fn child_strict_boundary_polynomial_zero() {
    let engine = Vakint::new().unwrap();
    let settings = closure_settings(false, None);
    for numerator in [
        "1+dot(p(1),k(1))",
        "x*dot(k(1),k(1))^2+dot(p(1),p(1))*dot(k(1),p(1))",
    ] {
        let input = direct_input(PINCHED_CUT, numerator, 1);
        assert!(
            strict(&engine, &settings, &input)
                .unwrap_or_else(|error| panic!("strict {numerator}: {error}"))
                .is_zero()
        );
        assert!(direct(&engine, &settings, &input).unwrap().is_zero());
        assert!(ordinary(&engine, &settings, &input).unwrap().is_zero());
        closing(2)
            .lower_direct(&engine, &settings, &input)
            .unwrap()
            .unwrap_or_else(|| panic!("{numerator}: the direct path declines this closure"));
    }
    // Blocks: two patterns, a repeated block.
    let boundary = RemainderBoundary::new(
        "pinched",
        parse("p(1)"),
        parse("M2"),
        identity_routing(1),
        vec![parse("1+dot(p(1),k(1))"), parse("dot(k(1),k(1))")],
        vec![
            BoundaryPattern {
                topology: parse(PINCHED_CUT),
                closure_power: 2,
                terms: vec![
                    (0, parse("x")),
                    (1, parse("y")),
                    (0, parse("dot(k(1),p(1))")),
                ],
            },
            BoundaryPattern {
                topology: parse(PINCHED_CUT),
                closure_power: 3,
                terms: vec![(1, parse("1")), (1, parse("z"))],
            },
        ],
    )
    .unwrap();
    assert!(
        boundary
            .evaluate(&engine, &settings, BoundaryOptions { strict: true })
            .unwrap()
            .is_zero()
    );
    // A reciprocal that lifts the same topology: the bubble, never zero.
    let lifting = direct_input(PINCHED_CUT, "x/dot(p(1)-k(1),p(1)-k(1))", 1);
    let control = ordinary(
        &engine,
        &settings,
        &direct_input("topo(P1L(p(1),1,1))", "x", 1),
    )
    .unwrap();
    for (route, evaluate) in [
        ("ordinary", ordinary as fn(_, _, _) -> _),
        ("direct", direct),
    ] {
        let value = evaluate(&engine, &settings, &lifting).unwrap();
        assert_equal_nonzero(&value, &control, route);
    }
    let error = strict(&engine, &settings, &lifting).unwrap_err();
    assert!(error.contains("reciprocal"), "{error}");
    // An unmatched reciprocal: refused by name on every route.
    let unmatched = direct_input(PINCHED_CUT, "x/dot(k(1)+2*p(1),k(1)+2*p(1))", 1);
    for (route, evaluate) in [
        ("ordinary", ordinary as fn(_, _, _) -> _),
        ("direct", direct),
        ("strict", strict),
    ] {
        let error = evaluate(&engine, &settings, &unmatched).unwrap_err();
        assert!(
            error.contains("reciprocal numerator factor"),
            "{route}: {error}"
        );
    }
}

// ---------------------------------------------------------------- finding 4

/// Finding 4: a reciprocal whose base expands to a nonzero loop-free value is
/// that value's reciprocal (a spectator, no shift); an identically zero base
/// is refused. Compared with the simplified controls publicly, on a pinched
/// graph and through the ordinary closure route.
#[test]
fn a_reciprocal_of_a_loop_free_value_is_a_spectator() {
    let engine = Vakint::new().unwrap();
    let public = settings();
    let evaluate = |text: &str| engine.evaluate(&public, parse(text).as_view());
    let s = "dot(k(1),k(1))";
    let t = "dot(p(1),p(1))";
    let bubble = evaluate("topo(P1L(p(1),1,1))").unwrap();
    let one = format!("((1+{s})^2-{s}^2-2*{s})");
    let t_squared = format!("(({t}+{s})^2-{s}^2-2*{t}*{s})");
    let value = evaluate(&format!("topo(P1L(p(1),1,1))/{one}")).unwrap();
    assert_equal_nonzero(&value, &bubble, "1/1");
    let value = evaluate(&format!("topo(P1L(p(1),1,1))/{t_squared}")).unwrap();
    let control = evaluate(&format!("topo(P1L(p(1),1,1))/{t}^2")).unwrap();
    assert_equal_nonzero(&value, &control, "1/t^2");
    // With a line reciprocal in the same product, on a pinched graph.
    let value = evaluate(&format!(
        "topo(P1L(p(1),1,0))*x/{one}/dot(k(1)-p(1),k(1)-p(1))"
    ))
    .unwrap();
    assert_equal_nonzero(&value, &(parse("x") * &bubble), "pinched");
    assert!(
        evaluate(&format!("topo(P1L(p(1),1,0))/{one}"))
            .unwrap()
            .is_zero()
    );
    let error = evaluate(&format!("topo(P1L(p(1),1,1))/((1+{s})^2-{s}^2-2*{s}-1)"))
        .unwrap_err()
        .to_string();
    assert!(error.contains("identically zero"), "{error}");
    // Ordinary closure route.
    let settings = closure_settings(false, None);
    let control = ordinary(
        &engine,
        &settings,
        &direct_input("topo(P1L(p(1),1,1))", "x/dot(p(1),p(1))^2", 1),
    )
    .unwrap();
    let value = ordinary(
        &engine,
        &settings,
        &direct_input("topo(P1L(p(1),1,1))", &format!("x/{t_squared}"), 1),
    )
    .unwrap();
    assert_equal_nonzero(&value, &control, "closure 1/t^2");
}

// ---------------------------------------------------------------- finding 5

/// Finding 5: batched ordinary closures with Forcer selected (Forcer first;
/// RustRed with the rank limit, in a child process) absorb every reciprocal:
/// two owners with different closing powers and mixed shifts equal their
/// separately shifted controls, owner by owner. Live FORM 5 only.
#[test]
fn batched_forcer_closures_absorb_reciprocals() {
    let Some(form) = form5() else {
        eprintln!("batched_forcer_closures_absorb_reciprocals: no FORM 5, skipped");
        return;
    };
    batched_closures_match_their_controls(&closure_settings(true, Some(form.clone())), false);
    for rank in ["0", "40"] {
        in_child(
            "child_batched_rank_limit_closures",
            &[
                ("BETA_RUSTRED_MAX_RANK", Some(rank)),
                ("VAKINT_TEST_FORM5", Some(&form)),
            ],
        );
    }
}

#[test]
#[ignore = "run by batched_forcer_closures_absorb_reciprocals"]
fn child_batched_rank_limit_closures() {
    // Rank 0: every request of these owners (rank >= 1) goes to Forcer, as
    // under Forcer-first selection; rank 40: every request stays on RustRed.
    let forcer = std::env::var("BETA_RUSTRED_MAX_RANK").as_deref() == Ok("0");
    batched_closures_match_their_controls(&closure_settings(false, form5()), forcer);
}

fn batched_closures_match_their_controls(settings: &VakintSettings, forcer_controls: bool) {
    // The controls are evaluated by the backend the requests take, so that
    // the master representations agree (Forcer values or retained RustRed
    // masters).
    let control_settings = if forcer_controls {
        closure_settings(true, form5())
    } else {
        settings.clone()
    };
    let engine = Vakint::new().unwrap();
    let bubble = |a: i64, b: i64| {
        parse(&format!(
            "topo(prop(1,edge(1,2),k(1),0,{a})*prop(2,edge(1,2),p(1)-k(1),0,{b}))"
        ))
    };
    let owners = [
        (
            closing(2),
            parse("dot(k(1),p(1))/dot(k(1),k(1))") * bubble(1, 1),
            parse("dot(k(1),p(1))") * bubble(2, 1),
        ),
        (
            closing(3),
            parse(
                "x/dot(k(1)-p(1),k(1)-p(1)) + dot(k(1),p(1))^2/dot(k(1),k(1))^2 + y*dot(k(1),p(1))",
            ) * bubble(1, 1),
            parse("x") * bubble(1, 2)
                + parse("dot(k(1),p(1))^2") * bubble(3, 1)
                + parse("y*dot(k(1),p(1))") * bubble(1, 1),
        ),
    ];
    let batch = owners
        .iter()
        .map(|(closure, input, _)| (closure.clone(), input.clone()))
        .collect::<Vec<_>>();
    let values = MassiveClosure::evaluate_batch(&engine, settings, &batch)
        .unwrap_or_else(|error| panic!("batched reciprocal closures: {error}"));
    for ((closure, _, control), value) in owners.iter().zip(&values) {
        let control = MassiveClosure::evaluate_batch(
            &engine,
            &control_settings,
            &[(closure.clone(), control.clone())],
        )
        .unwrap()
        .pop()
        .unwrap();
        assert_equal_nonzero(value, &control, &format!("owner power {}", closure.power));
    }
}

// ---------------------------------------------------------------- finding 6

/// Finding 6: out-of-range powers are typed input errors, never panics,
/// through the ordinary reduction, the public evaluation and the scaleless
/// lift.
#[test]
fn out_of_range_powers_are_input_errors() {
    let engine = Vakint::new().unwrap();
    let settings = settings();
    for text in [
        "topo(P1L(p(1),1,1))*dot(k(1),k(1))^(-9223372036854775807)",
        "topo(P1L(p(1),1,1))*dot(k(1),k(1))^(-9223372036854775808)",
        "topo(P1L(p(1),1,0))*dot(k(1)-p(1),k(1)-p(1))^(-9223372036854775807)",
        "topo(P1L(p(1),1,0))*dot(k(1)-p(1),k(1)-p(1))^(-9223372036854775807)/(2*dot(k(1)-p(1),k(1)-p(1)))",
        "topo(P1L(p(1),1,1))*(dot(k(1),k(1))^4)^(-2305843009213693952)",
        "topo(P1L(p(1),1,1))*dot(k(1),k(1))^(-100000000000000000000)",
    ] {
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            engine.evaluate(&settings, parse(text).as_view())
        }));
        match outcome {
            Ok(Err(error)) => {
                let error = error.to_string();
                assert!(error.contains("range"), "{text}: {error}");
            }
            Ok(Ok(value)) => panic!("{text}: evaluated to {value}"),
            Err(_) => panic!("{text}: panicked"),
        }
    }
}

// ------------------------------------------------- independent verifier, round 2

/// Verifier finding 1: an identically zero denominator is refused on every
/// route and in both spellings. Expanded (the ordinary closure input) or
/// written in dot notation (the index spelling) it becomes the non-finite
/// number `⧞`, which is never certified as a polynomial zero and never
/// evaluated; unexpanded, the absorber refuses the base by name. Scaleless
/// (pinched) and non-scaleless graphs, public evaluation, ordinary, direct and
/// strict closures.
#[test]
fn identically_zero_denominators_are_refused_on_every_route() {
    let engine = Vakint::new().unwrap();
    let s = "dot(k(1),k(1))";
    let dot_zero = format!("((1+{s})^2-{s}^2-2*{s}-1)");
    let index_zero = "(k(1,mu)*p(1,mu)-dot(k(1),p(1)))".to_string();
    // `strict`: the strict boundary on a cut that is not scaleless refuses
    // any reciprocal with the reader's reason (no ordinary fallback).
    let refused_as = |what: &str, outcome: Result<Atom, String>, strict: bool| {
        let error = outcome
            .err()
            .unwrap_or_else(|| panic!("{what}: an identically zero denominator was evaluated"));
        assert!(
            error.contains("identically zero")
                || error.contains("non-finite")
                || (strict && error.contains("a non-polynomial loop factor (strict mode)")),
            "{what}: {error}"
        );
    };
    let refused = |what: &str, outcome: Result<Atom, String>| refused_as(what, outcome, false);
    let public = settings();
    for zero in [&dot_zero, &index_zero] {
        for graph in ["topo(P1L(p(1),1,1))", "topo(P1L(p(1),1,0))"] {
            let text = format!("{graph}*x/{zero}");
            refused(
                &format!("public {text}"),
                engine
                    .evaluate(&public, parse(&text).as_view())
                    .map_err(|error| error.to_string()),
            );
        }
    }
    let settings = closure_settings(false, None);
    let routes: [(
        &str,
        fn(&Vakint, &VakintSettings, &DirectClosureInput) -> Result<Atom, String>,
    ); 3] = [
        ("ordinary", ordinary),
        ("direct", direct),
        ("strict", strict),
    ];
    for zero in [&dot_zero, &index_zero] {
        for cut in [PINCHED_CUT, "topo(P1L(p(1),1,1))"] {
            let input = direct_input(cut, &format!("x/{zero}"), 1);
            for (route, evaluate) in routes {
                refused_as(
                    &format!("{route} {cut} x/{zero}"),
                    evaluate(&engine, &settings, &input),
                    route == "strict" && cut != PINCHED_CUT,
                );
            }
        }
    }
}

/// Verifier finding 2: a massless vacuum graph has no scale, so a numerator
/// whose loop-dependent denominators are its own line squares vanishes term
/// by term (the base revision gave these zeros). A reciprocal that carries an
/// external momentum or a constant, an exponential of a loop momentum, an
/// identically zero denominator and (narrowed in review 4, astra-impl-2b
/// finding 2) a homogeneous loop-only quadric that is no line square are
/// refused.
#[test]
fn massless_vacua_with_homogeneous_reciprocals_vanish() {
    let engine = Vakint::new().unwrap();
    let settings = settings();
    let evaluate = |text: &str| {
        engine
            .evaluate(&settings, parse(text).as_view())
            .map_err(|error| error.to_string())
    };
    let tadpole = "topo(prop(1,edge(1,1),k(1),0,1))";
    let sunset = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),k(2),0,1)*prop(3,edge(1,2),k(1)+k(2),0,1))";
    let s = "dot(k(1),k(1))";
    let t = "dot(p(1),p(1))";
    for text in [
        format!("{tadpole}/{s}"),
        format!("{tadpole}*x/{s}^3"),
        format!("{tadpole}/(k(1,mu)*k(1,mu))"),
        format!("{tadpole}*dot(k(1),p(1))^2/{s}^2"),
        format!("{tadpole}/(({t}+{s})^2-{s}^2-2*{t}*{s})"),
        format!("{tadpole}*(1/{s}+y)^2"),
        format!("{sunset}/{s}"),
        format!("{sunset}/(dot(k(1),k(1))+dot(k(2),k(2))+2*dot(k(1),k(2)))^2"),
    ] {
        let value = evaluate(&text).unwrap_or_else(|error| panic!("{text}: {error}"));
        assert!(value.expand().is_zero(), "{text}: {value}");
    }
    for (text, named) in [
        (
            format!("{sunset}/(x*dot(k(1),k(1))+dot(k(2),k(2)))"),
            "vacuum graph",
        ),
        (
            format!("{tadpole}/dot(k(1)-p(1),k(1)-p(1))"),
            "vacuum graph",
        ),
        (format!("{tadpole}/({s}+x)"), "vacuum graph"),
        (format!("{sunset}/({s}*dot(k(2),k(2))+{s})"), "vacuum graph"),
        (format!("{tadpole}*exp(x*dot(k(1),p(1)))"), "vacuum graph"),
        (
            format!("{tadpole}/((1+{s})^2-{s}^2-2*{s}-1)"),
            "identically zero",
        ),
    ] {
        let error = evaluate(&text)
            .err()
            .unwrap_or_else(|| panic!("{text}: not refused"));
        assert!(error.contains(named), "{text}: {error}");
    }
}

/// Verifier finding 3 (documented as unsupported): a reciprocal of the square
/// of a momentum that is no line of the user's graph is refused by name, never
/// evaluated wrongly, even where a family completion has that line; written
/// into the graph at power 0 the same integral evaluates.
#[test]
fn a_reciprocal_of_a_momentum_absent_from_the_graph_is_refused() {
    let engine = Vakint::new().unwrap();
    let settings = settings();
    let sunset = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),k(2),0,1)*prop(5,edge(2,1),k(1)+k(2)+p(1),0,1))";
    let error = engine
        .evaluate(
            &settings,
            parse(&format!("{sunset}/dot(k(1)+p(1),k(1)+p(1))")).as_view(),
        )
        .unwrap_err()
        .to_string();
    assert!(error.contains("reciprocal numerator factor"), "{error}");
    let written = engine
        .evaluate(&settings, parse("topo(P2L(p(1),1,1,0,1,1))").as_view())
        .unwrap();
    assert!(!written.expand().is_zero());
}

/// Verifier note 5: an input line power of `i64::MIN` (no negation) is a
/// typed input error, not a panic, on a pinched and an ordinary line.
#[test]
fn an_i64_min_line_power_is_an_input_error() {
    let engine = Vakint::new().unwrap();
    let settings = settings();
    for text in [
        "topo(P1L(p(1),1,-9223372036854775808))",
        "topo(P1L(p(1),1,-9223372036854775808))/dot(k(1)-p(1),k(1)-p(1))^2",
        "topo(prop(1,edge(1,2),k(1),0,-9223372036854775808)*prop(2,edge(1,2),p(1)-k(1),0,1))",
    ] {
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            engine.evaluate(&settings, parse(text).as_view())
        }));
        match outcome {
            Ok(Err(error)) => {
                let error = error.to_string();
                assert!(error.contains("range"), "{text}: {error}");
            }
            Ok(Ok(value)) => panic!("{text}: evaluated to {value}"),
            Err(_) => panic!("{text}: panicked"),
        }
    }
}
