//! Review 2b of the reciprocal line squares (`astra-impl-2b`, findings 1-6):
//! the reviewer's probes as tests, on the entries each closure paragraph
//! names (public evaluation, ordinary closure, direct closure, the strict
//! remainder boundary with a block source and, in a child process, with a
//! single source), with the paired controls.
//!
//! The feature is narrow: a reciprocal of (a product of powers of) line
//! squares of the family or graph is absorbed term by term into line powers.
//! A zero decided from the topology needs validated graph data, a
//! domain-valid numerator and a residual that is a polynomial in the bound
//! loop momenta (on a massless vacuum: whose only loop-dependent denominators
//! are line squares of that graph). Everything else is a typed refusal, and
//! the direct and the ordinary entry agree.

use symbolica::atom::{Atom, AtomCore};
use symbolica::function;

use super::p_integral::{reduce_requests, reduce_requests_unfolded};
use super::p_reciprocal_review_tests::{
    PINCHED_CUT, assert_equal_nonzero, closing, closure_settings, direct, direct_input,
    identity_routing, is_exact_zero, ordinary, parse, settings, strict,
};
use crate::p_integral::{
    BoundaryOptions, BoundaryPattern, DirectClosureInput, P_FAMILIES, PropagatorRequest,
    RemainderBoundary,
};
use crate::symbols::S;
use crate::utils::vakint_macros::vk_symbol;
use crate::{Vakint, VakintSettings};

type Route = fn(&Vakint, &VakintSettings, &DirectClosureInput) -> Result<Atom, String>;

/// The strict remainder boundary with the numerator as its only block
/// (coefficient 1) and a second pattern on the same block (closing power 3,
/// coefficient `z`): the block source of the closure paragraphs.
fn strict_blocks(
    engine: &Vakint,
    settings: &VakintSettings,
    input: &DirectClosureInput,
) -> Result<Atom, String> {
    let boundary = RemainderBoundary::new(
        "review4",
        parse("p(1)"),
        parse("M2"),
        input.routing.clone(),
        vec![input.numerator.clone()],
        vec![
            BoundaryPattern {
                topology: input.topology.clone(),
                closure_power: 2,
                terms: vec![(0, Atom::num(1))],
            },
            BoundaryPattern {
                topology: input.topology.clone(),
                closure_power: 3,
                terms: vec![(0, parse("z"))],
            },
        ],
    )
    .map_err(|error| error.to_string())?;
    boundary
        .evaluate(engine, settings, BoundaryOptions { strict: true })
        .map_err(|error| error.to_string())
}

/// `strict_blocks`' control: the ordinary closures of its two patterns.
fn ordinary_blocks(
    engine: &Vakint,
    settings: &VakintSettings,
    input: &DirectClosureInput,
) -> Result<Atom, String> {
    let two = ordinary(engine, settings, input)?;
    let three = crate::p_integral::MassiveClosure::evaluate_batch(
        engine,
        settings,
        &[(closing(3), input.ordinary())],
    )
    .map_err(|error| error.to_string())?
    .pop()
    .unwrap();
    Ok(two + parse("z") * three)
}

/// The direct lowering alone: `Ok(true)` when it lowered (an empty lowering
/// is a zero), `Ok(false)` when it declined.
fn lowered(
    engine: &Vakint,
    settings: &VakintSettings,
    input: &DirectClosureInput,
) -> Result<bool, String> {
    closing(2)
        .lower_direct(engine, settings, input)
        .map(|lowered| lowered.is_some())
        .map_err(|error| error.to_string())
}

/// Every closure entry of the closure paragraphs (the strict single source
/// runs in a child with `VAKINT_P_BOUNDARY_BLOCKS=off`, see
/// [`child_single_source_strict_boundary`]).
fn closure_routes() -> [(&'static str, Route); 4] {
    [
        ("ordinary", ordinary),
        ("direct", direct),
        ("strict", strict),
        ("strict blocks", strict_blocks),
    ]
}

/// Runs the ignored test `name` of this module in a child process of the
/// test binary with `env` set.
fn in_child(name: &str, env: &[(&str, &str)]) {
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
        command.env(key, value);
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

fn evaluate_public(engine: &Vakint, text: &str) -> Result<Atom, String> {
    let settings = settings();
    let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        engine.evaluate(&settings, parse(text).as_view())
    }));
    match outcome {
        Ok(result) => result.map_err(|error| error.to_string()),
        Err(_) => Err(format!("PANIC on {text}")),
    }
}

fn refused(what: &str, outcome: Result<Atom, String>) -> String {
    match outcome {
        Err(error) if error.starts_with("PANIC") => panic!("{what}: {error}"),
        Err(error) => error,
        Ok(value) => panic!("{what}: evaluated to {value} instead of a refusal"),
    }
}

fn zero(what: &str, outcome: Result<Atom, String>) {
    match outcome {
        Ok(value) => assert!(is_exact_zero(value.clone()), "{what}: {value}"),
        Err(error) => panic!("{what}: refused: {error}"),
    }
}

/// The direct and the ordinary entry agree: the same value, or both a typed
/// error.
fn agree(what: &str, ordinary: Result<Atom, String>, direct: Result<Atom, String>) {
    match (&ordinary, &direct) {
        (Ok(a), Ok(b)) => assert!(is_exact_zero(a - b), "{what}: {a} != {b}"),
        (Err(_), Err(_)) => {}
        _ => panic!("{what}: ordinary {ordinary:?}, direct {direct:?}"),
    }
}

// ---------------------------------------------------------------- finding 1

const PINCHED_P1L: &str = "topo(P1L(p(1),1,0))";
const TADPOLE: &str = "topo(prop(1,edge(1,1),k(1),0,1))";

/// Numerators with a singular or malformed leaf: an identically zero
/// denominator (expanded, over a common denominator, inside a function), a
/// non-finite coefficient, exponent or vector argument, a loop-dependent
/// momentum label or index, and a loop momentum the one-loop graph does not
/// bind.
const SINGULAR: [&str; 13] = [
    "1/((1+dot(p(1),p(1)))^2-dot(p(1),p(1))^2-2*dot(p(1),p(1))-1)",
    "x/((1+y)^2-y^2-2*y-1)",
    "1/(1/(x+1)-(x-1)/(x^2-1))",
    "dot(k(1),p(1))/(dot(p(1),p(1))/(x+1)-dot(p(1),p(1))*(x-1)/(x^2-1))",
    "f(1/0)",
    "x^(1/0)",
    "x^f(1/0)",
    "dot(k(1),p(1/0))",
    "f(1/((1+x)^2-1-2*x-x^2))",
    "dot(k(1),k(f(1/dot(k(1),p(1)))))",
    "k(1,exp(dot(k(1),p(1))))",
    "dot(k(1),p(exp(dot(k(1),p(1)))))",
    "dot(k(2),k(2))",
];

/// Admissible zeros of the same topologies: generic symbols and loop-free
/// functions are admissible denominators and spectators.
const ADMISSIBLE: [&str; 4] = [
    "x/(x+1)*dot(k(1),p(1))",
    "1/x",
    "dot(k(1),k(1))^2/(dot(p(1),p(1))-x)",
    "f(y)*dot(k(1),p(1))+1/(1-y)",
];

/// Finding 1: an identically singular or malformed numerator is never
/// published as zero, even when the topology by itself vanishes: public
/// pinched and vacuum graphs, ordinary, direct and strict closures (block
/// source here, single source in the child). The admissible zeros stay zero,
/// and on the unpinched bubble the direct and the ordinary entry agree.
#[test]
fn r4_f1_singular_numerators_are_never_a_topology_zero() {
    let engine = Vakint::new().unwrap();
    for numerator in SINGULAR {
        for graph in [PINCHED_P1L, TADPOLE] {
            let text = format!("{graph}*({numerator})");
            refused(&format!("public {text}"), evaluate_public(&engine, &text));
        }
    }
    for numerator in ADMISSIBLE {
        for graph in [PINCHED_P1L, TADPOLE] {
            let text = format!("{graph}*({numerator})");
            zero(&format!("public {text}"), evaluate_public(&engine, &text));
        }
    }
    // A non-finite vector argument is refused on the unpinched bubble too (at
    // b58c8c7a95 the public evaluation returned a value carrying `p(⧞)`).
    let text = "topo(P1L(p(1),1,1))*dot(k(1),p(1/0))";
    let error = refused(text, evaluate_public(&engine, text));
    assert!(error.contains("non-finite"), "{text}: {error}");
    f1_closures(&engine, true);
}

fn f1_closures(engine: &Vakint, blocks: bool) {
    let settings = closure_settings(false, None);
    for numerator in SINGULAR {
        let input = direct_input(PINCHED_CUT, numerator, 1);
        for (route, evaluate) in closure_routes() {
            if !blocks && route == "strict blocks" {
                continue;
            }
            refused(
                &format!("{route} {numerator}"),
                evaluate(engine, &settings, &input),
            );
        }
        assert!(
            lowered(engine, &settings, &input) != Ok(true),
            "lower_direct {numerator}: lowered to an empty closure"
        );
        let bubble = direct_input("topo(P1L(p(1),1,1))", numerator, 1);
        agree(
            &format!("bubble {numerator}"),
            ordinary(engine, &settings, &bubble),
            direct(engine, &settings, &bubble),
        );
    }
    for numerator in ADMISSIBLE {
        let input = direct_input(PINCHED_CUT, numerator, 1);
        for (route, evaluate) in closure_routes() {
            zero(
                &format!("{route} {numerator}"),
                evaluate(engine, &settings, &input),
            );
        }
    }
}

/// The strict boundary with a single source (no block reuse) on the
/// closure fixtures of findings 1, 2 and 4.
#[test]
fn r4_single_source_strict_boundary() {
    in_child(
        "child_single_source_strict_boundary",
        &[("VAKINT_P_BOUNDARY_BLOCKS", "off")],
    );
}

#[test]
#[ignore = "run by r4_single_source_strict_boundary"]
fn child_single_source_strict_boundary() {
    let engine = Vakint::new().unwrap();
    f1_closures(&engine, false);
    f2_closures(&engine);
    f4_closures(&engine);
}

// ---------------------------------------------------------------- finding 2

/// A two-loop massless sunset with a momentum-conserving routing (both heads
/// bound).
const SUNSET: &str =
    "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),k(2),0,1)*prop(3,edge(2,1),k(1)+k(2),0,1))";

/// Vacuum inputs the certificate refuses: a rationally zero homogeneous
/// base, a momentum the graph does not bind (in a reciprocal and in a
/// polynomial), malformed graph data (a momentum-dependent power, a foreign
/// vector in a line, a loop-dependent label, a non-integer power), and
/// homogeneous denominators that are no line square.
fn vacuum_refusals() -> Vec<(String, i64)> {
    let s = "dot(k(1),k(1))";
    vec![
        (format!("{TADPOLE}/({s}/(x+1)-{s}*(x-1)/(x^2-1))"), 1),
        (format!("{TADPOLE}/dot(k(1)-k(2),k(1)-k(2))"), 1),
        (format!("{TADPOLE}*dot(k(2),k(2))"), 1),
        (format!("topo(prop(1,edge(1,1),k(1),0,{s}))/{s}"), 1),
        (
            "topo(prop(1,edge(1,1),k(1)+q(2),0,1))/dot(k(1),k(1))".into(),
            1,
        ),
        (format!("{TADPOLE}/dot(k(exp(dot(k(1),k(1)))),k(1))"), 1),
        ("topo(prop(1,edge(1,1),k(1),0,1/2))".into(), 1),
        (format!("{TADPOLE}/({s}+dot(k(2),k(2)))"), 1),
        (format!("{SUNSET}/dot(k(1),k(2))^2"), 2),
        (format!("{SUNSET}/(x*{s}+dot(k(2),k(2)))"), 2),
        (format!("{SUNSET}/({s}+dot(k(2),k(2)))"), 2),
    ]
}

/// Vacuum zeros the certificate keeps: polynomials in bound momenta with
/// loop-free spectators, reciprocals of the graph's own line squares (dot and
/// index spellings, rational multiples, powers), a loop-free reciprocal.
fn vacuum_zeros() -> Vec<(String, i64)> {
    let s = "dot(k(1),k(1))";
    let t = "dot(p(1),p(1))";
    vec![
        (format!("{TADPOLE}/{s}"), 1),
        (format!("{TADPOLE}*x/(3*{s}^3)"), 1),
        (format!("{TADPOLE}/(k(1,mu)*k(1,mu))"), 1),
        (format!("{TADPOLE}*dot(k(1),p(1))^2/{s}^2"), 1),
        (format!("{TADPOLE}/(({t}+{s})^2-{s}^2-2*{t}*{s})"), 1),
        (format!("{TADPOLE}*(1/{s}+y)^2"), 1),
        (format!("{SUNSET}/{s}"), 2),
        (format!("{SUNSET}*dot(k(1),k(2))/dot(k(2),k(2))^2"), 2),
        (format!("{SUNSET}/dot(k(1)+k(2),k(1)+k(2))"), 2),
        (
            format!("{SUNSET}/(dot(k(1),k(1))+dot(k(2),k(2))+2*dot(k(1),k(2)))^2"),
            2,
        ),
        (
            format!("{SUNSET}*dot(k(1),p(1))*dot(k(2),p(1))/({s}*dot(k(2),k(2)))"),
            2,
        ),
    ]
}

/// Finding 2: a massless vacuum vanishes only for validated graph data (bound
/// loop momenta, integer labels and powers, momenta homogeneous in the loop
/// momenta) and a numerator whose loop-dependent denominators are line
/// squares of that graph. The one-loop unbound head is refused beside the
/// genuine two-loop sunset with both heads bound. General homogeneous
/// denominators (`1/dot(k(1),k(2))^2`, non-line quadrics) are refused: no
/// integration prescription for them is part of this feature.
#[test]
fn r4_f2_vacuum_zeros_need_validated_graphs_and_line_square_denominators() {
    let engine = Vakint::new().unwrap();
    for (text, _) in vacuum_refusals() {
        refused(&format!("public {text}"), evaluate_public(&engine, &text));
    }
    for (text, _) in vacuum_zeros() {
        zero(&format!("public {text}"), evaluate_public(&engine, &text));
    }
    f2_closures(&engine);
}

/// The closure entries of finding 2 on vacuum cuts (`topology * numerator`
/// split at its `topo`).
fn f2_closures(engine: &Vakint) {
    let settings = closure_settings(false, None);
    let split = |text: &str| -> (String, String) {
        // The end of the leading `topo(...)`.
        let mut depth = 0;
        let mut end = text.len();
        for (index, character) in text.char_indices() {
            match character {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        end = index + 1;
                        break;
                    }
                }
                _ => {}
            }
        }
        let (topology, rest) = text.split_at(end);
        let numerator = match rest.strip_prefix('*') {
            Some(numerator) => numerator.to_string(),
            None => match rest.strip_prefix('/') {
                Some(denominator) => format!("1/({denominator})"),
                None => "1".to_string(),
            },
        };
        (topology.to_string(), numerator)
    };
    for (text, loops) in vacuum_refusals() {
        let (topology, numerator) = split(&text);
        let input = direct_input(&topology, &numerator, loops);
        for (route, evaluate) in [
            ("ordinary", ordinary as Route),
            ("direct", direct),
            ("strict", strict),
        ] {
            refused(
                &format!("{route} {topology} {numerator}"),
                evaluate(engine, &settings, &input),
            );
        }
    }
    for (text, loops) in vacuum_zeros() {
        let (topology, numerator) = split(&text);
        let input = direct_input(&topology, &numerator, loops);
        for (route, evaluate) in [
            ("ordinary", ordinary as Route),
            ("direct", direct),
            ("strict", strict),
        ] {
            zero(
                &format!("{route} {topology} {numerator}"),
                evaluate(engine, &settings, &input),
            );
        }
    }
}

// ---------------------------------------------------------------- finding 3

/// The reviewer's bubble with two equal (or opposite) quadrics of powers
/// `a`, `b` on lines 1 and 2 and the line `k(1)-p(1)`.
fn equal_lines(a: i64, b: i64, opposite: bool) -> String {
    let second = if opposite {
        format!("prop(2,edge(3,2),-k(1),0,{b})")
    } else {
        format!("prop(2,edge(2,3),k(1),0,{b})")
    };
    format!("topo(prop(1,edge(1,2),k(1),0,{a})*{second}*prop(3,edge(3,1),k(1)-p(1),0,1))")
}

/// Finding 3: equal quadrics are one class: its aggregate initial power and
/// aggregate shift decide the lift, in both orders, for equal and opposite
/// momenta, aggregate powers zero and negative and reciprocal powers that
/// restore the line (or leave it pinched: zero). Public evaluation and the
/// ordinary and direct closures against the hand-shifted graph and the
/// bubble `P1L(p(1),A+n,1)`.
#[test]
fn r4_f3_equal_lines_with_cancelling_powers_keep_their_lift() {
    let engine = Vakint::new().unwrap();
    let settings = closure_settings(false, None);
    for opposite in [true, false] {
        for (a, b, n) in [
            (1, -1, 1),
            (-1, 1, 1),
            (0, 0, 1),
            (1, -2, 2),
            (-2, 1, 2),
            (2, -3, 2),
            (1, -1, 2),
            (-1, 0, 3),
        ] {
            let total = a + b + n;
            let text = format!("{}/dot(k(1),k(1))^{n}", equal_lines(a, b, opposite));
            let shifted = evaluate_public(&engine, &equal_lines(a + n, b, opposite)).unwrap();
            let bubble = evaluate_public(&engine, &format!("topo(P1L(p(1),{total},1))")).unwrap();
            let value = evaluate_public(&engine, &text)
                .unwrap_or_else(|error| panic!("public {text}: {error}"));
            assert_equal_nonzero(&value, &shifted, &format!("public {text}"));
            assert_equal_nonzero(&value, &bubble, &format!("public {text} (bubble)"));
            let input = direct_input(
                &equal_lines(a, b, opposite),
                &format!("x/dot(k(1),k(1))^{n}"),
                1,
            );
            let control = ordinary(
                &engine,
                &settings,
                &direct_input(&format!("topo(P1L(p(1),{total},1))"), "x", 1),
            )
            .unwrap();
            for (route, evaluate) in [("ordinary", ordinary as Route), ("direct", direct)] {
                let value = evaluate(&engine, &settings, &input)
                    .unwrap_or_else(|error| panic!("{route} {text}: {error}"));
                assert_equal_nonzero(&value, &control, &format!("{route} {text}"));
            }
        }
        // The class stays pinched after the reciprocal: an exact zero.
        let text = format!("{}/dot(k(1),k(1))", equal_lines(1, -2, opposite));
        zero(&format!("public {text}"), evaluate_public(&engine, &text));
    }
}

// ---------------------------------------------------------------- finding 4

/// The analytic line markers of finding 4 on the pinched P1L cut: the marker
/// on the pinched line, its explicit power spelling, the marker on the active
/// line; and (control) the marker on the full bubble.
fn analytic_inputs(settings: &VakintSettings) -> Vec<(&'static str, DirectClosureInput)> {
    let eps = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let mu = Atom::var(vk_symbol!(&settings.mu_r_sq_symbol));
    let q = parse("p(1)-k(1)");
    let explicit = (-function!(S.dot, &q, &q) / &mu).pow(-&eps);
    let with = |topology: &str, numerator: Atom| DirectClosureInput {
        topology: parse(topology),
        routing: identity_routing(1),
        numerator,
    };
    vec![
        (
            "pinched marker",
            with(PINCHED_CUT, parse("ep(p(1)-k(1),1)")),
        ),
        ("pinched explicit power", with(PINCHED_CUT, explicit)),
        (
            "pinched marker with a polynomial",
            with(PINCHED_CUT, parse("x*ep(p(1)-k(1),1)+dot(k(1),p(1))")),
        ),
        ("active marker", with(PINCHED_CUT, parse("ep(k(1),1)"))),
        (
            "bubble marker",
            with(
                "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),p(1)-k(1),0,1))",
                parse("ep(p(1)-k(1),1)"),
            ),
        ),
    ]
}

/// Finding 4: the supported analytic line marker (`ep(q,m)` and its explicit
/// power spelling) is recognised before the scalar-polynomial certificate and
/// evaluated by the raised-cut evaluator on every route: the direct batch and
/// the evaluated strict boundary (single and block sources) equal the
/// ordinary closure, the pinched marker and its explicit spelling are the
/// same nonzero value (the value `eac3a64920` gave the explicit spelling),
/// and the direct lowering declines instead of erring.
#[test]
fn r4_f4_an_analytic_line_marker_reaches_the_raised_cut_evaluator() {
    let engine = Vakint::new().unwrap();
    f4_closures(&engine);
    let settings = closure_settings(false, None);
    let inputs = analytic_inputs(&settings);
    let marker = ordinary(&engine, &settings, &inputs[0].1).unwrap();
    let explicit = ordinary(&engine, &settings, &inputs[1].1).unwrap();
    assert_equal_nonzero(&marker, &explicit, "marker = explicit power");
    let strict_blocks_value = strict_blocks(&engine, &settings, &inputs[0].1)
        .unwrap_or_else(|error| panic!("strict blocks: {error}"));
    let control = ordinary_blocks(&engine, &settings, &inputs[0].1).unwrap();
    assert_equal_nonzero(&strict_blocks_value, &control, "strict blocks marker");
}

fn f4_closures(engine: &Vakint) {
    let settings = closure_settings(false, None);
    for (what, input) in analytic_inputs(&settings) {
        let control = ordinary(engine, &settings, &input)
            .unwrap_or_else(|error| panic!("ordinary {what}: {error}"));
        for (route, evaluate) in [("direct", direct as Route), ("strict", strict)] {
            let value = evaluate(engine, &settings, &input)
                .unwrap_or_else(|error| panic!("{route} {what}: {error}"));
            assert!(
                is_exact_zero(&value - &control),
                "{route} {what}: {value} != {control}"
            );
        }
        if what != "active marker" {
            assert!(!control.expand().is_zero(), "{what}: a zero proves nothing");
        }
        assert!(
            lowered(engine, &settings, &input).is_ok(),
            "lower_direct {what}: an error instead of a decline"
        );
    }
}

// ---------------------------------------------------------------- finding 5

/// Finding 5: an extreme power on a line the reciprocal does not move is a
/// typed input error at the request boundary, never a panic: raw `P1L`
/// requests (reciprocal and polynomial numerators) through the folded and
/// unfolded reductions, and the public graph.
#[test]
fn r4_f5_extreme_powers_on_an_untouched_line_are_input_errors() {
    let engine = Vakint::new().unwrap();
    let settings = settings();
    let family = P_FAMILIES.iter().find(|f| f.name == "P1L").unwrap();
    for powers in [
        vec![1, i64::MIN],
        vec![1, i64::MAX],
        vec![i64::MAX, 1],
        vec![1, i64::MIN + 1],
    ] {
        for numerator in ["1/dot(k(1),k(1))", "1", "dot(k(1),p(1))"] {
            let numerator = parse(numerator);
            let request = PropagatorRequest {
                family,
                powers: &powers,
                canonical_numerator: numerator.as_view(),
                external: parse("p(1)"),
            };
            for unfolded in [false, true] {
                let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    if unfolded {
                        reduce_requests_unfolded(
                            &engine,
                            &settings,
                            &[request.clone()],
                            None,
                            false,
                        )
                    } else {
                        reduce_requests(&engine, &settings, &[request.clone()], None)
                    }
                }));
                let what = format!("{powers:?} {numerator} unfolded={unfolded}");
                match outcome {
                    Ok(Err(error)) => {
                        let error = error.to_string();
                        assert!(error.contains("range"), "{what}: {error}");
                    }
                    Ok(Ok(_)) => panic!("{what}: reduced"),
                    Err(_) => panic!("{what}: panicked"),
                }
            }
        }
    }
    for text in [
        "topo(P1L(p(1),9223372036854775807,1))/dot(k(1)-p(1),k(1)-p(1))",
        "topo(P1L(p(1),1,-9223372036854775807))/dot(k(1),k(1))",
        "topo(P1L(p(1),9223372036854775807,1))",
    ] {
        let error = refused(text, evaluate_public(&engine, text));
        assert!(error.contains("range"), "{text}: {error}");
    }
}

// ---------------------------------------------------------------- finding 6

/// Finding 6: a reciprocal of a momentum that is no line of the user's graph
/// has no guaranteed support. On the three-line sunset `k(1), k(2),
/// k(1)+k(2)+p(1)` the reciprocals of `(k(1)+p(1))²` and of its `k(1)<->k(2)`
/// counterpart `(k(2)+p(1))²` are each either refused by name or equal to the
/// explicit completion; declared at power 0 (the documented way to request a
/// guaranteed match) both evaluate to it.
#[test]
fn r4_f6_a_completion_only_match_has_no_guaranteed_support() {
    let engine = Vakint::new().unwrap();
    let sunset = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),k(2),0,1)*prop(5,edge(2,1),k(1)+k(2)+p(1),0,1))";
    let control = evaluate_public(&engine, "topo(P2L(p(1),1,1,0,1,1))").unwrap();
    for line in ["k(1)+p(1)", "k(2)+p(1)"] {
        let text = format!("{sunset}/dot({line},{line})");
        match evaluate_public(&engine, &text) {
            Ok(value) => assert_equal_nonzero(&value, &control, &text),
            Err(error) => assert!(
                error.contains("reciprocal numerator factor"),
                "{text}: {error}"
            ),
        }
    }
    // Declared at power 0: the P2L family and its k(1) <-> k(2) relabelling.
    let declared = evaluate_public(
        &engine,
        "topo(P2L(p(1),1,1,0,0,1))/dot(k(1)+p(1),k(1)+p(1))",
    )
    .unwrap();
    assert_equal_nonzero(&declared, &control, "P2L declared");
    let relabelled = |power: i64| {
        format!(
            "topo(prop(1,edge(2,4),k(2),0,1)*prop(2,edge(3,4),k(1),0,1)*prop(3,edge(4,1),k(1)+k(2),0,0)\
             *prop(4,edge(3,2),k(2)+p(1),0,{power})*prop(5,edge(1,3),k(1)+k(2)+p(1),0,1))"
        )
    };
    let declared = evaluate_public(
        &engine,
        &format!("{}/dot(k(2)+p(1),k(2)+p(1))", relabelled(0)),
    )
    .unwrap();
    assert_equal_nonzero(&declared, &control, "relabelled declared");
    let explicit = evaluate_public(&engine, &relabelled(1)).unwrap();
    assert_equal_nonzero(&explicit, &control, "relabelled explicit");
}
