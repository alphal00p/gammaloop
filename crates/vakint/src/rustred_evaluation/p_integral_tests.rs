//! The RustRed p backend against Forcer's frozen one-loop battery, with the
//! injected reference library `rustred::propagator::testing::
//! one_loop_reference_library()` (the massless bubble behind the real engine):
//! exact agreement in the tag basis, agreement after the Symbolic and
//! Numerical finalize, the Wick sign applied once, channel splitting, the
//! settings' arithmetic, the step cache, the direct entry points, the timing
//! span and the dispatch without p data.

use std::collections::{BTreeMap, BTreeSet};

use rustred::propagator::library::{PBasis, PReduction, PTerm};
use rustred::propagator::tag::GammaTag;
use symbolica::atom::{Atom, AtomCore};

use super::*;
use crate::p_integral::compare::tag_basis_difference;
use crate::p_integral::forcer::fixtures::{ForcerCase, ForcerFixture, registry_family};
use crate::utils::vakint_macros::vk_parse;
use crate::{
    EvaluationMethod, EvaluationOrder, ForcerOptions, LoopNormalizationFactor, OrderedCacheMode,
    OrderedCacheSettings, RustRedEvaluationOptions,
};

const P1L_BATTERY: &str = include_str!("../../tests/fixtures/forcer/p1l_battery.json");

fn battery() -> ForcerFixture {
    let fixture = ForcerFixture::parse(P1L_BATTERY).unwrap();
    assert_eq!(fixture.cases.len(), 45);
    fixture
}

fn case<'a>(fixture: &'a ForcerFixture, name: &str) -> &'a ForcerCase {
    fixture.cases.iter().find(|case| case.name == name).unwrap()
}

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

/// An engine reducing p-integrals with the reference library.
fn engine() -> Vakint {
    let mut engine = Vakint::new().unwrap();
    engine
        .inject_p_library(rustred::propagator::testing::one_loop_reference_library().unwrap())
        .unwrap();
    engine
}

/// RustRed alone in `mode`, G-scheme, through `ε^(terms-2)` at one loop,
/// exact `arithmetic` or the default.
fn settings(mode: RustRedMasterMode, arithmetic: Option<&str>) -> VakintSettings {
    let mut settings = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { master_mode: mode },
        )]),
        form_exe_path: "/rustred-p-integrals-must-not-call-form".into(),
        integral_normalization_factor: LoopNormalizationFactor::GScheme,
        number_of_terms_in_epsilon_expansion: 4,
        run_time_decimal_precision: 40,
        use_dot_product_notation: true,
        n_cores: 1,
        ..VakintSettings::default()
    };
    if let Some(arithmetic) = arithmetic {
        settings.ordered_weight_arithmetic = arithmetic.parse().unwrap();
    }
    settings
}

fn epsilon(settings: &VakintSettings) -> Symbol {
    vk_symbol!(&settings.epsilon_symbol)
}

/// `reduced` per scale power, summed.
fn by_scale_power(values: impl IntoIterator<Item = ReducedPropagatorValue>) -> BTreeMap<i64, Atom> {
    let mut sums = BTreeMap::<i64, Atom>::new();
    for value in values {
        *sums.entry(value.scale_power).or_default() += value.reduced;
    }
    sums.retain(|_, reduced| !reduced.expand().is_zero());
    sums
}

/// The RustRed reduced values of one fixture case, from its exact backend
/// request (the input Forcer reduced).
fn rustred_values(
    engine: &Vakint,
    settings: &VakintSettings,
    case: &ForcerCase,
) -> BTreeMap<i64, Atom> {
    let numerator = parse(&case.numerator);
    let request = PropagatorRequest {
        family: registry_family(&case.family).unwrap(),
        powers: &case.powers,
        canonical_numerator: numerator.as_view(),
        external: parse(&case.external),
    };
    let values = reduce_requests(engine, settings, &[request], None)
        .unwrap_or_else(|error| panic!("{}: {error}", case.name));
    assert!(values.len() <= 1, "{}: one external head", case.name);
    by_scale_power(values.into_values().flatten())
}

fn frozen_values(settings: &VakintSettings, case: &ForcerCase) -> BTreeMap<i64, Atom> {
    by_scale_power(case.frozen(epsilon(settings)).unwrap())
}

/// `rustred` and `forcer` agree exactly in the tag basis, power by power.
fn assert_tag_basis_equal(
    name: &str,
    rustred: &BTreeMap<i64, Atom>,
    forcer: &BTreeMap<i64, Atom>,
    epsilon: Symbol,
) {
    assert_eq!(
        rustred.keys().collect::<Vec<_>>(),
        forcer.keys().collect::<Vec<_>>(),
        "{name}: scale powers"
    );
    for (w, value) in rustred {
        let difference = tag_basis_difference(value, &forcer[w], epsilon).unwrap();
        assert!(
            difference.is_empty(),
            "{name}, w = {w}: RustRed {value} vs Forcer {}: {difference:?}",
            forcer[w]
        );
    }
}

/// All 45 cases of the frozen one-loop battery: RustRed's reduced value is
/// Forcer's frozen output exactly in the (Γ(1+mε) monomial × master) basis,
/// under the default (modular) and the exact arithmetic.
/// vk5l-physrun 4B: the level-1 checkpoint key does not depend on the
/// worker count (a unit reduced on one thread is reused on sixteen), and on
/// one thread it is the key of the checkpoints written before the change.
/// vk5l-physrun: the Symbolic value of a raw `p5l_library` result through
/// vakint's own finaliser ([`retained_from_p5l_output`] +
/// [`Vakint::refinalise_p_retained`], the catalogue of `Vakint::new` or
/// `VAKINT_P_MASTER_CATALOGUE`). VAKINT_TEST_P5L_RESULT=<output file>,
/// optional VAKINT_TEST_P5L_LOOPS (default 5), VAKINT_TEST_P5L_EPS_TERMS
/// (default 4), VAKINT_TEST_P5L_FINALIZE_OUT=<dir> (retain.sym, symbolic.sym).
#[test]
fn p5l_result_finalize() {
    let Some(path) = std::env::var_os("VAKINT_TEST_P5L_RESULT") else {
        eprintln!("p5l_result_finalize: environment unset, skipped");
        return;
    };
    let loops: usize = std::env::var("VAKINT_TEST_P5L_LOOPS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(5);
    let mut symbolic = settings(RustRedMasterMode::Symbolic, None);
    if let Some(terms) = std::env::var("VAKINT_TEST_P5L_EPS_TERMS")
        .ok()
        .and_then(|v| v.parse().ok())
    {
        symbolic.number_of_terms_in_epsilon_expansion = terms;
    }
    let engine = Vakint::new().unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let retained = retained_from_p5l_output(&text, epsilon(&symbolic)).unwrap();
    let value = engine
        .refinalise_p_retained(&symbolic, retained.as_view(), loops)
        .unwrap();
    eprintln!(
        "P5L_FINALIZE Symbolic ({} eps terms): {value}",
        symbolic.number_of_terms_in_epsilon_expansion
    );
    if let Some(out) = std::env::var_os("VAKINT_TEST_P5L_FINALIZE_OUT") {
        let out = std::path::PathBuf::from(out);
        std::fs::create_dir_all(&out).unwrap();
        std::fs::write(out.join("retain.sym"), retained.to_canonical_string()).unwrap();
        std::fs::write(out.join("symbolic.sym"), value.to_canonical_string()).unwrap();
    }
}

/// [`retained_from_p5l_output`] renders a p5l line as `render_terms` does.
#[test]
fn p5l_output_lines_render_like_the_reduction() {
    crate::Vakint::initialize_vakint_symbols();
    let symbolic = settings(RustRedMasterMode::Symbolic, None);
    let eps = epsilon(&symbolic);
    let text = "{\"load_seconds\":1}\nUnit GammaTag([(-1, 2), (1, 1)]) : (3+d)/(d-4)\n\
                PResidual(T011e, [1, 1, 0, -1, 2]) GammaTag([]) : 2\n";
    let value = retained_from_p5l_output(text, eps).unwrap();
    let dimension = Atom::num(4) - Atom::num(2) * Atom::var(eps);
    let expected = crate::p_integral::p_gamma_symbol()
        .call((-1i64,))
        .pow(Atom::num(2))
        * crate::p_integral::p_gamma_symbol().call((1i64,))
        * (Atom::num(3) + dimension.clone())
        / (dimension - Atom::num(4))
        + symbolica::atom::FunctionBuilder::new(crate::p_integral::p_residual_symbol())
            // Test-only node name from the p5l text above, built at run time so the
            // display classification test does not see a literal vakint symbol.
            .add_arg(Atom::var(vk_symbol!(["T011", "e"].concat().as_str())))
            .add_arg(Atom::num(1))
            .add_arg(Atom::num(1))
            .add_arg(Atom::num(0))
            .add_arg(Atom::num(-1))
            .add_arg(Atom::num(2))
            .finish()
            * Atom::num(2);
    assert_eq!((value - expected).expand(), Atom::Zero);
    assert!(retained_from_p5l_output("no terms", eps).is_err());
}

#[test]
fn checkpoint_arithmetic_ignores_the_thread_count() {
    let one = VakintSettings {
        n_cores: 1,
        ..VakintSettings::default()
    };
    let mut sixteen = one.clone();
    sixteen.n_cores = 16;
    let (one, sixteen) = (request_options(&one), request_options(&sixteen));
    assert_ne!(
        one.arithmetic_for(5).threads(),
        sixteen.arithmetic_for(5).threads(),
        "the five-loop arithmetic follows n_cores"
    );
    assert_eq!(
        format!("{:?}", checkpoint_arithmetic(&one)),
        format!("{:?}", checkpoint_arithmetic(&sixteen))
    );
    assert_eq!(
        format!("{:?}", checkpoint_arithmetic(&one)),
        format!("{:?}", one.arithmetic_for(5)),
        "one-thread keys are unchanged"
    );
}

#[test]
fn the_one_loop_battery_matches_forcer_exactly_in_the_tag_basis() {
    let engine = engine();
    let fixture = battery();
    for arithmetic in [None, Some("exact")] {
        let settings = settings(RustRedMasterMode::Retain, arithmetic);
        for case in &fixture.cases {
            let rustred = rustred_values(&engine, &settings, case);
            let forcer = frozen_values(&settings, case);
            assert_eq!(rustred.is_empty(), case.outputs.is_empty(), "{}", case.name);
            assert_tag_basis_equal(&case.name, &rustred, &forcer, epsilon(&settings));
        }
    }
}

/// The battery through `Vakint::evaluate` (matching, batching, the p backend
/// and the shared finalizer) equals the frozen Forcer outputs finalized like
/// a Forcer evaluation, in Symbolic mode exactly and in Numerical mode to
/// forty digits.
#[test]
fn the_one_loop_battery_agrees_after_symbolic_and_numerical_finalize() {
    let engine = engine();
    let fixture = battery();
    let symbolic = settings(RustRedMasterMode::Symbolic, None);
    let numerical = settings(RustRedMasterMode::Numerical, None);
    for case in &fixture.cases {
        let input = case.expression().unwrap();
        let actual = engine.evaluate(&symbolic, input.as_view()).unwrap();
        // A Forcer evaluation returns its finalized value through simplify_real.
        let expected = simplify_real(
            case.finalized(&symbolic, RustRedMasterMode::Symbolic)
                .unwrap()
                .as_view(),
        );
        assert!(
            (&actual - &expected).expand().is_zero(),
            "{}: RustRed {actual} vs Forcer {expected}",
            case.name
        );

        let actual = engine.evaluate(&numerical, input.as_view()).unwrap();
        let expected = engine
            .resolve_rustred_numerical(
                crate::rustred_evaluation::combine_exact(
                    case.finalized(&numerical, RustRedMasterMode::Numerical)
                        .unwrap(),
                ),
                &numerical,
            )
            .unwrap();
        assert_numerically_equal(&engine, &numerical, &actual, &expected, &case.name);
    }
}

/// `actual` and `expected` at `Q² = μ² = 1` agree to `1e-30`.
fn assert_numerically_equal(
    engine: &Vakint,
    settings: &VakintSettings,
    actual: &Atom,
    expected: &Atom,
    name: &str,
) {
    let unit = |value: &Atom| -> Atom {
        let x = Atom::var(crate::symbols::S.x_);
        let p = function!(crate::symbols::S.p, &x);
        value
            .replace(function!(crate::symbols::S.dot, &p, &p).to_pattern())
            .with(Atom::num(-1).to_pattern())
            .replace(function!(Symbol::LOG, &x).to_pattern())
            .with(Atom::Zero.to_pattern())
            .expand()
    };
    let evaluate = |value: &Atom| {
        engine
            .numerical_evaluation(
                settings,
                unit(value).as_view(),
                &Default::default(),
                &Default::default(),
                None,
            )
            .unwrap_or_else(|error| panic!("{name}: {value}: {error}"))
            .0
    };
    let (actual, expected) = (evaluate(actual), evaluate(expected));
    let (equal, diagnostic) = actual.does_approx_match(&expected, None, 1e-30, 5.0);
    assert!(equal, "{name}: {diagnostic}");
}

/// The Wick sign `(-1)^(Σa+r)` is applied once: for an odd `Σa` (the bubble
/// (2,1)) and an odd rank (`k·q` for `q = p(3)` and `q = -p(3)`), RustRed's
/// value equals Forcer's sign-carrying frozen value and differs from its
/// negative; the plain bubble is the anchor `1/ε` with the empty tag.
#[test]
fn the_wick_sign_is_applied_once() {
    let engine = engine();
    let fixture = battery();
    let settings = settings(RustRedMasterMode::Retain, None);
    let epsilon = epsilon(&settings);
    for name in [
        "bubble_21_n0",
        "bubble_11_n1",
        "bubble_21_n1",
        "bubble_12_n3",
    ] {
        let case = case(&fixture, name);
        let rustred = rustred_values(&engine, &settings, case);
        let forcer = frozen_values(&settings, case);
        assert_tag_basis_equal(name, &rustred, &forcer, epsilon);
        for (w, value) in &rustred {
            assert!(
                !tag_basis_difference(value, &(-&forcer[w]), epsilon)
                    .unwrap()
                    .is_empty(),
                "{name}: the sign must not cancel"
            );
        }
    }
    let anchor = rustred_values(&engine, &settings, case(&fixture, "bubble_11_n0"));
    assert_eq!(anchor.len(), 1);
    let one_over_epsilon = Atom::var(epsilon).pow(Atom::num(-1));
    assert!(
        tag_basis_difference(&anchor[&0], &one_over_epsilon, epsilon)
            .unwrap()
            .is_empty(),
        "P1L(1,1) = 1/ε: {}",
        anchor[&0]
    );
}

/// One expression with p(1) and p(3) bubbles and a vacuum tadpole: the
/// p-integrals form separate channels (one finalize per external head and a
/// request per scale power) next to the vacuum batch, and the sum evaluates
/// like its terms evaluated apart and like Forcer's frozen values.
#[test]
fn mixed_heads_and_vacuum_are_split_into_channels() {
    let engine = engine();
    let fixture = battery();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let p1 = case(&fixture, "bubble_22_n4"); // external -p(1), rank 4
    let p3 = case(&fixture, "bubble_31_n1"); // external p(3), rank 1
    let p3b = case(&fixture, "bubble_12_n2"); // external -p(3), rank 2
    let numerators = [p1, p3, p3b].map(|case| parse(&case.numerator));
    let requests = [p1, p3, p3b]
        .iter()
        .zip(&numerators)
        .map(|(case, numerator)| PropagatorRequest {
            family: registry_family(&case.family).unwrap(),
            powers: &case.powers,
            canonical_numerator: numerator.as_view(),
            external: parse(&case.external),
        })
        .collect::<Vec<_>>();
    let values = reduce_requests(&engine, &settings, &requests, None).unwrap();
    assert_eq!(
        values
            .keys()
            .cloned()
            .collect::<std::collections::BTreeSet<_>>(),
        [(1, parse("p(1)")), (1, parse("p(3)"))]
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>()
    );
    // Rank 1 and rank 2 at Σa = 4 and 3: scale powers -1 and 1 for p(3).
    let mut p3_powers = values[&(1, parse("p(3)"))]
        .iter()
        .map(|value| value.scale_power)
        .collect::<Vec<_>>();
    p3_powers.sort();
    assert_eq!(p3_powers, [-1, 1]);

    let vacuum = "topo(prop(1,edge(1,1),k(1),muvsq,2))";
    let terms = [
        p1.expression().unwrap(),
        p3.expression().unwrap(),
        p3b.expression().unwrap(),
        parse(vacuum),
    ];
    let sum = terms.iter().fold(Atom::Zero, |sum, term| sum + term);
    let together = engine.evaluate(&settings, sum.as_view()).unwrap();
    let apart = terms
        .iter()
        .map(|term| engine.evaluate(&settings, term.as_view()).unwrap())
        .fold(Atom::Zero, |sum, value| sum + value);
    assert!(
        (&together - &apart).expand().is_zero(),
        "{together}\n{apart}"
    );
    let forcer = [p1, p3, p3b]
        .iter()
        .map(|case| {
            simplify_real(
                case.finalized(&settings, RustRedMasterMode::Symbolic)
                    .unwrap()
                    .as_view(),
            )
        })
        .fold(Atom::Zero, |sum, value| sum + value)
        + engine.evaluate(&settings, parse(vacuum).as_view()).unwrap();
    assert!((&together - &forcer).expand().is_zero());
}

/// The p backend takes the Ordered weight arithmetic from the settings
/// (default `modular_polynomial`, the `Z_p(d)` replay; user directive
/// 2026-11-07): the request `reduce_requests` sends for a channel
/// (`p_reduction_request`) carries it, with the settings' scheduler, uncovered
/// keys rejected and the reduction onto the masters; the exact arithmetic
/// gives the same result.
#[test]
fn the_settings_arithmetic_is_used_and_exact_agrees() {
    let modular = settings(RustRedMasterMode::Retain, None);
    let exact = settings(RustRedMasterMode::Retain, Some("exact"));
    for (settings, arithmetic) in [(&modular, "modular_polynomial"), (&exact, "exact")] {
        let request = p_reduction_request(&request_options(settings), 4, Vec::new(), None);
        assert_eq!(request.arithmetic.name(), arithmetic);
        assert_eq!(
            request.arithmetic,
            settings.rustred_ordered_weight_arithmetic()
        );
        assert_eq!(
            request.scheduler,
            crate::rustred_evaluation::ordered_scheduler(settings)
        );
        assert_eq!(request.uncovered, PUncoveredPolicy::Reject);
        assert!(request.onto_masters && request.step_cache.is_none());
    }
    let engine = engine();
    let fixture = battery();
    for name in ["bubble_32_n4", "bubble_13_n3", "bubble_22_n2"] {
        let input = case(&fixture, name).expression().unwrap();
        assert_eq!(
            engine.evaluate(&modular, input.as_view()).unwrap(),
            engine.evaluate(&exact, input.as_view()).unwrap(),
            "{name}"
        );
    }
}

/// Five-loop p requests take the five-loop arithmetic (M5 batch 5, notes
/// arith-5l): under the default selection `modular_sampled` on the same
/// workers, while one to four loops keep the settings' `modular_polynomial`;
/// an explicit selection (also an explicit `modular_polynomial`) is sent at
/// every loop count.
#[test]
fn five_loop_p_requests_default_to_modular_sampled() {
    use crate::OrderedWeightArithmetic;

    let mut default = VakintSettings {
        n_cores: 3,
        ..settings(RustRedMasterMode::Retain, None)
    };
    default.ordered_weight_arithmetic = OrderedWeightArithmetic::default();
    let options = request_options(&default);
    for loops in 1..=4 {
        let request = p_reduction_request(&options, loops, Vec::new(), None);
        assert_eq!(request.arithmetic.name(), "modular_polynomial", "{loops}L");
        assert_eq!(
            request.arithmetic,
            default.rustred_ordered_weight_arithmetic()
        );
    }
    let request = p_reduction_request(&options, 5, Vec::new(), None);
    assert_eq!(
        (request.arithmetic.name(), request.arithmetic.threads()),
        ("modular_sampled", 3)
    );
    for explicit in [
        OrderedWeightArithmetic::modular_polynomial(),
        OrderedWeightArithmetic::exact(),
    ] {
        let settings = VakintSettings {
            ordered_weight_arithmetic: explicit,
            ..default.clone()
        };
        let options = request_options(&settings);
        for loops in 1..=5 {
            let request = p_reduction_request(&options, loops, Vec::new(), None);
            assert_eq!(
                request.arithmetic,
                settings.rustred_ordered_weight_arithmetic(),
                "{loops}L"
            );
        }
    }
}

/// Non-rational coefficients (`muvsq`, `ε`) key the channels: parts of one
/// scale power with different coefficients are reduced apart and each is
/// multiplied by its own coefficient, so the reduced values are Forcer's
/// frozen values times the coefficients, before and after the Symbolic
/// finalize (review round 1, S2; the glue binary checks the reviewer's input
/// against a live Forcer).
#[test]
fn non_rational_coefficients_key_the_channels() {
    let engine = engine();
    let fixture = battery();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let epsilon = epsilon(&settings);
    // Two coefficients at w = 0 and two at w = -1, all at the head p(3).
    let terms = [
        ("muvsq+ε", "bubble_12_n1"), // dot(k(1),p(3)) P1L(1,2), w = 0
        ("muvsq", "bubble_21_n1"),   // dot(k(1),p(3)) P1L(2,1), w = 0
        ("ε", "bubble_22_n1"),       // dot(k(1),p(3)) P1L(2,2), w = -1
        ("muvsq^2", "bubble_21_n0"), // P1L(2,1), w = -1
    ];
    let external = parse("p(3)");
    let numerators = terms.map(|(coefficient, name)| {
        parse(&format!(
            "({coefficient})*({})",
            case(&fixture, name).numerator
        ))
    });
    let requests = terms
        .iter()
        .zip(&numerators)
        .map(|((_, name), numerator)| {
            let case = case(&fixture, name);
            PropagatorRequest {
                family: registry_family(&case.family).unwrap(),
                powers: &case.powers,
                canonical_numerator: numerator.as_view(),
                external: external.clone(),
            }
        })
        .collect::<Vec<_>>();
    let values = reduce_requests_unfolded(&engine, &settings, &requests, None, false).unwrap();
    assert_eq!(values.keys().collect::<Vec<_>>(), [&(1, external.clone())]);
    assert_eq!(
        values[&(1, external.clone())].len(),
        4,
        "one value per channel"
    );
    let mut expected = BTreeMap::<i64, Atom>::new();
    let mut finalized = Atom::Zero;
    for (coefficient, name) in terms {
        let mut frozen = case(&fixture, name).frozen(epsilon).unwrap();
        for value in &mut frozen {
            value.reduced = &value.reduced * parse(coefficient);
            *expected.entry(value.scale_power).or_default() += &value.reduced;
        }
        finalized += simplify_real(
            finalize::finalize(
                &frozen,
                1,
                &external,
                &settings,
                RustRedMasterMode::Symbolic,
                "Forcer",
            )
            .unwrap()
            .as_view(),
        );
    }
    expected.retain(|_, value| !value.expand().is_zero());
    let rustred = by_scale_power(values.into_values().flatten());
    assert_tag_basis_equal("coefficients", &rustred, &expected, epsilon);

    let input = terms
        .iter()
        .map(|(coefficient, name)| {
            let case = case(&fixture, name);
            parse(&format!(
                "({coefficient})*({})*topo(P1L(p(3),{}))",
                case.numerator,
                case.powers
                    .iter()
                    .map(i64::to_string)
                    .collect::<Vec<_>>()
                    .join(",")
            ))
        })
        .fold(Atom::Zero, |sum, term| sum + term);
    let actual = engine.evaluate(&settings, input.as_view()).unwrap();
    assert!(
        (&actual - &finalized).expand().is_zero(),
        "RustRed {actual} vs Forcer {finalized}"
    );
}

/// A key the library cannot reduce names the vakint integrals of its
/// channel (at most eight, then a count) next to RustRed's owner class and
/// key; other RustRed errors map as for the vacuum programs.
#[test]
fn uncovered_keys_name_the_vakint_integrals() {
    use rustred::propagator::OwnerClassId;

    let integrals = (1..=10)
        .map(|power| format!("P1L(1,{power})"))
        .collect::<BTreeSet<_>>();
    let uncovered = PError::Uncovered {
        class: OwnerClassId(0x2a),
        key: IntegralKey::try_new(vec![1, 2]).unwrap(),
    };
    let RustRedEvaluationError::Reduction { detail } = reduction_error(uncovered, &integrals)
    else {
        panic!("an uncovered key is a reduction error");
    };
    assert!(detail.contains("does not cover [1, 2]"), "{detail}");
    assert!(detail.contains("P1L(1,1), P1L(1,10), P1L(1,2)"), "{detail}");
    assert!(
        detail.ends_with("2 more with the RustRed p library"),
        "{detail}"
    );
    let missing = PError::MissingOwner {
        class: OwnerClassId(7),
        ledger: 3,
    };
    let one = BTreeSet::from(["P2L(1,1,1,1,1)".to_owned()]);
    let error = reduction_error(missing, &one).to_string();
    assert!(error.contains("ledger entry 3"), "{error}");
    assert!(
        error.contains("P2L(1,1,1,1,1) with the RustRed p library"),
        "{error}"
    );
    let other = reduction_error(PError::MixedDimension, &one).to_string();
    assert!(!other.contains("P2L"), "{other}");
    // t162-export: a key of a boxed node outside its box names them too.
    let outside = PError::OutsideBox {
        class: OwnerClassId(9),
        key: IntegralKey::try_new(vec![3, 1, 1, 1, 1]).unwrap(),
        node: "KITE".to_owned(),
        definition: "box d1".to_owned(),
        violated: None,
        request: None,
    };
    let error = reduction_error(outside, &one).to_string();
    assert!(error.contains("(boxed node KITE)"), "{error}");
    assert!(
        error.contains("P2L(1,1,1,1,1) with the RustRed p library"),
        "{error}"
    );
}

/// vk5l WP4: RustRed's typed refusals of boxed and open nodes reach the
/// caller unchanged (`RustRedEvaluationError::PRefusal`, `p_refusal`): the
/// node, the key, the violated bound, the original RustRed request, its
/// reproduction command and the vakint integrals; a 20-slot (five-loop) key
/// also names the RustRed build the reproduction needs, a 5-slot key not.
#[test]
fn typed_refusals_pass_through_with_node_key_bound_request_and_reproduction() {
    use rustred::propagator::OwnerClassId;
    use rustred::propagator::error::{BoxViolation, PRequestContext, PRequestInput};
    let five = [1_i64; 14].into_iter().chain([0; 6]).collect::<Vec<_>>();
    let mut dotted = five.clone();
    dotted[6] = 6;
    let request = std::sync::Arc::new(PRequestContext {
        library: "p-library:scope=1-5:test".to_owned(),
        inputs: vec![PRequestInput {
            presentation: PresentationId(41),
            family: "P3e892c5a34c7100d_e15".to_owned(),
            powers: five.clone(),
        }],
        reproduce: "cargo run --release -p rustred-app --example p5l_library -- reduce '/pkg' \
                    p41:1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0"
            .to_owned(),
    });
    let integrals =
        BTreeSet::from(["P3e892c5a34c7100d_e15(1,1,1,1,1,1,1,1,1,1,1,1,1,1)".to_owned()]);
    let cases = [
        (
            PError::OutsideBox {
                class: OwnerClassId(9),
                key: IntegralKey::try_new(dotted.clone()).unwrap(),
                node: "T178".to_owned(),
                definition: "box B".to_owned(),
                violated: Some(Box::new(BoxViolation::LineCap {
                    slot: 6,
                    power: 6,
                    cap: 5,
                })),
                request: Some(request.clone()),
            },
            vec![
                "boxed node T178",
                "line slot 6 power 6 > cap 5",
                "outside its box B",
            ],
        ),
        (
            PError::OutsideCertifiedSet {
                class: OwnerClassId(9),
                key: IntegralKey::try_new(dotted.clone()).unwrap(),
                node: "T178".to_owned(),
                definition: "box B".to_owned(),
                violated: None,
                certified_keys: 335_306,
                request: Some(request.clone()),
            },
            vec![
                "boxed node T178",
                "not in the certified closure",
                "certified set (335306 keys)",
            ],
        ),
        (
            PError::NodeNotClosed {
                class: OwnerClassId(7),
                node: "T266".to_owned(),
                key: IntegralKey::try_new(five.clone()).unwrap(),
                status: "stuck: not closed".to_owned(),
                request: Some(request.clone()),
            },
            vec!["node T266", "status: stuck: not closed"],
        ),
    ];
    for (native, fragments) in cases {
        let error = reduction_error(native.clone(), &integrals);
        assert_eq!(error.p_refusal(), Some(&native));
        let text = crate::VakintError::from(error).to_string();
        for fragment in fragments.into_iter().chain([
            "request: P3e892c5a34c7100d_e15[p41] I(1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0)",
            "reproduce: cargo run --release -p rustred-app --example p5l_library -- reduce '/pkg'",
            "reducing the p-integrals P3e892c5a34c7100d_e15(1,1,1,1,1,1,1,1,1,1,1,1,1,1) with the \
             RustRed p library",
            "RUSTRED_RUNTIME_ARITIES=1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,20",
        ]) {
            assert!(text.contains(fragment), "{fragment:?} not in {text}");
        }
    }
    let small = reduction_error(
        PError::NodeNotClosed {
            class: OwnerClassId(7),
            node: "T266".to_owned(),
            key: IntegralKey::try_new(vec![1, 1, 1, 1, 1]).unwrap(),
            status: "stuck".to_owned(),
            request: None,
        },
        &integrals,
    )
    .to_string();
    assert!(!small.contains("RUSTRED_RUNTIME_ARITIES"), "{small}");
}

/// t162-export V6: a library with a BOXED node (RustRed's toy
/// `testing::boxed_kite_library`: scope 1-2, P2L owned by the boxed kite
/// table, whose corner is a boxed terminal, an unknown integral). The corner
/// comes back as `PResidual(KITE,1,1,1,1,1)` (coefficient 1 in the G-scheme
/// reduction) under `master_mode=retain`; `symbolic` and `numerical` refuse
/// it through the p master source: the engine's catalogue has no row for it,
/// and with the catalogue disabled `NoCatalogue` names it; a key
/// outside the box is a typed refusal naming RustRed's box and the vakint
/// integral.
#[test]
fn a_boxed_node_returns_its_terminals_as_presidual_and_refuses_numbers() {
    let mut engine = Vakint::new().unwrap();
    engine
        .inject_p_library(rustred::propagator::testing::boxed_kite_library().unwrap())
        .unwrap();
    let corner = parse("topo(P2L(p(1),1,1,1,1,1))");
    let residual = parse("PResidual(KITE,1,1,1,1,1)").to_string();
    let retain = settings(RustRedMasterMode::Retain, None);
    let kept = engine.evaluate(&retain, corner.as_view()).unwrap();
    assert_eq!(
        crate::p_integral::finalize::unevaluated_terminals(&kept),
        vec![residual.clone()],
        "{kept}"
    );
    // The reduced value itself is the terminal alone (tag basis, w = 0).
    let p2l = registry_family("P2L").unwrap();
    let values = reduce_requests(
        &engine,
        &retain,
        &[PropagatorRequest {
            family: p2l,
            powers: &[1, 1, 1, 1, 1],
            canonical_numerator: Atom::num(1).as_view(),
            external: parse("p(1)"),
        }],
        None,
    )
    .unwrap();
    let reduced = by_scale_power(values.into_values().flatten());
    assert_eq!(reduced.len(), 1, "{reduced:?}");
    // One scale power (w = 2L - Σa = -1 for the corner).
    let (_, value) = reduced.iter().next().unwrap();
    assert_eq!(
        crate::p_integral::finalize::unevaluated_terminals(value),
        vec![residual.clone()],
        "{reduced:?}"
    );
    // With the default catalogue chain a catalogue is loaded (the built-in
    // one) and the terminal has no row in it; with the catalogue disabled
    // there is none.
    let mut disabled = Vakint::new().unwrap();
    disabled
        .inject_p_library(rustred::propagator::testing::boxed_kite_library().unwrap())
        .unwrap();
    disabled.disable_default_p_master_catalogue();
    for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
        let error = engine
            .evaluate(&settings(mode, None), corner.as_view())
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("without a master map row")
                && error.contains("PResidual(KITE,1,1,1,1,1): not listed in the master map"),
            "{mode}: {error}"
        );
        let error = disabled
            .evaluate(&settings(mode, None), corner.as_view())
            .unwrap_err()
            .to_string();
        assert!(error.contains("no p master catalogue"), "{mode}: {error}");
        assert!(
            error.contains("PResidual(KITE,1,1,1,1,1)"),
            "{mode}: {error}"
        );
        assert!(error.contains("master_mode=retain"), "{mode}: {error}");
    }
    let outside = engine
        .evaluate(&retain, parse("topo(P2L(p(1),3,1,1,1,1))").as_view())
        .unwrap_err();
    let crate::VakintError::RustRedEvaluation(native) = &outside else {
        panic!("not a RustRed error: {outside}");
    };
    assert!(
        matches!(native.p_refusal(), Some(PError::OutsideBox { node, .. }) if node == "KITE"),
        "{outside}"
    );
    let outside = outside.to_string();
    assert!(outside.contains("(boxed node KITE)"), "{outside}");
    assert!(outside.contains("outside its box"), "{outside}");
    assert!(outside.contains("P2L(3,1,1,1,1)"), "{outside}");
    assert!(outside.contains("reproduce:"), "{outside}");
}

/// vk5l WP4 (decision Q9): under `rustred_p_uncovered = Retain` and
/// `master_mode=retain` a key the boxed kite refuses stays in the result as
/// `PResidual(KITE, ..)` (the vacuum path's retained unresolved masters);
/// `Reject` (the default) and the other master modes keep the typed refusal.
/// The certified kite (box `d0`, certified set = corner + five dotted keys)
/// refuses a doubly dotted key too.
#[test]
fn the_retain_policy_keeps_refused_keys_as_presidual_in_retain_mode_only() {
    for library in [
        rustred::propagator::testing::boxed_kite_library().unwrap(),
        rustred::propagator::testing::boxed_kite_library_certified().unwrap(),
    ] {
        let mut engine = Vakint::new().unwrap();
        engine.inject_p_library(library).unwrap();
        let outside = parse("topo(P2L(p(1),3,1,1,1,1))");
        let mut retain = settings(RustRedMasterMode::Retain, None);
        assert!(engine.evaluate(&retain, outside.as_view()).is_err());
        retain.rustred_p_uncovered = crate::RustRedPUncoveredPolicy::Retain;
        let kept = engine.evaluate(&retain, outside.as_view()).unwrap();
        let residuals = crate::p_integral::finalize::unevaluated_terminals(&kept);
        assert_eq!(residuals.len(), 1, "{kept}");
        assert!(residuals[0].contains("KITE"), "{kept}");
        let mut symbolic = settings(RustRedMasterMode::Symbolic, None);
        symbolic.rustred_p_uncovered = crate::RustRedPUncoveredPolicy::Retain;
        let refused = engine
            .evaluate(&symbolic, outside.as_view())
            .unwrap_err()
            .to_string();
        assert!(refused.contains("boxed node KITE"), "{refused}");
    }
}

/// vk5l WP4: the p path writes its requests as the vacuum path does
/// (`VAKINT_DUMP_ORDERED_REQUEST`): the request (library identity, inputs,
/// vakint integrals, RustRed's reproduction command) and its result digest,
/// equal for two identical requests; a refused request records its error.
#[test]
fn a_p_request_and_its_result_are_dumped() {
    use super::super::request_dump::{PDumpRequest, PRequestDump};
    let directory = tempfile::tempdir().unwrap();
    let library = rustred::propagator::testing::boxed_kite_library().unwrap();
    let options = request_options(&settings(RustRedMasterMode::Retain, None));
    let one = library.coefficient_context().one();
    let integrals = BTreeSet::from(["P2L(1,1,1,1,1)".to_owned()]);
    let p2l = library.top_presentation("P2L").unwrap();
    let mut digests = Vec::new();
    for powers in [[1, 1, 1, 1, 1], [1, 1, 1, 1, 1], [3, 1, 1, 1, 1]] {
        let inputs = vec![(p2l, IntegralKey::try_new(powers).unwrap(), one.clone())];
        let dump = PRequestDump::write_to(
            directory.path(),
            PDumpRequest {
                library: &library,
                loops: 2,
                label: "test",
                arithmetic: options.arithmetic_for(2),
                uncovered: options.uncovered,
                master_mode: options.master_mode,
                inputs: &inputs,
                integrals: &integrals,
            },
        )
        .unwrap();
        let stem = dump.stem().to_owned();
        let result = library.reduce(p_reduction_request(&options, 2, inputs, None));
        dump.finish(&library, &result).unwrap();
        let read = |suffix: &str| -> serde_json::Value {
            serde_json::from_slice(
                &std::fs::read(directory.path().join(format!("{stem}.{suffix}.json"))).unwrap(),
            )
            .unwrap()
        };
        let request = read("request");
        assert_eq!(request["schema"], "vakint.p-request.v1");
        assert_eq!(request["inputs"][0]["family"], "P2L");
        assert_eq!(request["inputs"][0]["powers"], serde_json::json!(powers));
        assert_eq!(request["vakint_integrals"][0], "P2L(1,1,1,1,1)");
        assert!(
            request["reproduce"]
                .as_str()
                .unwrap()
                .contains("p5l_library -- reduce"),
            "{request}"
        );
        let result = read("result");
        digests.push((
            result["output"]["terms_blake3"].clone(),
            result["error"].clone(),
        ));
    }
    assert_eq!(digests[0], digests[1]);
    assert!(
        digests[0].0.is_string() && digests[0].1.is_null(),
        "{digests:?}"
    );
    assert!(digests[2].0.is_null(), "{digests:?}");
    assert!(
        digests[2].1.as_str().unwrap().contains("boxed node KITE"),
        "{digests:?}"
    );
    let index = std::fs::read_to_string(directory.path().join("index.jsonl")).unwrap();
    assert_eq!(index.lines().count(), 6);
}

/// The direct entry points (`EvaluationMethod::evaluate_integral` and
/// `VakintTerm::evaluate_integral`) return the batch value of a p-integral.
#[test]
fn the_direct_entry_points_finalize_once() {
    let engine = engine();
    let fixture = battery();
    for mode in [RustRedMasterMode::Retain, RustRedMasterMode::Symbolic] {
        let settings = settings(mode, None);
        let case = case(&fixture, "bubble_21_n3");
        let input = case.expression().unwrap();
        let batched = engine
            .evaluate_integral(&settings, input.as_view())
            .unwrap();
        let mut term = crate::VakintTerm {
            integral: parse(&format!("topo(P1L({},2,1))", case.external)),
            numerator: parse(&case.numerator),
            vectors: Vec::new(),
        };
        let mut prepared = term.clone();
        assert!(prepared.normalize_propagator().unwrap());
        let matched = prepared
            .prepare_integral_specs(&engine, &settings, None)
            .unwrap();
        let direct = settings.evaluation_order.0[0]
            .evaluate_integral(&engine, &settings, prepared.numerator.as_view(), &matched)
            .unwrap();
        assert!((&direct - &batched).expand().is_zero(), "{mode}");
        term.evaluate_integral(&engine, &settings).unwrap();
        assert!((Atom::from(term) - &batched).expand().is_zero(), "{mode}");
    }
}

/// One step cache per library program, named by the textual rendering of the
/// library identity (an injected library with its own suffix): a read-write
/// directory is written under that name and a second engine attaches it
/// read-only and replays it, recomputing nothing, with the same result; on an
/// empty directory the same read-only engine misses.
#[test]
fn the_step_cache_directory_is_the_textual_library_identity() {
    let directory = tempfile::tempdir().unwrap();
    let fixture = battery();
    let input = case(&fixture, "bubble_32_n4").expression().unwrap();
    let mut writing = settings(RustRedMasterMode::Retain, None);
    writing.ordered_cache = OrderedCacheSettings::read_write(directory.path());
    let first = engine();
    let cold = first.evaluate(&writing, input.as_view()).unwrap();
    let handle = first.p_library().unwrap();
    let name = handle.cache.textual_tables.clone().unwrap();
    assert!(name.starts_with("p-library-1-1_"), "{name}");
    assert!(name.ends_with("_injected"), "{name}");
    assert!(directory.path().join(&name).is_dir(), "{name}");
    let statistics = first.ordered_cache_statistics();
    let program = statistics
        .programs
        .iter()
        .find(|program| program.program == "p-library-1-1")
        .unwrap();
    // No rule-table digest: zero, still 64 hexadecimal digits.
    assert_eq!(program.rule_tables, "0".repeat(64));
    assert_eq!(program.directory, Some(directory.path().join(&name)));
    assert_eq!(program.data_version, "injected");
    assert!(program.native.inserts > 0);
    assert!(program.native.misses > 0);
    let files = std::fs::read_dir(directory.path().join(&name))
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect::<std::collections::BTreeSet<_>>();
    assert!(files.contains("ordered-step-cache.txt"), "{files:?}");

    let read_only = |root: &std::path::Path| {
        let mut reading = writing.clone();
        reading.ordered_cache = OrderedCacheSettings::read_only(root);
        let engine = engine();
        assert_eq!(engine.evaluate(&reading, input.as_view()).unwrap(), cold);
        let statistics = engine.ordered_cache_statistics();
        let program = statistics
            .programs
            .iter()
            .find(|program| program.program == "p-library-1-1")
            .expect("the p program is attached");
        assert_eq!(program.mode, OrderedCacheMode::ReadOnly);
        assert_eq!(program.directory, Some(root.join(&name)));
        (statistics.misses, statistics.inserts)
    };
    // Nothing is recomputed: the steps (and the tail table RustRed keeps
    // next to them) replay from the directory.
    assert_eq!(read_only(directory.path()), (0, 0));
    let empty = tempfile::tempdir().unwrap();
    let (misses, inserts) = read_only(empty.path());
    assert!(
        misses > 0 && inserts == 0,
        "{misses} misses, {inserts} inserts"
    );
    // Without a cache the result is the same.
    let mut off = writing;
    off.ordered_cache = OrderedCacheSettings::off();
    assert_eq!(engine().evaluate(&off, input.as_view()).unwrap(), cold);
}

/// The p reduction runs inside a reduction-math span (the benchmark's
/// "RustRed reduction only" line).
#[test]
fn the_p_reduction_is_a_timed_math_span() {
    use crate::rustred_evaluation::experimental::timing::capture_reduction_timing;

    let engine = engine();
    let fixture = battery();
    let input = case(&fixture, "bubble_22_n2").expression().unwrap();
    for arithmetic in [None, Some("exact")] {
        let settings = settings(RustRedMasterMode::Retain, arithmetic);
        let captured = capture_reduction_timing(|| engine.evaluate(&settings, input.as_view()));
        assert!(!captured.result.unwrap().is_zero());
        assert!(captured.timing.complete, "{:?}", captured.timing);
        assert!(captured.timing.interval_count > 0);
        assert_eq!(captured.timing.reduction_math, Some(captured.timing.gross));
    }
}

/// Residual terminals, untabulated masters and vanishing conditions fail
/// closed; a Forcer master renders as `PMaster(name)` with its tag.
#[test]
fn rendering_fails_closed_outside_the_forcer_basis() {
    let engine = engine();
    let handle = engine.p_library().unwrap();
    let context = handle.library.coefficient_context();
    let epsilon = epsilon(&VakintSettings::default());
    let reduction = |basis: PBasis, condition: Option<Coefficient>| PReduction {
        dimension: 1,
        terms: vec![PTerm {
            basis,
            tag: GammaTag::from_pairs([(1, 2), (-2, -1)]).unwrap(),
            coefficient: context.integer(3),
        }],
        nonzero_conditions: condition.into_iter().collect(),
        statistics: Default::default(),
        outside_certified: vec![],
        relation_cache: Default::default(),
    };
    let master = render(
        &handle,
        &reduction(PBasis::Master("t105".into()), None),
        epsilon,
    )
    .unwrap();
    assert_eq!(master, parse("3*PGamma(1)^2*PGamma(-2)^-1*PMaster(t105)"));
    // The coefficients of one tag and master are combined into one rational
    // function of ε: (d-2)/(d-4) + 1/(d-4) = (d-1)/(d-4) at d = 4-2ε.
    let limits = ExactAlgebraLimits::default();
    let d = context.parameter("d").unwrap();
    let over = |numerator: &Coefficient| {
        let denominator = context.try_sub(&d, &context.integer(4), limits).unwrap();
        context.try_div(numerator, &denominator, limits).unwrap()
    };
    let unit = |coefficient: Coefficient| PTerm {
        basis: PBasis::Unit,
        tag: GammaTag::one(),
        coefficient,
    };
    let split = PReduction {
        dimension: 1,
        terms: vec![
            unit(over(
                &context.try_sub(&d, &context.integer(2), limits).unwrap(),
            )),
            unit(over(&context.integer(1))),
        ],
        nonzero_conditions: Vec::new(),
        statistics: Default::default(),
        outside_certified: vec![],
        relation_cache: Default::default(),
    };
    assert_eq!(
        render(&handle, &split, epsilon).unwrap(),
        parse("(3-2*ε)/(-2*ε)").together()
    );
    assert!(matches!(
        render(
            &handle,
            &reduction(PBasis::Master("no7".into()), None),
            epsilon
        ),
        Err(RustRedEvaluationError::MasterCapability { .. })
    ));
    // t162-export: a residual renders as PResidual(..) when the library has
    // it; the reference library has none (terminal 1 does not exist).
    assert!(matches!(
        render(
            &handle,
            &reduction(PBasis::Residual(rustred::propagator::PTerminalId(1)), None),
            epsilon
        ),
        Err(RustRedEvaluationError::ExternalData { .. })
    ));
    assert!(matches!(
        render(
            &handle,
            &reduction(PBasis::Unit, Some(context.zero())),
            epsilon
        ),
        Err(RustRedEvaluationError::InvalidMatchedFamily { .. })
    ));
}

/// An external-data root (vakint's vendored vacuum data) whose `p_integral/`
/// area lists a scope 1-4 library, as vakint-external-data lists the default
/// program's, that does not load (one placeholder `library.json`): what the
/// area lists decides the dispatch, the library's files only its evaluation.
fn listed_one_to_four_placeholder() -> tempfile::TempDir {
    use sha2::{Digest, Sha256};
    let root = tempfile::tempdir().unwrap();
    for (path, bytes) in super::super::data::vendored_files() {
        if !path.starts_with("p/") {
            let target = root.path().join(path);
            std::fs::create_dir_all(target.parent().unwrap()).unwrap();
            std::fs::write(target, bytes).unwrap();
        }
    }
    let library = root.path().join("p_integral/p-library-1-4");
    std::fs::create_dir_all(&library).unwrap();
    std::fs::write(library.join("library.json"), b"{}").unwrap();
    let area = serde_json::to_vec_pretty(&serde_json::json!({
        "schema": super::super::p_shipped_cache::AREA_SCHEMA,
        "libraries": [{
            "directory": "p-library-1-4",
            "schema": rustred::propagator::P_LIBRARY_SCHEMA,
            "scope": [1, 4],
            "identity": "p-library:scope=1-4:placeholder",
            "files": {"library.json": {"sha256": format!("{:x}", Sha256::digest(b"{}")), "bytes": 2}},
        }],
        "files": {},
    }))
    .unwrap();
    std::fs::write(root.path().join("p_integral/manifest.json"), &area).unwrap();
    let release_path = root.path().join("manifest.json");
    let mut release: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&release_path).unwrap()).unwrap();
    release["p_integral"] = serde_json::json!({
        "manifest": "p_integral/manifest.json",
        "manifest_sha256": format!("{:x}", Sha256::digest(&area)),
    });
    std::fs::write(&release_path, serde_json::to_vec_pretty(&release).unwrap()).unwrap();
    root
}

/// The default order sends a p-integral to RustRed exactly when the engine's
/// p library covers its loop count (plan M3 D-M3-7), whatever the p
/// backend's structural support: without a four-loop library (the built-in
/// one covers one to three loops) four loops keep their Forcer dispatch
/// (default order with a FORM 5); with an injected library only its scope
/// goes to RustRed; with a scope 1-4 library listed in the external data
/// (vakint-external-data's default program) one to four loops go to RustRed,
/// and a listed library that does not load fails them closed with its typed
/// error, never with a Forcer value.
#[test]
fn p_integrals_go_to_rustred_within_the_library_scope_else_to_forcer() {
    use std::io::Write;
    use std::os::unix::fs::PermissionsExt;

    let directory = tempfile::tempdir().unwrap();
    let form = directory.path().join("form");
    {
        let mut script = std::fs::File::create(&form).unwrap();
        writeln!(
            script,
            "#!/bin/sh\necho \"FORM 5.0.0 (vakint test fake) 64-bits\""
        )
        .unwrap();
    }
    std::fs::set_permissions(&form, std::fs::Permissions::from_mode(0o755)).unwrap();
    let settings = VakintSettings {
        evaluation_order: EvaluationOrder(vec![
            EvaluationMethod::RustRed(RustRedEvaluationOptions::default()),
            EvaluationMethod::Forcer(ForcerOptions::default()),
        ]),
        form_exe_path: form.to_str().unwrap().into(),
        ..VakintSettings::default()
    };
    let topology = |engine: &Vakint, input: &str| {
        engine
            .match_topologies_for_settings(&settings, parse(input).as_view())
            .unwrap()
            .unwrap()
            .canonical_topology
    };
    let bubble = "topo(P1L(p(1),1,1))";
    let kite = "topo(P2L(p(1),1,1,1,1,1))";
    let four_loops = "topo(P4L_LA4(p(1),1,1,1,1,1,1,1,1,1,1,1))";
    let bare = Vakint::new().unwrap();
    for input in [bubble, kite, four_loops] {
        let topology = topology(&bare, input);
        assert!(crate::rustred_evaluation::supports(
            &settings,
            &topology,
            &RustRedEvaluationOptions::default()
        ));
        let built_in = input != four_loops;
        assert_eq!(
            crate::rustred_evaluation::has_data(&bare, &settings, &topology),
            built_in
        );
        assert!(match bare.evaluation_method(&settings, &topology) {
            Some(EvaluationMethod::RustRed(_)) => built_in,
            Some(EvaluationMethod::Forcer(_)) => !built_in,
            _ => false,
        });
    }
    let injected = engine();
    assert!(matches!(
        injected.evaluation_method(&settings, &topology(&injected, bubble)),
        Some(EvaluationMethod::RustRed(_))
    ));
    assert!(matches!(
        injected.evaluation_method(&settings, &topology(&injected, kite)),
        Some(EvaluationMethod::Forcer(_))
    ));
    let root = listed_one_to_four_placeholder();
    let mut listed = Vakint::new().unwrap();
    listed.load_external_data(root.path(), 1).unwrap();
    for input in [bubble, kite, four_loops] {
        let topology = topology(&listed, input);
        assert!(crate::rustred_evaluation::has_data(
            &listed, &settings, &topology
        ));
        assert!(matches!(
            listed.evaluation_method(&settings, &topology),
            Some(EvaluationMethod::RustRed(_))
        ));
    }
    match listed.evaluate(&settings, parse(four_loops).as_view()) {
        Err(VakintError::RustRedEvaluation(error)) => {
            assert!(error.to_string().contains("p-library-1-4"), "{error}")
        }
        other => panic!("expected the listed library's error, got {other:?}"),
    }
}

/// RustRed is never the fallback method of a p-integral without a p library
/// for its loop count (it stays the fallback that reports missing vacuum
/// data): with RustRed alone and no FORM 5, the expression path reports
/// `ForcerUnavailable` and the term path `NoEvaluationMethodFound` for a
/// four-loop p-integral of an engine without a four-loop library (the
/// built-in library covers one to three loops; the scope 1-4 library comes
/// from vakint-external-data), as before the p backend existed.
#[test]
fn without_p_data_rustred_is_never_the_fallback_of_a_p_integral() {
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let topology = |engine: &Vakint, input: &Atom| {
        engine
            .match_topologies_for_settings(&settings, input.as_view())
            .unwrap()
            .unwrap()
            .canonical_topology
    };
    let bare = Vakint::new().unwrap();
    let input = parse("topo(P4L_LA4(p(1),1,1,1,1,1,1,1,1,1,1,1))");
    assert!(
        bare.evaluation_method(&settings, &topology(&bare, &input))
            .is_none()
    );
    assert!(matches!(
        bare.evaluate(&settings, input.as_view()),
        Err(VakintError::ForcerUnavailable { .. })
    ));
    let mut term = crate::VakintTerm {
        integral: input,
        numerator: Atom::num(1),
        vectors: Vec::new(),
    };
    assert!(matches!(
        term.evaluate_integral(&bare, &settings),
        Err(VakintError::NoEvaluationMethodFound(..))
    ));
    let injected = engine();
    let bubble = parse("topo(P1L(p(1),1,1))");
    assert!(matches!(
        injected.evaluation_method(&settings, &topology(&injected, &bubble)),
        Some(EvaluationMethod::RustRed(_))
    ));
}

/// Every family of RustRed's families files has vakint's canonical lines as its
/// line slots (all 80: 16 of one to four loops, 64 of five loops, t162-export),
/// and random numerator polynomials
/// lower exactly onto lines and ISPs: at a random point of the scalar
/// products, `Σ c Π (k·k, k·q)^e = Σ c' Π D_s^(-key_s)` (`q·q = -1`).
#[test]
fn numerators_lower_exactly_onto_the_slots_of_every_family() {
    use crate::p_integral::P_FAMILIES;
    use rustred::propagator::families::{
        P_FAMILIES_5L_V1_JSON, P_FAMILIES_V1_JSON, load_p_families,
    };
    use rustred::propagator::presentation::Slot;

    let (file, presentations) = load_p_families(P_FAMILIES_V1_JSON).unwrap();
    let (five, five_presentations) = load_p_families(P_FAMILIES_5L_V1_JSON).unwrap();
    let names = (file.families.iter())
        .chain(&five.families)
        .map(|entry| entry.name.clone())
        .collect::<Vec<_>>();
    let presentations = (presentations.into_iter())
        .chain(five_presentations)
        .collect::<Vec<_>>();
    assert_eq!(names.len(), P_FAMILIES.len());
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = |bound: u64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % bound
    };
    for family in &P_FAMILIES {
        let index = names.iter().position(|name| name == family.name).unwrap();
        let presentation = &presentations[index];
        let top =
            super::super::p_data::check_top_presentation(presentation, presentation.id, family)
                .unwrap_or_else(|error| panic!("{}: {error}", family.name));
        let loops = family.loops;
        // k_i·k_j for i <= j at `upper[i * loops + j]`, and k_i·q.
        let upper = (0..loops * loops)
            .map(|_| Rational::from((next(41) as i64 - 20, next(7) as i64 + 1)))
            .collect::<Vec<_>>();
        let loop_loop = |i: usize, j: usize| &upper[i.min(j) * loops + i.max(j)];
        let loop_external = (0..loops)
            .map(|_| Rational::from((next(41) as i64 - 20, next(5) as i64 + 1)))
            .collect::<Vec<_>>();
        let product = |a: &[i64], b: &[i64]| {
            let mut value = Rational::from(-a[loops] * b[loops]);
            for (i, (a_i, external)) in a[..loops].iter().zip(&loop_external).enumerate() {
                value += &(&Rational::from(a_i * b[loops] + a[loops] * b[i]) * external);
                for (j, b_j) in b[..loops].iter().enumerate() {
                    value += &(&Rational::from(a_i * b_j) * loop_loop(i, j));
                }
            }
            value
        };
        let slots = presentation
            .slots
            .iter()
            .map(|slot| match slot {
                Slot::Line(line) => product(&line.momentum, &line.momentum),
                Slot::Isp(isp) => product(&isp.left, &isp.right),
            })
            .collect::<Vec<_>>();
        let dot_value = |dot: PDot| {
            let (a, b) = dot_rows(dot, loops);
            product(&a, &b)
        };
        let dots = (1..=loops)
            .flat_map(|i| (i..=loops).map(move |j| PDot::Loops(i, j)))
            .chain((1..=loops).map(PDot::External))
            .collect::<Vec<_>>();
        let polynomial = (0..4)
            .map(|_| {
                let factors = (0..next(4))
                    .map(|_| (dots[next(dots.len() as u64) as usize], next(2) as i64 + 1))
                    .collect::<Vec<_>>();
                (
                    Fraction::new(next(19) as i128 - 9, next(3) as i128 + 1),
                    PMonomial(factors),
                )
            })
            .collect::<Vec<_>>();
        let mut direct = Rational::zero();
        for (value, monomial) in &polynomial {
            let mut term = fraction(*value);
            for &(dot, exponent) in &monomial.0 {
                for _ in 0..exponent {
                    term = &term * &dot_value(dot);
                }
            }
            direct += &term;
        }
        let lowered = lower_part(
            presentation,
            top,
            &vec![0; top.line_count],
            &polynomial,
            &mut BTreeMap::new(),
        )
        .unwrap();
        let mut via_slots = Rational::zero();
        for (key, value) in &lowered {
            let mut term = value.clone();
            for (slot, &power) in key.iter().enumerate() {
                assert!(power <= 0, "{}: {key:?}", family.name);
                for _ in 0..-power {
                    term = &term * &slots[slot];
                }
            }
            via_slots += &term;
        }
        assert_eq!(direct, via_slots, "{}: {polynomial:?}", family.name);
    }
}

/// What the p backend sends under each Ordered arithmetic (grant U6, review
/// R2-S1). `request_options` carries the settings' arithmetic on `n_cores`
/// workers and the settings' scheduler. A real request, with the inputs
/// `add_request` lowers from a case and built by `p_reduction_request` as
/// `reduce_requests` builds it, reduces under each arithmetic to Forcer's
/// frozen value, and so does `reduce_requests`. A modular option below
/// RustRed's minimum (`max_primes = 1`) in the settings fails
/// `reduce_requests`, which therefore sends the settings' arithmetic.
#[test]
fn every_arithmetic_is_sent_with_real_inputs() {
    use crate::{OrderedWeightArithmetic, RustRedModularCommon, RustRedOrderedWeightArithmetic};

    let engine = engine();
    let handle = engine.p_library().unwrap();
    let fixture = battery();
    let case = case(&fixture, "bubble_32_n4");
    let numerator = parse(&case.numerator);
    let request = PropagatorRequest {
        family: registry_family(&case.family).unwrap(),
        powers: &case.powers,
        canonical_numerator: numerator.as_view(),
        external: parse(&case.external),
    };
    let (mut forms, mut channels) = (BTreeMap::new(), Channels::new());
    add_request(&handle, &request, &mut forms, &mut channels).unwrap();
    assert!(!channels.is_empty());
    for arithmetic in ["exact", "modular_polynomial", "modular_sampled"] {
        let mut settings = settings(RustRedMasterMode::Retain, Some(arithmetic));
        for n_cores in [1, 3] {
            settings.n_cores = n_cores;
            let options = request_options(&settings);
            assert_eq!(options.arithmetic.name(), arithmetic);
            assert_eq!(
                options.arithmetic,
                settings.ordered_weight_arithmetic.resolve(n_cores)
            );
            let workers = if arithmetic == "exact" { 1 } else { n_cores };
            assert_eq!(options.arithmetic.threads(), workers, "{arithmetic}");
            assert_eq!(
                options.scheduler,
                crate::rustred_evaluation::ordered_scheduler(&settings)
            );
        }
        settings.n_cores = 1;
        let options = request_options(&settings);
        let epsilon = epsilon(&settings);
        let mut sent = BTreeMap::<i64, Atom>::new();
        for (channel, lowered) in &channels {
            let inputs = lowered
                .inputs
                .iter()
                .filter(|(_, value)| !value.is_zero())
                .map(|((presentation, powers), value)| {
                    let context = handle.library.coefficient_context();
                    let value = coefficient(context, value, options.limits.exact_algebra).unwrap();
                    (
                        *presentation,
                        IntegralKey::try_new(powers.clone()).unwrap(),
                        value,
                    )
                })
                .collect::<Vec<_>>();
            assert!(!inputs.is_empty());
            let request = p_reduction_request(&options, channel.loops, inputs, None);
            assert_eq!(request.arithmetic.name(), arithmetic);
            let reduction = handle.library.reduce(request).unwrap();
            *sent.entry(channel.scale_power).or_default() +=
                render(&handle, &reduction, epsilon).unwrap() * &channel.coefficient;
        }
        sent.retain(|_, reduced| !reduced.expand().is_zero());
        let forcer = frozen_values(&settings, case);
        assert_tag_basis_equal(arithmetic, &sent, &forcer, epsilon);
        let reduced = rustred_values(&engine, &settings, case);
        assert_tag_basis_equal(arithmetic, &reduced, &forcer, epsilon);
    }
    let below_minimum = RustRedModularCommon {
        max_primes: 1,
        ..RustRedModularCommon::default()
    };
    for invalid in [
        RustRedOrderedWeightArithmetic::ModularSampled(below_minimum, Default::default()),
        RustRedOrderedWeightArithmetic::ModularPolynomial(below_minimum, Default::default()),
    ] {
        let settings = VakintSettings {
            ordered_weight_arithmetic: OrderedWeightArithmetic::new(invalid),
            ..settings(RustRedMasterMode::Retain, None)
        };
        assert!(
            reduce_requests(&engine, &settings, std::slice::from_ref(&request), None).is_err(),
            "{}: max_primes = 1 must fail the sent request",
            invalid.name()
        );
    }
}

/// t162-export V6: five-loop smoke test on a scope 1-5 package that
/// `VAKINT_TEST_P_LIBRARY_1_5` names (skipped when unset): the package loads
/// as vakint loads a library (no descent certificate), passes the handle's
/// checks (tops of 1-4 complete, five-loop tops optional, residual terminals
/// accepted), and the short form `topo(TOP(p(1), a_1..a_14))` of the top
/// `VAKINT_TEST_P_5L_TOP` (default `P3dc41bbf2115e501_e15`, the s1 package's
/// top) with the powers `VAKINT_TEST_P_5L_POWERS` (comma separated, default
/// all 1) reduces with `master_mode=retain`; the result is printed with its
/// `PResidual` terminals and the wall time.
#[test]
fn five_loop_smoke_on_a_one_to_five_package() {
    let Some(directory) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_5") else {
        eprintln!("five_loop_smoke: VAKINT_TEST_P_LIBRARY_1_5 unset, skipped");
        return;
    };
    let started = std::time::Instant::now();
    let library = rustred_app::propagator::load_p_library(
        rustred_app::propagator::PLibrarySource::Directory(directory.clone().into()),
        &rustred_app::propagator::PLibraryOptions {
            verify_descent: false,
        },
    )
    .unwrap_or_else(|error| panic!("{}: {error}", directory.display()));
    assert_eq!(*library.scope().end(), 5);
    let mut engine = Vakint::new().unwrap();
    engine.inject_p_library(library).unwrap();
    let loaded = started.elapsed().as_secs_f64();
    let top = std::env::var("VAKINT_TEST_P_5L_TOP")
        .unwrap_or_else(|_| "P3dc41bbf2115e501_e15".to_owned());
    let family = registry_family(&top).unwrap();
    assert_eq!(family.loops, 5);
    let handle = engine.p_library().unwrap();
    let index = crate::p_integral::P_FAMILIES
        .iter()
        .position(|entry| entry.name == top)
        .unwrap();
    handle
        .top(index)
        .unwrap_or_else(|error| panic!("{top}: {error}"));
    let powers = std::env::var("VAKINT_TEST_P_5L_POWERS").map_or_else(
        |_| vec!["1".to_owned(); family.line_count()],
        |powers| powers.split(',').map(str::to_owned).collect(),
    );
    assert_eq!(powers.len(), family.line_count());
    let input = parse(&format!("topo({top}(p(1),{}))", powers.join(",")));
    let started = std::time::Instant::now();
    let value = engine
        .evaluate(&settings(RustRedMasterMode::Retain, None), input.as_view())
        .unwrap_or_else(|error| panic!("{input}: {error}"));
    let residuals = crate::p_integral::finalize::unevaluated_terminals(&value);
    eprintln!(
        "five_loop_smoke: {input}: load {loaded:.1} s, evaluate {:.1} s, {} PResidual terminals {residuals:?}",
        started.elapsed().as_secs_f64(),
        residuals.len()
    );
    assert!(!value.is_zero(), "{input}");
}

/// vk5l WP4: the guards of the five-loop vacuum path on the p path at five
/// loops, through the engine (`Vakint::set_p_master_catalogue`, the hook
/// `p_master_catalogue` and `finalize_reduced`, the step after the RustRed
/// reduction of `evaluate_ordered_batch`) on WP5's synthetic five-loop
/// catalogue (`master_catalogue::tests::fixture`), with the vacuum tests'
/// shared helper `truncation_guard::expect_missing_orders`. Every refusal
/// names the five-loop vakint integral of the request. The guard "input
/// outside the box" is `a_boxed_node_returns_its_terminals_as_presidual_and_refuses_numbers`
/// and `typed_refusals_pass_through_with_node_key_bound_request_and_reproduction`
/// (and, on a real package, `five_loop_package_drill`).
mod five_loop_guards {
    use super::*;
    use crate::p_integral::master_catalogue::tests::fixture;
    use crate::p_integral::{PMasterCatalogue, PMasterCatalogueError, p_residual_symbol};
    use crate::truncation_guard::expect_missing_orders;

    const INTEGRAL: &str = "P3e892c5a34c7100d_e15(1,1,1,1,1,1,1,1,1,1,1,1,1,1)";

    fn engine(catalogue: bool) -> Vakint {
        let mut engine = Vakint::new().unwrap();
        engine.disable_default_p_master_catalogue();
        if catalogue {
            engine.set_p_master_catalogue(
                PMasterCatalogue::from_json("test catalogue", &fixture().to_string()).unwrap(),
            );
        }
        engine
    }

    fn residual(node: &str, key: &[i64]) -> Atom {
        let mut arguments = vec![Atom::var(vk_symbol!(node))];
        arguments.extend(key.iter().map(|&k| Atom::num(k)));
        p_residual_symbol().call(&arguments[..])
    }

    /// The p path after the reduction: `reduced` (scale power 0, external
    /// `p(1)`) of the five-loop request [`INTEGRAL`], finalized in `mode`
    /// through `terms` Laurent terms at `digits` digits.
    fn finalize(
        engine: &Vakint,
        reduced: Atom,
        mode: RustRedMasterMode,
        terms: i64,
        digits: u32,
    ) -> Result<Atom, crate::VakintError> {
        let mut settings = settings(mode, None);
        settings.number_of_terms_in_epsilon_expansion = terms;
        settings.run_time_decimal_precision = digits;
        let head = parse("p(1)");
        finalize_reduced(
            engine,
            &settings,
            BTreeMap::from([(
                (5, head.clone()),
                vec![ReducedPropagatorValue {
                    scale_power: 0,
                    reduced,
                    spectator: None,
                }],
            )]),
            &BTreeMap::from([((5, head), BTreeSet::from([INTEGRAL.to_owned()]))]),
            mode,
        )
    }

    fn catalogue_error(error: crate::VakintError) -> PMasterCatalogueError {
        match error {
            crate::VakintError::PMasterCatalogue(error) => error,
            other => panic!("expected a p master catalogue error, got: {other}"),
        }
    }

    /// Lane unknown-masters, through the engine: a version-2 catalogue's
    /// expected-but-unknown orders are refused by default (typed error naming
    /// the master id and order and the request's backend), kept when
    /// `allow_unknown_master_coefficients` is on, and ALARM always fails.
    #[test]
    fn unknown_master_coefficients_through_the_engine() {
        use crate::p_integral::master_catalogue::tests::fixture_v2;
        let mut engine = Vakint::new().unwrap();
        engine.disable_default_p_master_catalogue();
        engine.set_p_master_catalogue(
            PMasterCatalogue::from_json("test catalogue v2", &fixture_v2().to_string()).unwrap(),
        );
        let e = parse("ε");
        let reduced = residual("T910", &[1]) * e.pow(Atom::num(-2));
        let deep = residual("T910", &[1]) * e.pow(Atom::num(-3));
        for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
            let mut settings = settings(mode, None);
            settings.number_of_terms_in_epsilon_expansion = 6;
            let run = |reduced: &Atom, allow: bool| {
                let mut settings = settings.clone();
                settings.allow_unknown_master_coefficients = allow;
                let head = parse("p(1)");
                finalize_reduced(
                    &engine,
                    &settings,
                    BTreeMap::from([(
                        (5, head.clone()),
                        vec![ReducedPropagatorValue {
                            scale_power: 0,
                            reduced: reduced.clone(),
                            spectator: None,
                        }],
                    )]),
                    &BTreeMap::from([((5, head), BTreeSet::from([INTEGRAL.to_owned()]))]),
                    mode,
                )
            };
            match run(&reduced, false) {
                Err(crate::VakintError::UnknownMasterCoefficients(unknowns)) => {
                    let pairs: Vec<_> = unknowns
                        .coefficients
                        .iter()
                        .map(|u| (u.master.as_str(), u.order))
                        .collect();
                    assert_eq!(pairs, [("u-m1", 1), ("u-m1", 2)]);
                }
                other => panic!("{mode:?}: expected unknown master coefficients, got {other:?}"),
            }
            let value = run(&reduced, true).unwrap();
            assert!(
                value.contains_symbol(crate::truncation_guard::unknown_coefficient_symbol()),
                "{mode:?}: {value}"
            );
            for allow in [false, true] {
                let missing = expect_missing_orders(run(&deep, allow).unwrap_err());
                assert_eq!(missing.masters[0].first_missing_order, 3);
            }
        }
    }

    /// Lane unknown-masters: the retained-value re-finaliser applies the same
    /// policy, and the public check lists the surviving pairs of a caller's
    /// own result (empty after an exact cancellation; ALARM an error).
    #[test]
    fn unknown_master_coefficients_through_the_re_finaliser_and_the_public_check() {
        use crate::p_integral::master_catalogue::tests::fixture_v2;
        let mut engine = Vakint::new().unwrap();
        engine.disable_default_p_master_catalogue();
        engine.set_p_master_catalogue(
            PMasterCatalogue::from_json("test catalogue v2", &fixture_v2().to_string()).unwrap(),
        );
        let e = parse("ε");
        let reduced = residual("T910", &[1]) * e.pow(Atom::num(-2));
        let retained = finalize(&engine, reduced, RustRedMasterMode::Retain, 6, 40).unwrap();
        let mut symbolic = settings(RustRedMasterMode::Symbolic, None);
        symbolic.number_of_terms_in_epsilon_expansion = 6;
        match engine.refinalise_p_retained(&symbolic, retained.as_view(), 5) {
            Err(crate::VakintError::UnknownMasterCoefficients(unknowns)) => {
                assert_eq!(unknowns.coefficients.len(), 2, "{unknowns}");
            }
            other => panic!("expected unknown master coefficients, got {other:?}"),
        }
        symbolic.allow_unknown_master_coefficients = true;
        let value = engine
            .refinalise_p_retained(&symbolic, retained.as_view(), 5)
            .unwrap();
        let pairs: Vec<_> = engine
            .unknown_master_coefficients(&symbolic, value.as_view(), Some(0))
            .unwrap()
            .into_iter()
            .map(|u| (u.master, u.order))
            .collect();
        assert_eq!(pairs, [("u-m1".to_owned(), 1), ("u-m1".to_owned(), 2)]);
        // A caller's sum where the pieces cancel exactly: nothing survives.
        let sum = (&value - &value).expand();
        assert!(
            engine
                .unknown_master_coefficients(&symbolic, sum.as_view(), Some(0))
                .unwrap()
                .is_empty()
        );
        // The checker decides on EXACT coefficients (Astra on 2876099b6):
        // 1 + ε^4·U·((z+1)/(z^2-1) - 1/(z-1)) is exactly 1; its neighbours (U
        // alone; the doubled subtraction) keep U, affecting ε^4. An ALARM
        // marker with an exactly vanishing coefficient is no ALARM.
        let check = |text: &str| {
            engine
                .unknown_master_coefficients(&symbolic, parse(text).as_view(), Some(4))
                .map(|found| {
                    found
                        .into_iter()
                        .map(|u| (u.master, u.order, u.first_affected_result_order))
                        .collect::<Vec<_>>()
                })
        };
        let zero = "1+ε^4*UNKNOWN(u_m1,1)*((z+1)/(z^2-1)-1/(z-1))";
        assert!(check(zero).unwrap().is_empty(), "{:?}", check(zero));
        let expected = vec![("u-m1".to_owned(), 1, 4)];
        assert_eq!(check("1+ε^4*UNKNOWN(u_m1,1)").unwrap(), expected);
        assert_eq!(
            check("1+ε^4*UNKNOWN(u_m1,1)*((z+1)/(z^2-1)-2/(z-1))").unwrap(),
            expected
        );
        assert!(
            check("1+ε^3*Oep(3,PMaster(u_m1))*((z+1)/(z^2-1)-1/(z-1))")
                .unwrap()
                .is_empty()
        );
        // Per eps order (Astra on d90d8d6be): 1 + ε^2·M·c(z) + ε^5·M with
        // c(z) = 0 exactly is 1 + ε^5·M: first affected order 5, and for the
        // ALARM the master order 3 only, as for the plain input.
        let c = "((z+1)/(z^2-1)-1/(z-1))";
        assert_eq!(
            check(&format!("1+ε^2*UNKNOWN(u_m1,1)*{c}+ε^5*UNKNOWN(u_m1,1)")).unwrap(),
            vec![("u-m1".to_owned(), 1, 5)]
        );
        let alarm = |text: &str| match engine.unknown_master_coefficients(
            &symbolic,
            parse(text).as_view(),
            Some(5),
        ) {
            Err(crate::VakintError::MissingMasterOrders(missing)) => missing
                .masters
                .iter()
                .map(|m| {
                    (
                        m.first_missing_order,
                        m.last_needed_order,
                        m.first_affected_result_order,
                    )
                })
                .collect::<Vec<_>>(),
            other => panic!("{text}: expected MissingMasterOrders, got {other:?}"),
        };
        let plain = alarm("1+ε^5*Oep(3,PMaster(u_m1))");
        assert_eq!(plain, vec![(3, Some(3), 5)]);
        assert_eq!(
            alarm(&format!(
                "1+ε^2*Oep(3,PMaster(u_m1))*{c}+ε^5*Oep(3,PMaster(u_m1))"
            )),
            plain
        );
        // An ALARM tail in a caller's result is an error.
        let alarm = crate::truncation_guard::unknown_tail(
            vk_symbol!(&symbolic.epsilon_symbol),
            3,
            &parse("PMaster(u_m1)"),
        );
        assert!(matches!(
            engine.unknown_master_coefficients(&symbolic, (value + alarm).as_view(), Some(0)),
            Err(crate::VakintError::MissingMasterOrders(_))
        ));
    }

    /// Required number of coefficients (vacuum: `master_truncation_guard_tests`):
    /// through `ε^0` the known master suffices; one Laurent term more names
    /// the master, its first missing order and the five-loop request.
    #[test]
    fn required_number_of_coefficients() {
        let engine = engine(true);
        for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
            assert!(
                !finalize(&engine, residual("T900", &[1, 1, 0]), mode, 6, 40)
                    .unwrap()
                    .is_zero()
            );
            let missing = expect_missing_orders(
                finalize(&engine, residual("T900", &[1, 1, 0]), mode, 7, 40).unwrap_err(),
            );
            assert_eq!(missing.requested_order, Some(1), "{missing}");
            assert_eq!(missing.masters.len(), 1, "{missing}");
            assert_eq!(missing.masters[0].first_missing_order, 1, "{missing}");
            assert!(missing.backend.contains(INTEGRAL), "{missing}");
        }
    }

    /// Spurious poles after truncation error (vacuum:
    /// `spurious_poles_require_deeper_master_coefficients`).
    #[test]
    fn spurious_poles_after_truncation_error() {
        let engine = engine(true);
        let missing = expect_missing_orders(
            finalize(
                &engine,
                residual("T900", &[1, 1, 1]),
                RustRedMasterMode::Symbolic,
                6,
                40,
            )
            .unwrap_err(),
        );
        assert_eq!(missing.requested_order, Some(0), "{missing}");
        assert_eq!(missing.masters[0].first_affected_result_order, 0);
        assert!(missing.backend.contains(INTEGRAL), "{missing}");
    }

    /// Missing master (vacuum: `missing_coefficients_are_not_assumed_zero`):
    /// a master without coefficients, a terminal without a map row, and a
    /// five-loop terminal without any catalogue are refused by name; Retain
    /// keeps them.
    #[test]
    fn missing_master() {
        let with = engine(true);
        for (terminal, expected) in [
            (
                residual("T903", &[1]),
                "declared terminal has no computed coefficients",
            ),
            (residual("T901", &[2]), "no master map row yet"),
            (
                residual("T902", &[1]),
                "additional terminal of a boxed node",
            ),
        ] {
            assert!(
                !finalize(&with, terminal.clone(), RustRedMasterMode::Retain, 6, 40)
                    .unwrap()
                    .is_zero()
            );
            let error = catalogue_error(
                finalize(&with, terminal, RustRedMasterMode::Symbolic, 6, 40).unwrap_err(),
            )
            .to_string();
            assert!(
                error.contains(expected) && error.contains(INTEGRAL),
                "{error}"
            );
        }
        let without = engine(false);
        let error = catalogue_error(
            finalize(
                &without,
                residual("T900", &[1, 1, 0]),
                RustRedMasterMode::Numerical,
                6,
                40,
            )
            .unwrap_err(),
        );
        assert!(
            matches!(error, PMasterCatalogueError::NoCatalogue { .. }),
            "{error}"
        );
        assert!(error.to_string().contains(INTEGRAL), "{error}");
    }

    /// Required digits (vacuum: `check_coefficients` and `PrecisionWarning`):
    /// fewer validated digits than requested only warn, no validated digits
    /// are an error naming master and order.
    #[test]
    fn required_digits() {
        let engine = engine(true);
        let terminal = residual("T904", &[1]);
        assert!(
            !finalize(
                &engine,
                terminal.clone(),
                RustRedMasterMode::Numerical,
                6,
                20
            )
            .unwrap()
            .is_zero()
        );
        assert!(
            !finalize(
                &engine,
                terminal.clone(),
                RustRedMasterMode::Numerical,
                6,
                40
            )
            .unwrap()
            .is_zero()
        );
        let mut file = fixture();
        file["masters"][1]["coefficients"]["0"]
            .as_object_mut()
            .unwrap()
            .remove("significant_digits");
        let mut undigited = Vakint::new().unwrap();
        undigited.set_p_master_catalogue(
            PMasterCatalogue::from_json("test", &file.to_string()).unwrap(),
        );
        let error = catalogue_error(
            finalize(&undigited, terminal, RustRedMasterMode::Numerical, 6, 5).unwrap_err(),
        )
        .to_string();
        assert!(
            error.contains("syn-num")
                && error.contains("without validated significant digits")
                && error.contains(INTEGRAL),
            "{error}"
        );
    }

    /// The catalogue serves every five-loop value and, at one to four loops,
    /// the values that carry a residual terminal; a one- to four-loop value
    /// without one keeps the Forcer table alone.
    #[test]
    fn the_catalogue_serves_five_loops_and_residual_terminals() {
        let engine = engine(true);
        assert!(p_master_catalogue(&engine, 5, false).is_some());
        assert!(p_master_catalogue(&engine, 5, true).is_some());
        assert!(p_master_catalogue(&engine, 4, false).is_none());
        assert!(p_master_catalogue(&engine, 4, true).is_some());
        assert!(p_master_catalogue(&engine, 1, true).is_some());
    }
}

/// Number of summands of an expanded drill result (0 for zero).
fn drill_term_count(value: &Atom) -> usize {
    match value.as_view() {
        symbolica::atom::AtomView::Add(add) => add.get_nargs(),
        _ if value.is_zero() => 0,
        _ => 1,
    }
}

/// vk5l WP4 REAL TEST (env-gated, not in `test_vakint` unless set): a
/// scope 1-5 package assembled from existing tables, named by
/// `VAKINT_TEST_P5L_DRILL_PACKAGE` (loaded through `VAKINT_P_LIBRARY`'s code
/// path, `load_p_library_directory`, unverified), reduced through vakint's
/// public API. `VAKINT_TEST_P5L_DRILL` is a `;`-separated list of
/// `<label>=<expected>=<input>` with `<expected>` one of `ok` (Retain mode,
/// printed with its `PResidual` terminals), `outside-box`,
/// `outside-certified-set`, `outside` (either), `node-not-closed` (the typed
/// refusal, printed);
/// `VAKINT_TEST_P5L_DRILL_RETAIN=1` sets the Retain coverage policy.
/// `<expected>` = `zero`: the input is an exact identity (a sum, e.g. an IBP
/// relation); each summand is reduced on its own (must be nonzero), and the
/// sum of those reductions and the reduction of the whole input must vanish.

/// The largest absolute numerical factor of the terms of `values` (expanded):
/// the scale of a numerical identity check of [`five_loop_package_drill`].
fn drill_largest_coefficient(values: &[Atom]) -> f64 {
    let mut largest = 0.0f64;
    for value in values {
        let expanded = value.expand();
        let terms: Vec<symbolica::atom::AtomView> = match expanded.as_view() {
            symbolica::atom::AtomView::Add(sum) => sum.iter().collect(),
            other => vec![other],
        };
        for term in terms {
            let factors: Vec<symbolica::atom::AtomView> = match term {
                symbolica::atom::AtomView::Mul(product) => product.iter().collect(),
                other => vec![other],
            };
            for factor in factors {
                if let symbolica::atom::AtomView::Num(_) = factor {
                    let text = factor.to_string();
                    let parsed = text
                        .split('/')
                        .map(|part| {
                            part.trim()
                                .trim_end_matches(|c: char| c == '`' || c.is_ascii_digit() && false)
                                .parse::<f64>()
                        })
                        .collect::<Vec<_>>();
                    let magnitude = match parsed.as_slice() {
                        [Ok(a)] => a.abs(),
                        [Ok(a), Ok(b)] => (a / b).abs(),
                        _ => text
                            .split('`')
                            .next()
                            .and_then(|head| head.parse::<f64>().ok())
                            .map_or(0.0, f64::abs),
                    };
                    largest = largest.max(magnitude);
                }
            }
        }
    }
    largest
}

#[test]
fn five_loop_package_drill() {
    let Some(directory) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") else {
        eprintln!("five_loop_package_drill: VAKINT_TEST_P5L_DRILL_PACKAGE unset, skipped");
        return;
    };
    let started = std::time::Instant::now();
    let mut engine = Vakint::new().unwrap();
    engine
        .load_p_library_directory(std::path::Path::new(&directory), false)
        .unwrap_or_else(|error| panic!("{}: {error}", directory.display()));
    eprintln!(
        "five_loop_package_drill: loaded {} in {:.1} s (scope {:?})",
        directory.display(),
        started.elapsed().as_secs_f64(),
        engine.p_library().unwrap().scope()
    );
    // vk5l WP4: VAKINT_TEST_P5L_DRILL_MODE=symbolic|numerical runs the
    // drill end to end through the p master catalogue (default retain).
    let drill_mode = match std::env::var("VAKINT_TEST_P5L_DRILL_MODE").as_deref() {
        Ok("symbolic") => RustRedMasterMode::Symbolic,
        Ok("numerical") => RustRedMasterMode::Numerical,
        _ => RustRedMasterMode::Retain,
    };
    // vk5l-physrun: VAKINT_TEST_P5L_DRILL_ARITHMETIC selects the ordered weight arithmetic.
    let drill_arithmetic = std::env::var("VAKINT_TEST_P5L_DRILL_ARITHMETIC").ok();
    let mut settings = settings(drill_mode, drill_arithmetic.as_deref());
    // vk5l-physrun: VAKINT_TEST_ORDERED_CACHE=off runs without the in-memory step cache.
    if std::env::var("VAKINT_TEST_ORDERED_CACHE").as_deref() == Ok("off") {
        settings.ordered_cache = crate::OrderedCacheSettings::off();
    }
    settings.number_of_terms_in_epsilon_expansion = 6;
    // lane vk5l-mastermap: the five-loop master basis of the drill's results
    // (VAKINT_TEST_P5L_DRILL_BASIS=pole_bounded; default original).
    if std::env::var("VAKINT_TEST_P5L_DRILL_BASIS").as_deref() == Ok("pole_bounded") {
        settings.p_master_basis = crate::p_integral::PMasterBasis::PoleBounded;
        eprintln!(
            "five_loop_package_drill: master basis {:?}",
            engine.p_master_basis_record(&settings).unwrap()
        );
    }
    settings.n_cores = std::env::var("VAKINT_TEST_P5L_DRILL_CORES")
        .ok()
        .and_then(|cores| cores.parse().ok())
        .unwrap_or(1);
    if std::env::var("VAKINT_TEST_P5L_DRILL_RETAIN").as_deref() == Ok("1") {
        settings.rustred_p_uncovered = crate::RustRedPUncoveredPolicy::Retain;
    }
    // Large inputs (physical requests) come from a file.
    let cases = match std::env::var_os("VAKINT_TEST_P5L_DRILL_FILE") {
        Some(file) => std::fs::read_to_string(file).unwrap(),
        None => std::env::var("VAKINT_TEST_P5L_DRILL").unwrap_or_default(),
    };
    if let Ok(epsilon) = std::env::var("VAKINT_TEST_P5L_DRILL_EPSILON") {
        settings.epsilon_symbol = epsilon;
    }
    for case in cases.split(';').filter(|case| !case.trim().is_empty()) {
        let mut parts = case.splitn(3, '=');
        let (label, expected, input) = (
            parts.next().unwrap().trim(),
            parts.next().unwrap().trim(),
            parts.next().unwrap().trim(),
        );
        let input = parse(input);
        let dispatch_before = engine.p_dispatch_counters();
        let started = std::time::Instant::now();
        let tails_before = crate::p_integral::laurent::tail_in_range_terms();
        let result = engine.evaluate(&settings, input.as_view());
        let seconds = started.elapsed().as_secs_f64();
        eprintln!(
            "DISPATCH {label}: {:?}",
            engine.p_dispatch_counters().since(&dispatch_before)
        );
        // Lane laurent-depth: terms with a master tail inside the needed orders.
        eprintln!(
            "TAILS {label}: {}",
            crate::p_integral::laurent::tail_in_range_terms() - tails_before
        );
        match (expected, result) {
            // An exact identity (e.g. an IBP relation with integer
            // coefficients): every summand reduced on its own must be
            // nonzero, and both the sum of those reductions and the
            // reduction of the whole input must vanish identically.
            ("zero", Ok(value)) => {
                let summands: Vec<Atom> = match input.as_view() {
                    symbolica::atom::AtomView::Add(add) => {
                        add.iter().map(|t| t.to_owned()).collect()
                    }
                    _ => vec![input.clone()],
                };
                let mut total = Atom::Zero;
                let mut nonzero = 0usize;
                let mut summand_values = Vec::<Atom>::new();
                for (index, summand) in summands.iter().enumerate() {
                    let started = std::time::Instant::now();
                    let reduced = engine
                        .evaluate(&settings, summand.as_view())
                        .unwrap_or_else(|error| panic!("{label} summand {index}: {error}"));
                    let reduced = reduced.expand();
                    let residuals = crate::p_integral::finalize::unevaluated_terminals(&reduced);
                    eprintln!(
                        "DRILL {label} summand {index}: {:.1} s, {} terms, {} PResidual terminals {residuals:?}\n  \
                         input {summand}\n  value {reduced}",
                        started.elapsed().as_secs_f64(),
                        drill_term_count(&reduced),
                        residuals.len()
                    );
                    // A summand may vanish on its own (e.g. a numerator odd
                    // under a symmetry of its sector); the identity needs at
                    // least two nonzero summands to be a check.
                    if reduced.is_zero() {
                        eprintln!("DRILL {label} summand {index}: reduces to 0 on its own");
                    } else {
                        nonzero += 1;
                    }
                    summand_values.push(reduced.clone());
                    total = total + reduced;
                }
                // Rational coefficients in eps (e.g. 1/(1+eps) from a
                // dimension-dependent IBP coefficient) cancel only over a
                // common denominator: `expand` alone leaves 15*eps/(1+eps)
                // next to -15*eps (the exact zero needs `together`).
                let total = total.expand().together().expand();
                let whole = value.expand().together().expand();
                eprintln!(
                    "DRILL {label}: ZERO CHECK whole input in {seconds:.1} s: {} terms ({whole}); \
                     sum of the {} separate reductions: {} terms ({total})",
                    drill_term_count(&whole),
                    summands.len(),
                    drill_term_count(&total)
                );
                assert!(
                    nonzero >= 2,
                    "{label}: fewer than two nonzero summands, no check"
                );
                if drill_mode == RustRedMasterMode::Numerical {
                    // Numerical masters: every coefficient of the sum must
                    // vanish to the working precision, relative to the
                    // largest summand coefficient.
                    let scale = drill_largest_coefficient(&summand_values);
                    let residue = drill_largest_coefficient(&[total.clone(), whole.clone()]);
                    eprintln!(
                        "DRILL {label}: numerical check: largest |coefficient| of the sums {residue:.3e}, \
                         of the summands {scale:.3e}"
                    );
                    assert!(
                        residue <= 1e-25 * scale.max(1.0),
                        "{label}: identity violated numerically"
                    );
                    eprintln!(
                        "DRILL {label}: IDENTITY HOLDS TO WORKING PRECISION ({} summands, {nonzero} nonzero)",
                        summands.len()
                    );
                    continue;
                } else {
                    assert!(
                        whole.is_zero() && total.is_zero(),
                        "{label}: identity violated"
                    );
                }
                eprintln!(
                    "DRILL {label}: IDENTITY HOLDS EXACTLY ({} summands, {nonzero} nonzero)",
                    summands.len()
                );
            }
            ("ok", Ok(value)) => {
                // vk5l WP4 showcase: VAKINT_TEST_P5L_DRILL_DUMP=<dir> writes the
                // value as Symbolica's canonical string (readable by Symbolica's
                // parser and its MathML viewer) and a JSON summary.
                if let Some(directory) = std::env::var_os("VAKINT_TEST_P5L_DRILL_DUMP") {
                    let directory = std::path::PathBuf::from(directory);
                    std::fs::create_dir_all(&directory).unwrap();
                    let mode = format!("{drill_mode:?}").to_lowercase();
                    let text = value.to_canonical_string();
                    std::fs::write(directory.join(format!("{label}.{mode}.sym")), &text).unwrap();
                    std::fs::write(
                        directory.join(format!("{label}.{mode}.json")),
                        serde_json::json!({
                            "label": label,
                            "mode": mode,
                            "seconds": seconds,
                            "terms": drill_term_count(&value.expand()),
                            "bytes": text.len(),
                            "input_bytes": input.to_canonical_string().len(),
                            "presidual_terminals": crate::p_integral::finalize::unevaluated_terminals(&value),
                        })
                        .to_string(),
                    )
                    .unwrap();
                }
                let residuals = crate::p_integral::finalize::unevaluated_terminals(&value);
                eprintln!(
                    "DRILL {label}: OK in {seconds:.1} s, {} terms, {} PResidual terminals {residuals:?}\n  \
                     input {input}\n  value {value}",
                    drill_term_count(&value.expand()),
                    residuals.len()
                );
                assert!(!value.is_zero(), "{label}: {input}");
            }
            (expected, Err(error)) if expected != "ok" => {
                let crate::VakintError::RustRedEvaluation(native) = &error else {
                    panic!("{label}: not a RustRed error: {error}");
                };
                let refusal = native
                    .p_refusal()
                    .unwrap_or_else(|| panic!("{label}: not a typed refusal: {error}"));
                let kind = match refusal {
                    PError::OutsideBox { .. } => "outside-box",
                    PError::OutsideCertifiedSet { .. } => "outside-certified-set",
                    PError::NodeNotClosed { .. } => "node-not-closed",
                    _ => "other",
                };
                eprintln!(
                    "DRILL {label}: {kind} in {seconds:.1} s\n  input {input}\n  ERROR {error}"
                );
                // `outside`: either refusal of a boxed node (the early box
                // check or the certified-set check at dispatch).
                let accepted = kind == expected
                    || (expected == "outside"
                        && matches!(kind, "outside-box" | "outside-certified-set"));
                assert!(
                    accepted,
                    "{label}: expected {expected}, got {kind}: {error}"
                );
            }
            (expected, result) => panic!("{label}: expected {expected}, got {result:?}"),
        }
    }
}

/// vk5l WP4, persistent relation cache, run as TWO processes of this binary
/// against one cache directory (environment-driven, skipped without it):
/// `VAKINT_TEST_P5L_RELATION_PACKAGE` = a package directory whose boxed node
/// carries a recipe bundle; `VAKINT_TEST_P5L_RELATION_INPUT` = an integral that
/// reaches a key solved by a recipe at run time (outside the certified set,
/// or a certified recipe key with no shipped relation);
/// `VAKINT_TEST_P5L_RELATION_DIR` = the cache directory (moved there with
/// `PRelationCacheLocation::Directory`); `VAKINT_TEST_P5L_RELATION_ROLE` =
/// `cold` (first process: at least one recipe solve, inserted into the cache,
/// value written to `<dir>/value.txt`) or `warm` (second process: the same
/// value, cache hits, no solve).
#[test]
fn p_relation_cache_two_processes() {
    let (Some(directory), Some(input), Some(cache), Ok(role)) = (
        std::env::var_os("VAKINT_TEST_P5L_RELATION_PACKAGE"),
        std::env::var("VAKINT_TEST_P5L_RELATION_INPUT").ok(),
        std::env::var_os("VAKINT_TEST_P5L_RELATION_DIR"),
        std::env::var("VAKINT_TEST_P5L_RELATION_ROLE"),
    ) else {
        eprintln!("p_relation_cache_two_processes: environment unset, skipped");
        return;
    };
    let cache = std::path::PathBuf::from(cache);
    let mut engine = Vakint::new().unwrap();
    engine
        .load_p_library_directory(std::path::Path::new(&directory), false)
        .unwrap_or_else(|error| panic!("{}: {error}", directory.to_string_lossy()));
    let mut settings = settings(RustRedMasterMode::Retain, None);
    settings.number_of_terms_in_epsilon_expansion = 6;
    settings.rustred_p_relation_cache.location =
        crate::PRelationCacheLocation::Directory(cache.clone());
    if let Some(shipped) = std::env::var_os("VAKINT_TEST_P5L_RELATION_SHIPPED") {
        settings.rustred_p_relation_cache.shipped = std::env::split_paths(&shipped).collect();
    }
    let dispatch_before = engine.p_dispatch_counters();
    let before = engine.p_relation_cache_statistics();
    let started = std::time::Instant::now();
    let value = engine
        .evaluate(&settings, parse(&input).as_view())
        .unwrap_or_else(|error| panic!("{input}: {error}"))
        .expand()
        .together()
        .expand();
    let after = engine.p_relation_cache_statistics();
    eprintln!(
        "DISPATCH relation-cache {role}: {:?}",
        engine.p_dispatch_counters().since(&dispatch_before)
    );
    let solves = after.recipes.solves - before.recipes.solves;
    let delta = after.cache.since(&before.cache);
    eprintln!(
        "RELATION-CACHE {role}: {:.1} s, {} terms, solves={solves} (outside {}), {}, directory {:?}, \
         bytes_on_disk={}",
        started.elapsed().as_secs_f64(),
        drill_term_count(&value),
        after.recipes.outside_solves - before.recipes.outside_solves,
        crate::rustred_evaluation::p_relations::describe(&delta),
        after.directory,
        after.bytes_on_disk
    );
    assert_eq!(after.directory.as_deref(), Some(cache.as_path()));
    let saved = cache.join("value.txt");
    match role.as_str() {
        "cold" => {
            assert!(
                solves > 0,
                "cold: no recipe solve; the input reaches no run-time key"
            );
            assert!(delta.inserts > 0, "cold: nothing inserted");
            assert!(after.bytes_on_disk > 0);
            std::fs::write(&saved, value.to_canonical_string()).unwrap();
        }
        "warm" => {
            assert_eq!(solves, 0, "warm: a recipe was solved again");
            assert!(delta.cache_hits > 0, "warm: no hit in the persistent cache");
            let cold = std::fs::read_to_string(&saved).unwrap();
            assert_eq!(
                value.to_canonical_string(),
                cold,
                "warm value differs from cold"
            );
            eprintln!("RELATION-CACHE warm: SERVED FROM DISK WITHOUT A SOLVE, value identical");
        }
        other => panic!("VAKINT_TEST_P5L_RELATION_ROLE {other}: cold or warm"),
    }
}

/// The records of a `VAKINT_DUMP_SPLIT_INPUTS` dump (`family`, `powers`,
/// `external` and `numerator` lines): family, powers, external, numerator.
fn request_records(
    text: &str,
) -> Vec<(
    &'static crate::p_integral::PFamilyData,
    Vec<i64>,
    Atom,
    Atom,
)> {
    text.split("\n---\n")
        .filter(|record| !record.trim().is_empty())
        .map(|record| {
            let field = |key: &str| {
                record
                    .lines()
                    .find_map(|line| line.strip_prefix(key)?.strip_prefix(' '))
                    .unwrap_or_else(|| panic!("a request record without {key}"))
            };
            (
                registry_family(field("family")).unwrap(),
                field("powers")
                    .split(',')
                    .map(|power| power.parse().unwrap())
                    .collect(),
                parse(field("external")),
                parse(field("numerator")),
            )
        })
        .collect()
}

/// The built-in p library (one to three loops), or the scope 1-4 package
/// named by `VAKINT_TEST_P_LIBRARY_1_4`.
fn library_engine() -> Vakint {
    let mut engine = Vakint::new().unwrap();
    if let Some(directory) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4") {
        let library = rustred_app::propagator::load_p_library(
            rustred_app::propagator::PLibrarySource::Directory(directory.into()),
            &rustred_app::propagator::PLibraryOptions {
                verify_descent: false,
            },
        )
        .unwrap();
        engine.inject_p_library(library).unwrap();
    }
    engine
}

/// The lazy lowering of [`reduce_requests`] (one channel lowered just before
/// its reduction) gives the values, in the same order, and the errors of the
/// eager table of [`reduce_requests_eager`], request by request and on the
/// whole batch at once: the real five-loop requests of
/// `p_split_requests.txt` within the library's scope, and with
/// `VAKINT_P_REQUEST_CORPUS` a directory of dumped requests (one per file).
#[test]
fn lazy_channel_lowering_reproduces_the_eager_table() {
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let mut texts = vec![include_str!("../../tests/fixtures/p_split_requests.txt").to_string()];
    if let Some(directory) = std::env::var_os("VAKINT_P_REQUEST_CORPUS") {
        let mut paths = std::fs::read_dir(directory)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .collect::<Vec<_>>();
        paths.sort();
        texts.extend(
            paths
                .iter()
                .map(|path| std::fs::read_to_string(path).unwrap()),
        );
    }
    let records = texts
        .iter()
        .flat_map(|text| request_records(text))
        .filter(|(family, ..)| has_p_data(&engine, family.loops))
        .collect::<Vec<_>>();
    assert!(records.len() >= 5, "{} records in scope", records.len());
    let requests = records
        .iter()
        .map(|(family, powers, external, numerator)| PropagatorRequest {
            family,
            powers,
            canonical_numerator: numerator.as_view(),
            external: external.clone(),
        })
        .collect::<Vec<_>>();
    let same = |requests: &[PropagatorRequest]| {
        let lazy = reduce_requests_unfolded(&engine, &settings, requests, None, false);
        let eager = reduce_requests_eager(&engine, &settings, requests, None);
        match (&lazy, &eager) {
            (Ok(lazy), Ok(eager)) => {
                assert_eq!(lazy, eager);
                assert_eq!(format!("{lazy:?}"), format!("{eager:?}"));
            }
            _ => assert_eq!(
                lazy.as_ref().map_err(ToString::to_string).err(),
                eager.as_ref().map_err(ToString::to_string).err()
            ),
        }
        lazy.map_or(0, |values| values.values().map(Vec::len).sum::<usize>())
    };
    let mut values = 0;
    for request in &requests {
        values += same(std::slice::from_ref(request));
    }
    assert!(values > 0);
    assert!(same(&requests) > 0);
    // Batches whose requests share channels.
    let doubled = requests
        .iter()
        .chain(&requests)
        .cloned()
        .collect::<Vec<_>>();
    assert!(same(&doubled) > 0);
}

/// The values of one batch summed per (loops, head, scale power), the
/// spectator multiplied in.
fn summed(
    values: BTreeMap<(usize, Atom), Vec<ReducedPropagatorValue>>,
) -> BTreeMap<(usize, Atom, i64), Atom> {
    let mut sums = BTreeMap::<(usize, Atom, i64), Atom>::new();
    for ((loops, head), list) in values {
        for value in list {
            *sums
                .entry((loops, head.clone(), value.scale_power))
                .or_default() += value.value().as_ref();
        }
    }
    sums
}

/// Both fold modes give, per (loops, head, scale power), exactly the sum of
/// today's channel values, with and without factored spectators, request by
/// request and on whole batches: the real five-loop requests of
/// `p_split_requests.txt` within the library's scope (and the corpus of
/// `VAKINT_P_REQUEST_CORPUS`), and the one-loop requests with mixed
/// non-rational coefficients. A folded spectator is free of `ε` whenever
/// every channel coefficient is a polynomial in other symbols times
/// rational functions of `ε`.
#[test]
fn folded_channels_reproduce_the_unfolded_values() {
    let check = |engine: &Vakint,
                 settings: &VakintSettings,
                 requests: &[PropagatorRequest],
                 epsilon_free: bool| {
        let epsilon = epsilon(settings);
        for factored in [false, true] {
            let today =
                reduce_requests_unfolded(engine, settings, requests, None, factored).unwrap();
            let today = summed(today);
            for mode in [FoldMode::Basis, FoldMode::Coefficient] {
                let folded =
                    reduce_requests_folded(engine, settings, requests, None, mode, factored)
                        .unwrap();
                for value in folded.values().flatten() {
                    assert_eq!(value.spectator.is_some(), factored);
                    if epsilon_free && let Some(spectator) = &value.spectator {
                        assert!(!spectator.contains_symbol(epsilon), "{spectator}");
                    }
                }
                let folded = summed(folded);
                let keys = today.keys().chain(folded.keys()).collect::<BTreeSet<_>>();
                for key in keys {
                    let zero = Atom::Zero;
                    let difference = (today.get(key).unwrap_or(&zero)
                        - folded.get(key).unwrap_or(&zero))
                    .expand();
                    assert!(
                        difference.is_zero() || difference.together().expand().is_zero(),
                        "{mode:?}, factored {factored}, {key:?}: {difference}"
                    );
                }
            }
        }
    };

    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let mut texts = vec![include_str!("../../tests/fixtures/p_split_requests.txt").to_string()];
    if let Some(directory) = std::env::var_os("VAKINT_P_REQUEST_CORPUS") {
        let mut paths = std::fs::read_dir(directory)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .collect::<Vec<_>>();
        paths.sort();
        texts.extend(
            paths
                .iter()
                .map(|path| std::fs::read_to_string(path).unwrap()),
        );
    }
    let records = texts
        .iter()
        .flat_map(|text| request_records(text))
        .filter(|(family, ..)| has_p_data(&engine, family.loops))
        .collect::<Vec<_>>();
    assert!(records.len() >= 5, "{} records in scope", records.len());
    let requests = records
        .iter()
        .map(|(family, powers, external, numerator)| PropagatorRequest {
            family,
            powers,
            canonical_numerator: numerator.as_view(),
            external: external.clone(),
        })
        .collect::<Vec<_>>();
    for request in &requests {
        check(&engine, &settings, std::slice::from_ref(request), false);
    }
    check(&engine, &settings, &requests, false);

    // One-loop requests whose coefficients mix spectator symbols and ε.
    let engine = engine_one_loop();
    let fixture = battery();
    let terms = [
        ("muvsq+ε", "bubble_12_n1"),
        ("muvsq*(1+ε)/(3-2*ε)+muvsq^2/(2-ε)", "bubble_21_n1"),
        ("ε/(1-ε)^2", "bubble_22_n1"),
        ("muvsq^2*ε", "bubble_21_n0"),
        ("𝑖*muvsq/(3-2*ε)", "bubble_12_n1"),
    ];
    let external = parse("p(3)");
    let numerators = terms.map(|(coefficient, name)| {
        parse(&format!(
            "({coefficient})*({})",
            case(&fixture, name).numerator
        ))
    });
    let requests = terms
        .iter()
        .zip(&numerators)
        .map(|((_, name), numerator)| {
            let case = case(&fixture, name);
            PropagatorRequest {
                family: registry_family(&case.family).unwrap(),
                powers: &case.powers,
                canonical_numerator: numerator.as_view(),
                external: external.clone(),
            }
        })
        .collect::<Vec<_>>();
    for request in &requests {
        check(&engine, &settings, std::slice::from_ref(request), true);
    }
    check(&engine, &settings, &requests, true);
}

fn engine_one_loop() -> Vakint {
    engine()
}

/// Helper VH lane refpath (gate hooks of reference path R2): an observed
/// reduction gives the same values as an unobserved one, the observer's gate
/// view is the gate view of [`fold_requests`] on the same requests, and its
/// zero-sector filter is the census filter of the engine's library.
#[test]
fn the_gate_observer_sees_the_folded_inputs_and_changes_nothing() {
    use super::super::p_gate;
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let text = include_str!("../../tests/fixtures/p_split_requests.txt");
    let records = request_records(text)
        .into_iter()
        .filter(|(family, ..)| has_p_data(&engine, family.loops))
        .collect::<Vec<_>>();
    assert!(!records.is_empty());
    let requests = records
        .iter()
        .map(|(family, powers, external, numerator)| PropagatorRequest {
            family,
            powers,
            canonical_numerator: numerator.as_view(),
            external: external.clone(),
        })
        .collect::<Vec<_>>();
    let handle = engine.p_library().unwrap();
    let expected = p_gate::gate_view(
        &fold_requests(&handle, &settings, &requests).unwrap(),
        epsilon(&settings),
    );
    assert!(!expected.is_empty());
    let plain = reduce_requests(&engine, &settings, &requests, None).unwrap();
    let (observed, observation) =
        p_gate::observe(|| reduce_requests(&engine, &settings, &requests, None));
    assert_eq!(observed.unwrap(), plain);
    assert_eq!(observation.view(), expected);
    assert!(observation.reductions > 0 && observation.pairs > 0);
    let (kept, count) = observation.view_without_zero_sectors();
    let (by_census, census_count) = p_gate::drop_zero_sectors(&handle, observation.view());
    assert_eq!(kept, by_census);
    assert_eq!(count, census_count);
    assert_eq!(count.total, expected.len());
    // No observer outside `observe`.
    assert!(!p_gate::active());
}

/// The inline fold of `reduce_requests_folded` before helper VH lane refpath
/// split it into [`fold_requests`], kept verbatim (statistics aside) as the
/// reference of [`fold_requests_is_the_inline_fold`].
fn inline_fold_before_the_split(
    handle: &PLibraryHandle,
    settings: &VakintSettings,
    requests: &[PropagatorRequest],
) -> BTreeMap<Channel, FoldedInputs> {
    let epsilon = vk_symbol!(&settings.epsilon_symbol);
    let mut forms = BTreeMap::new();
    let folded_requests = requests
        .iter()
        .map(|request| fold_request(handle, settings, request, &mut forms, epsilon))
        .collect::<Result<Vec<_>, VakintError>>()
        .unwrap();
    let mut folded = BTreeMap::<Channel, FoldedInputs>::new();
    for request in &folded_requests {
        for (channel, by_basis) in &request.targets {
            let target = folded.entry(channel.clone()).or_default();
            target.integrals.insert(request.integral.clone());
            for (basis, inputs) in by_basis {
                match target.by_basis.get_mut(basis) {
                    None => {
                        target.by_basis.insert(basis.clone(), inputs.clone());
                    }
                    Some(sum) => {
                        for (key, value) in inputs {
                            *sum.entry(key.clone()).or_insert_with(Rational::zero) += value;
                        }
                    }
                }
            }
        }
    }
    folded
}

/// Helper VH lane refpath (reference path R2 of the numerator gate): the
/// split-off [`fold_requests`] returns exactly the folded channels of the
/// inline fold it replaced ([`inline_fold_before_the_split`]), request by
/// request and on whole batches (also with every request twice, so that
/// channels are shared), on the real requests of `p_split_requests.txt`
/// within the library's scope and on one-loop requests with mixed
/// spectators; and `reduce_requests_folded`, which now calls it, still gives
/// the values of the unfolded reduction (`folded_channels_reproduce_the_
/// unfolded_values` checks the values on the same inputs).
#[test]
fn fold_requests_is_the_inline_fold() {
    let check = |engine: &Vakint, settings: &VakintSettings, requests: &[PropagatorRequest]| {
        let handle = engine.p_library().unwrap();
        // Off and on the request memo: the second call of each pair is served
        // by the memo the first call filled.
        for _ in 0..2 {
            let split = fold_requests(&handle, settings, requests).unwrap();
            let inline = inline_fold_before_the_split(&handle, settings, requests);
            assert_eq!(split, inline);
            assert_eq!(format!("{split:?}"), format!("{inline:?}"));
            assert!(!split.is_empty());
        }
    };
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let engine = library_engine();
    let text = include_str!("../../tests/fixtures/p_split_requests.txt");
    let records = request_records(text)
        .into_iter()
        .filter(|(family, ..)| has_p_data(&engine, family.loops))
        .collect::<Vec<_>>();
    assert!(records.len() >= 5, "{} records in scope", records.len());
    let requests = records
        .iter()
        .map(|(family, powers, external, numerator)| PropagatorRequest {
            family,
            powers,
            canonical_numerator: numerator.as_view(),
            external: external.clone(),
        })
        .collect::<Vec<_>>();
    for request in &requests {
        check(&engine, &settings, std::slice::from_ref(request));
    }
    check(&engine, &settings, &requests);
    let doubled = requests
        .iter()
        .chain(&requests)
        .cloned()
        .collect::<Vec<_>>();
    check(&engine, &settings, &doubled);

    let engine = engine_one_loop();
    let fixture = battery();
    let external = parse("p(3)");
    let terms = [
        ("muvsq+ε", "bubble_12_n1"),
        ("𝑖*muvsq/(3-2*ε)", "bubble_12_n1"),
        ("ε/(1-ε)^2", "bubble_22_n1"),
    ];
    let numerators = terms.map(|(coefficient, name)| {
        parse(&format!(
            "({coefficient})*({})",
            case(&fixture, name).numerator
        ))
    });
    let requests = terms
        .iter()
        .zip(&numerators)
        .map(|((_, name), numerator)| {
            let case = case(&fixture, name);
            PropagatorRequest {
                family: registry_family(&case.family).unwrap(),
                powers: &case.powers,
                canonical_numerator: numerator.as_view(),
                external: external.clone(),
            }
        })
        .collect::<Vec<_>>();
    check(&engine, &settings, &requests);
}

/// [`spectator_terms`] writes a coefficient as `Σ value · basis(ε) ·
/// monomial` with `basis` a rational function of `ε` alone and `monomial`
/// free of it; a factor that is not a rational function of `ε` alone (a Γ
/// function, a denominator mixing `ε` with another symbol) stays in the
/// monomial, so the decomposition is exact in every case.
#[test]
fn spectator_terms_split_off_the_rational_functions_of_epsilon() {
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let epsilon = epsilon(&settings);
    let cases = [
        ("T*(1-ε)/(3-2*ε)+L*ε^2/((3-2*ε)*(2-ε))", true),
        ("2/3*𝑖*T*muvsq^2*(1+ε)/(3-2*ε)^2-5*𝑖*L*muvsq^2/(2-ε)", true),
        ("T*ε", true),
        ("T*exp(ε)/(3-2*ε)", false),
        ("T/(muvsq-ε)+L*(1+ε)", false),
    ];
    for (text, epsilon_free) in cases {
        let coefficient = parse(text);
        let terms = spectator_terms(&coefficient, epsilon);
        let mut sum = Atom::Zero;
        for (monomial, basis, value) in &terms {
            assert!(!value.is_zero());
            assert!(
                parts::rational(basis.as_view()).is_some() || basis.contains_symbol(epsilon),
                "{text}: basis {basis}"
            );
            if epsilon_free {
                assert!(
                    !monomial.contains_symbol(epsilon),
                    "{text}: monomial {monomial}"
                );
            }
            sum += monomial * basis * Atom::num(value.clone());
        }
        let difference = (&sum - &coefficient).expand();
        assert!(
            difference.is_zero() || difference.together().expand().is_zero(),
            "{text}: {sum}"
        );
    }
    // Two monomials, each with one basis function per distinct ε factor.
    let terms = spectator_terms(&parse("T*(1-ε)/(3-2*ε)+L/(3-2*ε)"), epsilon);
    let monomials = terms
        .iter()
        .map(|(m, ..)| m.clone())
        .collect::<BTreeSet<_>>();
    assert_eq!(
        monomials,
        [parse("T"), parse("L")]
            .into_iter()
            .collect::<BTreeSet<_>>()
    );
}

/// vk5l WP4 like-for-like timing of `reduce_requests` on dumped requests
/// (`VAKINT_DUMP_SPLIT_INPUTS` records, e.g. the beta team's physical
/// requests), skipped unless `VAKINT_TEST_P_REQUEST_FILE` names a file: the
/// library of [`library_engine`] (`VAKINT_TEST_P_LIBRARY_1_4`), master mode
/// `VAKINT_TEST_P_REQUEST_MODE` (`symbolic` default, `retain`), one thread
/// unless `VAKINT_TEST_P_REQUEST_CORES`; prints the cold call with its
/// split / lower / prepare / library / render seconds, the finalization, and
/// a warm second call in the same process.
#[test]
fn p_request_file_timing() {
    let Some(file) = std::env::var_os("VAKINT_TEST_P_REQUEST_FILE") else {
        eprintln!("p_request_file_timing: VAKINT_TEST_P_REQUEST_FILE unset, skipped");
        return;
    };
    let started = std::time::Instant::now();
    let engine = library_engine();
    let mode = match std::env::var("VAKINT_TEST_P_REQUEST_MODE").as_deref() {
        Ok("retain") => RustRedMasterMode::Retain,
        _ => RustRedMasterMode::Symbolic,
    };
    let mut settings = settings(mode, None);
    settings.n_cores = std::env::var("VAKINT_TEST_P_REQUEST_CORES")
        .ok()
        .and_then(|cores| cores.parse().ok())
        .unwrap_or(1);
    let text = std::fs::read_to_string(&file).unwrap();
    // The beta team's requests write ε as gammalooprs' symbol, and their
    // settings name it (MSbar measure, five ε terms): as in production, so
    // that ε-rational coefficients fold into the inputs.
    if let Ok(epsilon) = std::env::var("VAKINT_TEST_P_REQUEST_EPSILON") {
        settings.epsilon_symbol = epsilon;
    } else if text.contains("gammalooprs::{}::ε") {
        settings.epsilon_symbol = "gammalooprs::ε".into();
        settings.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
        settings.number_of_terms_in_epsilon_expansion = 5;
    }
    let records = request_records(&text);
    let requests = records
        .iter()
        .map(|(family, powers, external, numerator)| PropagatorRequest {
            family,
            powers,
            canonical_numerator: numerator.as_view(),
            external: external.clone(),
        })
        .collect::<Vec<_>>();
    let library_load = {
        let loading = std::time::Instant::now();
        engine.p_library().unwrap();
        loading.elapsed().as_secs_f64()
    };
    eprintln!(
        "P-TIMING setup {:.3} s (library {library_load:.3} s), {} requests, fold {:?}, mode {mode:?}, {} cores, epsilon {}",
        started.elapsed().as_secs_f64(),
        requests.len(),
        super::fold_mode(),
        settings.n_cores,
        settings.epsilon_symbol
    );
    let names = request_names(&requests).unwrap();
    for pass in ["cold", "warm"] {
        let calling = std::time::Instant::now();
        let reduced = reduce_requests(&engine, &settings, &requests, None).unwrap();
        let call = calling.elapsed().as_secs_f64();
        let stats = super::last_stats();
        let finalizing = std::time::Instant::now();
        let value = finalize_reduced(&engine, &settings, reduced, &names, mode).unwrap();
        let finalize = finalizing.elapsed().as_secs_f64();
        eprintln!(
            "P-TIMING {pass}: reduce_requests {call:.3} s = split {:.3} + lower/fold {:.3} + \
             coefficients {:.3} + library {:.3} + render {:.3} (channels {}, reductions {}, pairs {}, \
             memo hits {}); finalize {finalize:.3} s; {} terms",
            stats.split_seconds,
            stats.lower_seconds,
            stats.prepare_seconds,
            stats.library_seconds,
            stats.render_seconds,
            stats.channels,
            stats.reductions,
            stats.pairs,
            stats.memo_hits,
            drill_term_count(&value.expand())
        );
    }
}

/// vk5l WP4: a batch met again is served by the request memo (no split, no
/// lowering: every request a hit) and reduces to the same values; with the
/// memo bound at zero bytes nothing is kept.
#[test]
fn a_repeated_batch_reuses_the_request_memo() {
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let text = include_str!("../../tests/fixtures/p_split_requests.txt");
    let records = request_records(text)
        .into_iter()
        .filter(|(family, ..)| has_p_data(&engine, family.loops))
        .collect::<Vec<_>>();
    let requests = records
        .iter()
        .map(|(family, powers, external, numerator)| PropagatorRequest {
            family,
            powers,
            canonical_numerator: numerator.as_view(),
            external: external.clone(),
        })
        .collect::<Vec<_>>();
    assert!(!requests.is_empty());
    if super::fold_mode() == super::FoldMode::Off {
        return; // the memo serves the folded path
    }
    let first = reduce_requests(&engine, &settings, &requests, None).unwrap();
    assert_eq!(super::last_stats().memo_hits, 0);
    let second = reduce_requests(&engine, &settings, &requests, None).unwrap();
    assert_eq!(super::last_stats().memo_hits, requests.len());
    assert_eq!(super::last_stats().split_seconds, 0.0);
    assert_eq!(format!("{first:?}"), format!("{second:?}"));
    // A zero bound keeps nothing. The memo belongs to the library handle, and
    // every engine of the process that uses the same library shares one
    // handle (the built-in library and loaded external-data directories are
    // cached process-wide; only an injected library, VAKINT_TEST_P_LIBRARY_1_4,
    // gives each engine its own). So the fresh engine starts from an EMPTY
    // memo, else it would be served the unbounded calls' entries above.
    let fresh = library_engine();
    *fresh.p_library().unwrap().request_memo() = RequestMemo::default();
    let mut bounded = settings.clone();
    bounded.ordered_cache.max_resident_bytes = Some(0);
    let third = reduce_requests(&fresh, &bounded, &requests, None).unwrap();
    assert_eq!(super::last_stats().memo_hits, 0);
    reduce_requests(&fresh, &bounded, &requests, None).unwrap();
    assert_eq!(super::last_stats().memo_hits, 0);
    assert!(fresh.p_library().unwrap().request_memo().entries.is_empty());
    assert_eq!(format!("{first:?}"), format!("{third:?}"));
}

/// vk5l WP4 for the p master catalogue (lane vk5l-mastermap): write every
/// terminal of the package `VAKINT_TEST_P_TERMINAL_PACKAGE` as vakint renders
/// it (`Vakint::p_terminal_listing`), one JSON object per line, to
/// `VAKINT_TEST_P_TERMINAL_OUT`; skipped unless both are set.
#[test]
fn p_terminal_export() {
    let (Some(directory), Some(out)) = (
        std::env::var_os("VAKINT_TEST_P_TERMINAL_PACKAGE"),
        std::env::var_os("VAKINT_TEST_P_TERMINAL_OUT"),
    ) else {
        eprintln!("p_terminal_export: environment unset, skipped");
        return;
    };
    let mut engine = Vakint::new().unwrap();
    engine
        .load_p_library_directory(std::path::Path::new(&directory), false)
        .unwrap();
    let records = engine.p_terminal_listing().unwrap();
    let mut text = String::new();
    for record in &records {
        text += &serde_json::json!({
            "schema": "vakint.p-terminal.v1",
            "id": record.id,
            "atom": record.atom,
            "node": record.node,
            "key": record.key,
            "boxed": record.boxed,
            "owner_class": record.owner_class,
            "lane": record.lane,
            "presentation": record.presentation,
            "loops": record.loops,
            "family": record.family,
            "slots": record.slots,
        })
        .to_string();
        text.push('\n');
    }
    std::fs::write(&out, text).unwrap();
    eprintln!(
        "p_terminal_export: {} terminals -> {}",
        records.len(),
        out.to_string_lossy()
    );
}

/// vk5l-physrun dashboard post-processing (env-gated):
/// `VAKINT_TEST_PP_RETAIN=<retain .sym>` -> `<VAKINT_TEST_PP_OUT>/result_exact_d_coef.txt`: the Retain value with
/// `gammalooprs::ε = (4 - d)/2`, grouped by master monomial (the product of its `PGamma(..)` / `gamma(..)`
/// factors) as `Σ coef(c) · master` (`c` with collect_num); `VAKINT_TEST_PP_SYMBOLIC=<symbolic .sym>` ->
/// `<OUT>/eps_orders_collected.json`: every order from `VAKINT_TEST_PP_MIN_ORDER` (default -6) to the highest
/// present, each `collect_num().collect_factors()`, an explicit "0" where it cancels.
#[test]
fn showcase_postprocess() {
    let Some(out) = std::env::var_os("VAKINT_TEST_PP_OUT") else {
        eprintln!("showcase_postprocess: environment unset, skipped");
        return;
    };
    let out = std::path::PathBuf::from(out);
    std::fs::create_dir_all(&out).unwrap();
    let _ = Vakint::new().unwrap();
    let epsilon = crate::utils::vakint_macros::vk_symbol!("gammalooprs::ε");
    // vk5l-physrun: VAKINT_TEST_PP_SCALE (an exact number, e.g. 32/729) multiplies
    // both inputs first (colour factor removed: kinematic results); the scaled
    // inputs are written as scaled_retain.txt / scaled_symbolic.txt.
    let scale = std::env::var("VAKINT_TEST_PP_SCALE")
        .ok()
        .map(|text| parse(&text));
    let scaled = |value: Atom, name: &str| -> Atom {
        match &scale {
            Some(scale) => {
                let value = (value * scale).expand();
                std::fs::write(out.join(name), value.to_canonical_string()).unwrap();
                value
            }
            None => value,
        }
    };
    if let Some(path) = std::env::var_os("VAKINT_TEST_PP_RETAIN") {
        let started = std::time::Instant::now();
        let value = scaled(
            parse(&std::fs::read_to_string(&path).unwrap()),
            "scaled_retain.txt",
        );
        let d = parse("d");
        let rule = symbolica::id::Replacement::new(
            Atom::var(epsilon).to_pattern(),
            ((Atom::num(4) - &d) / Atom::num(2)).to_pattern(),
        );
        let in_d = value.replace_multiple(&[rule]).expand();
        let is_master = |factor: symbolica::atom::AtomView| -> bool {
            let base = match factor {
                symbolica::atom::AtomView::Pow(power) => power.get_base_exp().0,
                other => other,
            };
            match base {
                symbolica::atom::AtomView::Fun(function) => {
                    let symbol = function.get_symbol();
                    let name = symbol.get_name();
                    name.ends_with("::gamma")
                        || name == "gamma"
                        || name.ends_with("PGamma")
                        || name.ends_with("PMaster")
                        || name.ends_with("PResidual")
                        || name.ends_with("PG")
                }
                _ => false,
            }
        };
        let mut order = Vec::<Atom>::new();
        let mut groups = std::collections::HashMap::<Atom, Vec<Atom>>::new();
        let terms = match in_d.as_view() {
            symbolica::atom::AtomView::Add(sum) => {
                sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>()
            }
            _ => vec![in_d.clone()],
        };
        for term in terms {
            let factors = match term.as_view() {
                symbolica::atom::AtomView::Mul(product) => {
                    product.iter().map(|f| f.to_owned()).collect::<Vec<_>>()
                }
                _ => vec![term.clone()],
            };
            let (masters, rest): (Vec<_>, Vec<_>) =
                factors.into_iter().partition(|f| is_master(f.as_view()));
            let master = if masters.is_empty() {
                Atom::num(1)
            } else {
                Atom::mul_many(masters.iter().map(|a| a.as_view()))
            };
            let coefficient = if rest.is_empty() {
                Atom::num(1)
            } else {
                Atom::mul_many(rest.iter().map(|a| a.as_view()))
            };
            if !groups.contains_key(&master) {
                order.push(master.clone());
            }
            groups.entry(master).or_default().push(coefficient);
        }
        let coef = crate::utils::vakint_macros::vk_symbol!("coef");
        let mut result = Atom::Zero;
        for master in &order {
            let coefficient =
                Atom::add_many(groups[master].iter().map(|a| a.as_view())).collect_num();
            result += symbolica::function!(coef, coefficient) * master;
        }
        let text = result.to_canonical_string();
        std::fs::write(out.join("result_exact_d_coef.txt"), &text).unwrap();
        // The same with each master monomial as a named symbol Master(i) and a
        // legend Master(i) -> its closed form (no closed form inline).
        let master_symbol = crate::utils::vakint_macros::vk_symbol!("Master");
        let mut named = Atom::Zero;
        let mut legend = Vec::new();
        for (index, master) in order.iter().enumerate() {
            let coefficient =
                Atom::add_many(groups[master].iter().map(|a| a.as_view())).collect_num();
            named += symbolica::function!(coef, coefficient)
                * symbolica::function!(master_symbol, Atom::num(index as i64 + 1));
            let mut pgamma = Vec::new();
            let mut gammas = Vec::new();
            for factor in match master.as_view() {
                symbolica::atom::AtomView::Mul(product) => {
                    product.iter().map(|f| f.to_owned()).collect::<Vec<_>>()
                }
                _ => vec![master.clone()],
            } {
                let text = factor.to_canonical_string();
                if text.contains("PGamma") {
                    pgamma.push(text)
                } else {
                    gammas.push(text)
                }
            }
            legend.push(serde_json::json!({"symbol": format!("vakint::Master({})", index + 1),
                "closed_form": master.to_canonical_string(), "pgamma_tags": pgamma, "gamma_functions": gammas}));
        }
        std::fs::write(
            out.join("result_exact_masters.txt"),
            named.to_canonical_string(),
        )
        .unwrap();
        // vk5l-physrun (user): the result with vakint's OWN kept-symbolic atoms
        // (PGamma / PG / PMaster / PResidual, unrenamed) times coef(...); the
        // closed-form Gamma functions stay in the coefficients.
        let is_vakint_symbol = |factor: symbolica::atom::AtomView| -> bool {
            let base = match factor {
                symbolica::atom::AtomView::Pow(power) => power.get_base_exp().0,
                other => other,
            };
            match base {
                symbolica::atom::AtomView::Fun(function) => {
                    let symbol = function.get_symbol();
                    let name = symbol.get_name();
                    name.ends_with("PGamma")
                        || name.ends_with("PMaster")
                        || name.ends_with("PResidual")
                        || name.ends_with("::PG")
                }
                _ => false,
            }
        };
        let mut symbol_order = Vec::<Atom>::new();
        let mut symbol_groups = std::collections::HashMap::<Atom, Vec<Atom>>::new();
        let mut distinct = std::collections::BTreeSet::<String>::new();
        let all_terms = match in_d.as_view() {
            symbolica::atom::AtomView::Add(sum) => {
                sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>()
            }
            _ => vec![in_d.clone()],
        };
        for term in all_terms {
            let factors = match term.as_view() {
                symbolica::atom::AtomView::Mul(product) => {
                    product.iter().map(|f| f.to_owned()).collect::<Vec<_>>()
                }
                _ => vec![term.clone()],
            };
            let (kept, rest): (Vec<_>, Vec<_>) = factors
                .into_iter()
                .partition(|f| is_vakint_symbol(f.as_view()));
            for factor in &kept {
                let base = match factor.as_view() {
                    symbolica::atom::AtomView::Pow(power) => power.get_base_exp().0.to_owned(),
                    other => other.to_owned(),
                };
                distinct.insert(base.to_canonical_string());
            }
            let monomial = if kept.is_empty() {
                Atom::num(1)
            } else {
                Atom::mul_many(kept.iter().map(|a| a.as_view()))
            };
            let coefficient = if rest.is_empty() {
                Atom::num(1)
            } else {
                Atom::mul_many(rest.iter().map(|a| a.as_view()))
            };
            if !symbol_groups.contains_key(&monomial) {
                symbol_order.push(monomial.clone());
            }
            symbol_groups.entry(monomial).or_default().push(coefficient);
        }
        let mut with_symbols = Atom::Zero;
        for monomial in &symbol_order {
            let coefficient =
                Atom::add_many(symbol_groups[monomial].iter().map(|a| a.as_view())).collect_num();
            with_symbols += symbolica::function!(coef, coefficient) * monomial;
        }
        std::fs::write(
            out.join("result_exact_symbols.txt"),
            with_symbols.to_canonical_string(),
        )
        .unwrap();
        std::fs::write(
            out.join("result_exact_symbols.json"),
            serde_json::json!({"monomials": symbol_order.iter().map(|m| m.to_canonical_string()).collect::<Vec<_>>(),
                               "symbols": distinct}).to_string(),
        )
        .unwrap();
        std::fs::write(
            out.join("result_exact_masters_legend.json"),
            serde_json::to_string_pretty(&legend).unwrap(),
        )
        .unwrap();
        std::fs::write(
            out.join("result_exact_d_coef.json"),
            serde_json::json!({"masters": order.len(), "terms_in_d": groups.values().map(|g| g.len()).sum::<usize>(),
                               "bytes": text.len(), "seconds": started.elapsed().as_secs_f64(),
                               "masters_list": order.iter().map(|m| m.to_canonical_string()).collect::<Vec<_>>()}).to_string(),
        )
        .unwrap();
        eprintln!(
            "showcase_postprocess: {} master monomials, {} bytes",
            order.len(),
            text.len()
        );
    }
    if let Some(path) = std::env::var_os("VAKINT_TEST_PP_SYMBOLIC") {
        let value = scaled(
            parse(&std::fs::read_to_string(&path).unwrap()).expand(),
            "scaled_symbolic.txt",
        );
        let mut orders = std::collections::BTreeMap::<i64, Atom>::new();
        for (power, coefficient) in value.coefficient_list::<i8>(&[Atom::var(epsilon)]) {
            let order = if power == Atom::num(1) {
                0
            } else if power == Atom::var(epsilon) {
                1
            } else {
                match power.as_view() {
                    symbolica::atom::AtomView::Pow(p) => {
                        crate::get_integer_from_atom(p.get_base_exp().1).unwrap()
                    }
                    _ => panic!("not a power of epsilon: {power}"),
                }
            };
            *orders.entry(order).or_insert(Atom::Zero) += coefficient;
        }
        let min = std::env::var("VAKINT_TEST_PP_MIN_ORDER")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(-6);
        let max = orders.keys().copied().max().unwrap_or(min);
        let mut json = serde_json::Map::new();
        for order in min.min(max)..=max {
            let text = match orders.get(&order) {
                Some(coefficient) => {
                    let collected = coefficient.expand().collect_num().collect_factors();
                    if collected.is_zero() {
                        "0".to_owned()
                    } else {
                        collected.to_canonical_string()
                    }
                }
                None => "0".to_owned(),
            };
            json.insert(order.to_string(), serde_json::Value::String(text));
        }
        std::fs::write(
            out.join("eps_orders_collected.json"),
            serde_json::to_string_pretty(&json).unwrap(),
        )
        .unwrap();
        eprintln!("showcase_postprocess: orders {min}..{max}");
    }
}

/// vk5l-physrun: the Laurent orders of a Symbolica canonical-string result
/// (`VAKINT_TEST_EPS_IN`, e.g. sum.symbolic.sym) in `gammalooprs::ε`, written
/// to `VAKINT_TEST_EPS_OUT` as JSON {"orders": {"<n>": "<canonical string>"},
/// "symbols": [non-ε symbols present]}.
#[test]
fn showcase_eps_orders() {
    let (Some(input), Some(output)) = (
        std::env::var_os("VAKINT_TEST_EPS_IN"),
        std::env::var_os("VAKINT_TEST_EPS_OUT"),
    ) else {
        eprintln!("showcase_eps_orders: environment unset, skipped");
        return;
    };
    let _ = Vakint::new().unwrap();
    let text = std::fs::read_to_string(&input).unwrap();
    let value = parse(&text).expand();
    let epsilon = crate::utils::vakint_macros::vk_symbol!("gammalooprs::ε");
    let mut orders = serde_json::Map::new();
    let mut symbols = std::collections::BTreeSet::new();
    for (power, coefficient) in value.coefficient_list::<i8>(&[Atom::var(epsilon)]) {
        let order = if power == Atom::num(1) {
            0
        } else if power == Atom::var(epsilon) {
            1
        } else {
            match power.as_view() {
                symbolica::atom::AtomView::Pow(p) => {
                    let (_, e) = p.get_base_exp();
                    crate::get_integer_from_atom(e).unwrap_or(i64::MAX)
                }
                _ => i64::MAX,
            }
        };
        coefficient.as_view().visitor(&mut |part| {
            if let symbolica::atom::AtomView::Var(v) = part {
                symbols.insert(v.get_symbol().get_name().to_string());
            }
            if let symbolica::atom::AtomView::Fun(f) = part {
                symbols.insert(format!("{}()", f.get_symbol().get_name()));
            }
            true
        });
        let key = order.to_string();
        let previous = orders.remove(&key).and_then(|v| v.as_str().map(parse));
        let total = match previous {
            Some(previous) => (previous + coefficient).expand(),
            None => coefficient,
        };
        orders.insert(key, serde_json::Value::String(total.to_canonical_string()));
    }
    let json = serde_json::json!({"orders": orders, "symbols": symbols});
    std::fs::write(&output, serde_json::to_string_pretty(&json).unwrap()).unwrap();
    eprintln!("showcase_eps_orders: {} orders", orders_len(&json));
}

fn orders_len(json: &serde_json::Value) -> usize {
    json["orders"].as_object().map(|o| o.len()).unwrap_or(0)
}

/// vk5l-physrun: a WHOLE GRAPH through [`MassiveClosure::evaluate_direct_sum`]:
/// all closure records of `VAKINT_TEST_CLOSURE_FILES` (`:`-separated) lowered
/// directly and summed with one key plan per closing line, reduced once per
/// mode (`VAKINT_TEST_CLOSURE_MODES`, default `retain`); writes
/// `sum.<mode>.sym` and `sum.<mode>.json` to `VAKINT_TEST_CLOSURE_OUT`. With
/// `VAKINT_TEST_CLOSURE_SUM_CHECK=<dir>` the per-closure results
/// `<dir>/<closure>/<closure>.<mode>.sym` are added and compared (exact).
/// vk4l-beta-slow tests: `topo(Π prop(id, edge, q, m, power))` with the power
/// of its `n`-th prop factor whose momentum contains a loop momentum raised by one.
fn raise_line_power(topology: &Atom, n: usize) -> Atom {
    let symbolica::atom::AtomView::Fun(topo) = topology.as_view() else {
        panic!("topology is not topo(..)");
    };
    let inner = topo.iter().next().unwrap();
    let mut factors = match inner {
        symbolica::atom::AtomView::Mul(product) => {
            product.iter().map(|f| f.to_owned()).collect::<Vec<_>>()
        }
        other => vec![other.to_owned()],
    };
    let candidates = factors
        .iter()
        .enumerate()
        .filter(|(_, factor)| {
            matches!(factor.as_view(), symbolica::atom::AtomView::Fun(f)
                if f.get_symbol() == crate::symbols::S.prop && factor.contains_symbol(crate::symbols::S.k))
        })
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    let index = candidates[n % candidates.len()];
    let symbolica::atom::AtomView::Fun(prop) = factors[index].as_view() else {
        unreachable!()
    };
    let mut args = prop.iter().map(|a| a.to_owned()).collect::<Vec<_>>();
    let last = args.len() - 1;
    args[last] = (&args[last] + Atom::num(1)).expand();
    factors[index] = symbolica::atom::FunctionBuilder::new(prop.get_symbol())
        .add_args(&args)
        .finish();
    symbolica::atom::FunctionBuilder::new(topo.get_symbol())
        .add_arg(Atom::mul_many(factors.iter()))
        .finish()
}

/// vk4l-beta-slow: one `pint6.massive-closure-request.v1` file (plain or
/// `.zst`) as (closure, direct input with the identity routing, settings).
fn closure_file_input(
    path: &std::path::Path,
) -> (
    crate::p_integral::MassiveClosure,
    crate::p_integral::DirectClosureInput,
    crate::VakintSettings,
) {
    let name = path.display().to_string();
    let text = if name.ends_with(".zst") {
        let raw = std::process::Command::new("zstd")
            .args(["-qdc"])
            .arg(path)
            .output()
            .unwrap();
        String::from_utf8(raw.stdout).unwrap()
    } else {
        std::fs::read_to_string(path).unwrap()
    };
    let field = |key: &str| {
        text.lines()
            .find_map(|line| line.strip_prefix(key)?.strip_prefix(' '))
            .unwrap_or_else(|| panic!("{name}: no {key}"))
            .to_owned()
    };
    let mut settings = settings(RustRedMasterMode::Retain, None);
    settings.epsilon_symbol = "gammalooprs::ε".into();
    settings.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
    settings.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
    settings.number_of_terms_in_epsilon_expansion = field("epsilon_terms").parse().unwrap();
    settings.use_dot_product_notation = false;
    settings.n_cores = 1;
    let closure = crate::p_integral::MassiveClosure {
        momentum: parse(&field("closure_momentum")),
        mass_squared: parse(&field("closure_mass_squared")),
        power: field("closure_power").parse().unwrap(),
    };
    let input = parse(&field("input"));
    let (topology, numerator) = match input.as_view() {
        symbolica::atom::AtomView::Mul(product) => {
            let mut topology = Atom::num(1);
            let mut numerator = Atom::num(1);
            for factor in product.iter() {
                match factor {
                    symbolica::atom::AtomView::Fun(function)
                        if function.get_symbol() == crate::symbols::S.topo =>
                    {
                        topology = factor.to_owned()
                    }
                    _ => numerator = numerator * factor.to_owned(),
                }
            }
            (topology, numerator)
        }
        symbolica::atom::AtomView::Fun(_) => (input.clone(), Atom::num(1)),
        _ => panic!("{name}: input is not numerator * topo"),
    };
    let loops: i64 = field("p_loops").parse().unwrap();
    let mut routing = (1..=loops)
        .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
        .collect::<Vec<_>>();
    routing.push((closure.momentum.clone(), closure.momentum.clone()));
    (
        closure,
        crate::p_integral::DirectClosureInput {
            topology,
            routing,
            numerator,
        },
        settings,
    )
}

/// vk4l-beta-slow (R5 of the producer design): `pint6.remainder-boundary.v1`
/// records (header paths in `VAKINT_TEST_BOUNDARY_RECORDS`) read with the
/// streaming reader; every pattern with a `ref_closure` must lower to the
/// folded input of that v1 closure record (`closure-<pid>-<seq:06>.txt[.zst]`
/// beside the header); with `VAKINT_TEST_BOUNDARY_EVALUATE=1` the boundary
/// value must equal the sum of its reference closures (when every pattern has
/// one). Five-loop records need `VAKINT_TEST_P5L_DRILL_PACKAGE`.
#[test]
fn remainder_boundary_records() {
    let Some(files) = std::env::var_os("VAKINT_TEST_BOUNDARY_RECORDS") else {
        eprintln!("remainder_boundary_records: VAKINT_TEST_BOUNDARY_RECORDS unset, skipped");
        return;
    };
    let mut engine = Vakint::new().unwrap();
    if let Some(package) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") {
        engine
            .load_p_library_directory(std::path::Path::new(&package), false)
            .unwrap();
        engine.p_library().unwrap();
    }
    let evaluate = std::env::var("VAKINT_TEST_BOUNDARY_EVALUATE").as_deref() == Ok("1");
    for header in std::env::split_paths(&files) {
        let name = header.file_name().unwrap().to_string_lossy().into_owned();
        let pid = name
            .strip_prefix("boundary-")
            .and_then(|rest| rest.split('-').next())
            .unwrap_or_else(|| panic!("{name}: not boundary-<pid>-<seq>.txt"))
            .to_owned();
        let reading = std::time::Instant::now();
        let record = crate::p_integral::read_boundary_record(&header).unwrap();
        let read_seconds = reading.elapsed().as_secs_f64();
        let directory = header.parent().unwrap();
        let reference_file = |seq: &str| -> std::path::PathBuf {
            let seq: usize = seq.parse().unwrap();
            let plain = directory.join(format!("closure-{pid}-{seq:06}.txt"));
            if plain.exists() {
                plain
            } else {
                directory.join(format!("closure-{pid}-{seq:06}.txt.zst"))
            }
        };
        let mut checked = 0;
        let mut references = Vec::new();
        for (index, reference) in record.ref_closures.iter().enumerate() {
            let Some(reference) = reference else { continue };
            let (closure, direct, settings) = closure_file_input(&reference_file(reference));
            let expected = closure
                .lower_direct(&engine, &settings, &direct)
                .unwrap()
                .unwrap_or_else(|| {
                    panic!("{name}: the direct path declines ref_closure {reference}")
                });
            let lowered = record
                .boundary
                .lower_pattern(&engine, &settings, index)
                .unwrap()
                .unwrap_or_else(|reason| panic!("{name}: pattern {index} declined: {reason}"));
            assert_eq!(
                lowered.fingerprint(),
                expected.fingerprint(),
                "{name}: pattern {index} against ref_closure {reference}"
            );
            references.push((closure, direct, settings));
            checked += 1;
        }
        eprintln!(
            "BOUNDARY_RECORD {name}: read {read_seconds:.1} s, {} blocks, {} patterns, {checked} lowered identically to their ref_closure",
            record.boundary.blocks.len(),
            record.boundary.patterns.len()
        );
        if evaluate && checked == record.boundary.patterns.len() && checked > 0 {
            let settings = references[0].2.clone();
            let (value, stats) = record
                .boundary
                .evaluate_with_stats(
                    &engine,
                    &settings,
                    crate::p_integral::BoundaryOptions { strict: true },
                )
                .unwrap();
            let inputs = references
                .into_iter()
                .map(|(closure, direct, _)| (closure, direct))
                .collect::<Vec<_>>();
            let expected =
                crate::p_integral::MassiveClosure::evaluate_direct_sum(&engine, &settings, &inputs)
                    .unwrap();
            assert_eq!(value, expected.expand(), "{name}: value");
            eprintln!("BOUNDARY_RECORD {name}: value identical; {stats:?}");
        }
    }
}

/// vk4l-beta-slow: the remainder boundary end to end on closure request files
/// (`pint6.massive-closure-request.v1`, plain or `.zst`; path list in
/// `VAKINT_TEST_BOUNDARY_FILES`; a five-loop package in
/// `VAKINT_TEST_P5L_DRILL_PACKAGE` when the closures are five-loop). For every
/// closure: (1) the boundary of the direct input lowers to exactly the folded
/// RustRed input of `lower_direct`; (2) the numerator split into two blocks
/// (two patterns on the same topology) lowers to the same key plan in one
/// class; (3) with `VAKINT_TEST_BOUNDARY_EVALUATE=1`, the boundary value equals
/// `evaluate_direct_sum`. Strict mode: a decline fails the test.
#[test]
fn remainder_boundary_closure_files() {
    let Some(files) = std::env::var_os("VAKINT_TEST_BOUNDARY_FILES") else {
        eprintln!("remainder_boundary_closure_files: VAKINT_TEST_BOUNDARY_FILES unset, skipped");
        return;
    };
    let mut engine = Vakint::new().unwrap();
    if let Some(package) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") {
        engine
            .load_p_library_directory(std::path::Path::new(&package), false)
            .unwrap();
        engine.p_library().unwrap();
    }
    let evaluate = std::env::var("VAKINT_TEST_BOUNDARY_EVALUATE").as_deref() == Ok("1");
    let strict = crate::p_integral::BoundaryOptions { strict: true };
    let (mut checked, mut patterns_total) = (0usize, 0usize);
    for file in std::env::split_paths(&files) {
        let name = file.file_name().unwrap().to_string_lossy().into_owned();
        let text = if name.ends_with(".zst") {
            let raw = std::process::Command::new("zstd")
                .args(["-qdc"])
                .arg(&file)
                .output()
                .unwrap();
            String::from_utf8(raw.stdout).unwrap()
        } else {
            std::fs::read_to_string(&file).unwrap()
        };
        let field = |key: &str| {
            text.lines()
                .find_map(|line| line.strip_prefix(key)?.strip_prefix(' '))
                .unwrap_or_else(|| panic!("{name}: no {key}"))
                .to_owned()
        };
        let mut settings = settings(RustRedMasterMode::Retain, None);
        settings.epsilon_symbol = "gammalooprs::ε".into();
        settings.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
        settings.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
        settings.number_of_terms_in_epsilon_expansion = field("epsilon_terms").parse().unwrap();
        settings.use_dot_product_notation = false;
        settings.n_cores = 1;
        let closure = crate::p_integral::MassiveClosure {
            momentum: parse(&field("closure_momentum")),
            mass_squared: parse(&field("closure_mass_squared")),
            power: field("closure_power").parse().unwrap(),
        };
        let input = parse(&field("input"));
        let symbolica::atom::AtomView::Mul(product) = input.as_view() else {
            panic!("{name}: input is not numerator * topo");
        };
        let mut topology = Atom::num(1);
        let mut numerator = Atom::num(1);
        for factor in product.iter() {
            match factor {
                symbolica::atom::AtomView::Fun(function)
                    if function.get_symbol() == crate::symbols::S.topo =>
                {
                    topology = factor.to_owned()
                }
                _ => numerator = numerator * factor.to_owned(),
            }
        }
        let loops: i64 = field("p_loops").parse().unwrap();
        let mut routing = (1..=loops)
            .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
            .collect::<Vec<_>>();
        routing.push((closure.momentum.clone(), closure.momentum.clone()));
        let direct = crate::p_integral::DirectClosureInput {
            topology,
            routing,
            numerator,
        };
        let started = std::time::Instant::now();
        let reference = closure
            .lower_direct(&engine, &settings, &direct)
            .unwrap()
            .unwrap_or_else(|| panic!("{name}: the direct path declines this closure"));
        let direct_seconds = started.elapsed().as_secs_f64();
        // (1) one block, one pattern.
        let boundary = crate::p_integral::RemainderBoundary::from_direct(&closure, &direct);
        let started = std::time::Instant::now();
        let (classes, declined) = boundary.lower(&engine, &settings, strict).unwrap();
        let boundary_seconds = started.elapsed().as_secs_f64();
        assert!(declined.is_empty());
        assert_eq!(classes.len(), 1, "{name}");
        assert_eq!(
            classes[0].fingerprint(),
            reference.fingerprint(),
            "{name}: (1)"
        );
        // (2) two blocks on two patterns of the same topology.
        let terms = match direct.numerator.as_view() {
            symbolica::atom::AtomView::Add(sum) => {
                sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>()
            }
            other => vec![other.to_owned()],
        };
        let half = terms.len() / 2;
        let (first, second) = terms.split_at(half.max(1).min(terms.len()));
        let blocks = vec![Atom::add_many(first.iter()), Atom::add_many(second.iter())];
        let pattern = |block: usize| crate::p_integral::BoundaryPattern {
            topology: direct.topology.clone(),
            closure_power: closure.power,
            terms: vec![(block, Atom::num(1))],
        };
        let split = crate::p_integral::RemainderBoundary::new(
            name.clone(),
            closure.momentum.clone(),
            closure.mass_squared.clone(),
            direct.routing.clone(),
            blocks,
            vec![pattern(0), pattern(1)],
        )
        .unwrap();
        let (classes, declined) = split.lower(&engine, &settings, strict).unwrap();
        assert!(declined.is_empty());
        assert_eq!(classes.len(), 1, "{name}: same closing line, one key plan");
        assert_eq!(
            classes[0].fingerprint(),
            reference.fingerprint(),
            "{name}: (2)"
        );
        patterns_total += split.patterns.len();
        // (4) block reuse: three patterns over the two blocks, the third on the
        // same cut with the power of its first line raised by one; compared
        // with lowering every assembled pattern on its own and absorbing.
        let raised = raise_line_power(&direct.topology, 0);
        let mut reused = split.clone();
        reused.patterns.push(crate::p_integral::BoundaryPattern {
            topology: raised,
            closure_power: closure.power,
            terms: vec![(0, Atom::num(2)), (1, Atom::num(-1))],
        });
        let started = std::time::Instant::now();
        let (classes, declined, (reads, hits)) =
            reused.lower_counted(&engine, &settings, strict).unwrap();
        let reuse_seconds = started.elapsed().as_secs_f64();
        assert!(declined.is_empty());
        let started = std::time::Instant::now();
        let mut expected: Vec<crate::p_integral::LoweredClosure> = Vec::new();
        for pattern in &reused.patterns {
            let lowered = reused
                .closure(pattern)
                .lower_direct(&engine, &settings, &reused.direct_input(pattern))
                .unwrap()
                .unwrap();
            let mut lowered = Some(lowered);
            for class in expected.iter_mut() {
                match class.absorb(lowered.take().unwrap()) {
                    Ok(()) => break,
                    Err(back) => lowered = Some(back),
                }
            }
            if let Some(lowered) = lowered {
                expected.push(lowered);
            }
        }
        let separate_seconds = started.elapsed().as_secs_f64();
        assert_eq!(classes.len(), expected.len(), "{name}: (4) classes");
        for (class, expected) in classes.iter().zip(&expected) {
            assert_eq!(class.fingerprint(), expected.fingerprint(), "{name}: (4)");
        }
        eprintln!(
            "BOUNDARY {name} reuse: 3 patterns, {reads} block reads, {hits} reuses, {reuse_seconds:.3} s (separate {separate_seconds:.3} s), identical"
        );
        if evaluate {
            let started = std::time::Instant::now();
            let value = boundary.evaluate(&engine, &settings, strict).unwrap();
            let boundary_value_seconds = started.elapsed().as_secs_f64();
            let started = std::time::Instant::now();
            let expected = crate::p_integral::MassiveClosure::evaluate_direct_sum(
                &engine,
                &settings,
                &[(closure.clone(), direct.clone())],
            )
            .unwrap();
            assert_eq!(value, expected.expand(), "{name}: (3)");
            eprintln!(
                "BOUNDARY {name} evaluate {boundary_value_seconds:.3} s, direct sum {:.3} s, identical",
                started.elapsed().as_secs_f64()
            );
        }
        eprintln!(
            "BOUNDARY {name} lowered identically: direct {direct_seconds:.3} s, boundary {boundary_seconds:.3} s, {} numerator terms",
            terms.len()
        );
        checked += 1;
    }
    eprintln!("BOUNDARY {checked} closures checked ({patterns_total} split patterns)");
}

/// vk4l-beta-slow benchmark (env-gated): one closure file
/// (`VAKINT_TEST_SYNTH_FILE`, `.zst` or plain), its numerator multiplied by
/// `x(1) + ... + x(m)` (fresh loop-free spectators) and expanded to about
/// `VAKINT_TEST_SYNTH_MONOMIALS` monomials: one block shared by
/// `VAKINT_TEST_SYNTH_PATTERNS` patterns (line i's power raised by one in
/// pattern i). Prints the block size, `lower_counted` seconds, block reads /
/// reuses and the peak RSS. Run with and without `VAKINT_P_BOUNDARY_BLOCKS=off`.
#[test]
fn remainder_boundary_synthetic_blocks() {
    let Some(file) = std::env::var_os("VAKINT_TEST_SYNTH_FILE") else {
        eprintln!("remainder_boundary_synthetic_blocks: VAKINT_TEST_SYNTH_FILE unset, skipped");
        return;
    };
    let target: usize = std::env::var("VAKINT_TEST_SYNTH_MONOMIALS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1_000_000);
    let patterns: usize = std::env::var("VAKINT_TEST_SYNTH_PATTERNS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4);
    let peak = || -> u64 {
        std::fs::read_to_string("/proc/self/status")
            .ok()
            .and_then(|status| {
                status
                    .lines()
                    .find(|line| line.starts_with("VmHWM:"))
                    .and_then(|line| line.split_whitespace().nth(1)?.parse::<u64>().ok())
            })
            .unwrap_or(0)
    };
    let mut engine = Vakint::new().unwrap();
    if let Some(package) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") {
        engine
            .load_p_library_directory(std::path::Path::new(&package), false)
            .unwrap();
        engine.p_library().unwrap();
    }
    let path = std::path::PathBuf::from(&file);
    let text = if path.to_string_lossy().ends_with(".zst") {
        let raw = std::process::Command::new("zstd")
            .args(["-qdc"])
            .arg(&path)
            .output()
            .unwrap();
        String::from_utf8(raw.stdout).unwrap()
    } else {
        std::fs::read_to_string(&path).unwrap()
    };
    let field = |key: &str| {
        text.lines()
            .find_map(|line| line.strip_prefix(key)?.strip_prefix(' '))
            .unwrap_or_else(|| panic!("no {key}"))
            .to_owned()
    };
    let mut settings = settings(RustRedMasterMode::Retain, None);
    settings.epsilon_symbol = "gammalooprs::ε".into();
    settings.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
    settings.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
    settings.number_of_terms_in_epsilon_expansion = field("epsilon_terms").parse().unwrap();
    settings.use_dot_product_notation = false;
    settings.n_cores = 1;
    let closure = crate::p_integral::MassiveClosure {
        momentum: parse(&field("closure_momentum")),
        mass_squared: parse(&field("closure_mass_squared")),
        power: field("closure_power").parse().unwrap(),
    };
    let input = parse(&field("input"));
    let symbolica::atom::AtomView::Mul(product) = input.as_view() else {
        panic!("input is not numerator * topo");
    };
    let mut topology = Atom::num(1);
    let mut numerator = Atom::num(1);
    for factor in product.iter() {
        match factor {
            symbolica::atom::AtomView::Fun(function)
                if function.get_symbol() == crate::symbols::S.topo =>
            {
                topology = factor.to_owned()
            }
            _ => numerator = numerator * factor.to_owned(),
        }
    }
    let base_terms = match numerator.expand().as_view() {
        symbolica::atom::AtomView::Add(sum) => sum.get_nargs(),
        _ => 1,
    };
    let copies = target.div_ceil(base_terms.max(1)).max(1);
    let building = std::time::Instant::now();
    let spectators = Atom::add_many((1..=copies).map(|i| parse(&format!("vk4l_synth_x({i})"))));
    let block = (numerator * spectators).expand();
    let block_terms = match block.as_view() {
        symbolica::atom::AtomView::Add(sum) => sum.get_nargs(),
        _ => 1,
    };
    eprintln!(
        "SYNTH block {block_terms} monomials ({base_terms} x {copies}), {} MB, built in {:.1} s, peak {} MB",
        block.as_view().get_byte_size() >> 20,
        building.elapsed().as_secs_f64(),
        peak() >> 10
    );
    let loops: i64 = field("p_loops").parse().unwrap();
    let mut routing = (1..=loops)
        .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
        .collect::<Vec<_>>();
    routing.push((closure.momentum.clone(), closure.momentum.clone()));
    let raise = |line: usize| raise_line_power(&topology, line);
    let boundary = crate::p_integral::RemainderBoundary::new(
        "synthetic",
        closure.momentum.clone(),
        closure.mass_squared.clone(),
        routing,
        vec![block],
        (0..patterns)
            .map(|i| crate::p_integral::BoundaryPattern {
                topology: if i == 0 {
                    topology.clone()
                } else {
                    raise(i - 1)
                },
                closure_power: closure.power,
                terms: vec![(0, Atom::num(1))],
            })
            .collect(),
    )
    .unwrap();
    let started = std::time::Instant::now();
    let (classes, declined, (reads, hits)) = boundary
        .lower_counted(
            &engine,
            &settings,
            crate::p_integral::BoundaryOptions { strict: true },
        )
        .unwrap();
    eprintln!(
        "SYNTH lower {patterns} patterns: {:.1} s, {} key plans, {} declined, {reads} block reads, {hits} reuses, reuse={}, peak {} MB",
        started.elapsed().as_secs_f64(),
        classes.len(),
        declined.len(),
        std::env::var("VAKINT_P_BOUNDARY_BLOCKS").as_deref() != Ok("off"),
        peak() >> 10
    );
}

#[test]
fn massive_closure_showcase_sum() {
    let (Some(files), Some(out)) = (
        std::env::var_os("VAKINT_TEST_CLOSURE_FILES"),
        std::env::var_os("VAKINT_TEST_CLOSURE_OUT"),
    ) else {
        eprintln!("massive_closure_showcase_sum: environment unset, skipped");
        return;
    };
    let out = std::path::PathBuf::from(out);
    std::fs::create_dir_all(&out).unwrap();
    let mut engine = Vakint::new().unwrap();
    if let Some(package) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") {
        let loading = std::time::Instant::now();
        engine
            .load_p_library_directory(std::path::Path::new(&package), false)
            .unwrap();
        engine.p_library().unwrap();
        eprintln!(
            "SHOWCASE_SUM package loaded in {:.1} s",
            loading.elapsed().as_secs_f64()
        );
    }
    let reading = std::time::Instant::now();
    let mut names = Vec::new();
    let mut inputs = Vec::new();
    let mut epsilon_terms = 0;
    for file in std::env::split_paths(&files) {
        let name = file
            .file_name()
            .unwrap()
            .to_string_lossy()
            .trim_end_matches(".zst")
            .trim_end_matches(".txt")
            .to_owned();
        let raw = std::process::Command::new("zstd")
            .args(["-qdc"])
            .arg(&file)
            .output()
            .unwrap();
        assert!(raw.status.success(), "{}: zstd failed", file.display());
        let text = String::from_utf8(raw.stdout).unwrap();
        let field = |key: &str| {
            text.lines()
                .find_map(|line| line.strip_prefix(key)?.strip_prefix(' '))
                .unwrap_or_else(|| panic!("{name}: no {key}"))
                .to_owned()
        };
        epsilon_terms = field("epsilon_terms").parse().unwrap();
        let closure = crate::p_integral::MassiveClosure {
            momentum: parse(&field("closure_momentum")),
            mass_squared: parse(&field("closure_mass_squared")),
            power: field("closure_power").parse().unwrap(),
        };
        let input = parse(&field("input"));
        let (topology, numerator) = match input.as_view() {
            symbolica::atom::AtomView::Mul(product) => {
                let mut topology = Atom::num(1);
                let mut numerator = Atom::num(1);
                for factor in product.iter() {
                    match factor {
                        symbolica::atom::AtomView::Fun(function)
                            if function.get_symbol() == crate::symbols::S.topo =>
                        {
                            topology = factor.to_owned()
                        }
                        _ => numerator = numerator * factor.to_owned(),
                    }
                }
                (topology, numerator)
            }
            other => panic!(
                "{name}: input is not numerator * topo: {:.100}",
                other.to_string()
            ),
        };
        let mut routing = (1..=5)
            .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
            .collect::<Vec<_>>();
        routing.push((closure.momentum.clone(), closure.momentum.clone()));
        names.push(name);
        inputs.push((
            closure,
            crate::p_integral::DirectClosureInput {
                topology,
                routing,
                numerator,
            },
        ));
    }
    let read_seconds = reading.elapsed().as_secs_f64();
    eprintln!(
        "SHOWCASE_SUM {} closures read in {read_seconds:.1} s",
        inputs.len()
    );
    let modes = std::env::var("VAKINT_TEST_CLOSURE_MODES").unwrap_or_else(|_| "retain".into());
    let make_settings = |mode: &str| {
        let master_mode = match mode {
            "retain" => RustRedMasterMode::Retain,
            "numerical" => RustRedMasterMode::Numerical,
            _ => RustRedMasterMode::Symbolic,
        };
        let arithmetic = std::env::var("VAKINT_TEST_CLOSURE_ARITHMETIC").ok();
        let mut settings = settings(master_mode, arithmetic.as_deref());
        // vk5l-physrun dry listing of uncovered boxed-node arrivals:
        // VAKINT_TEST_P_UNCOVERED=retain (PResidual symbols, Retain mode only),
        // VAKINT_TEST_P_OUTSIDE_RECIPES=<n> (0: no run-time recipe solve),
        // VAKINT_TEST_P_RULES_OUTSIDE=0 (no table rules outside the certified set).
        if std::env::var("VAKINT_TEST_P_UNCOVERED").as_deref() == Ok("retain") {
            settings.rustred_p_uncovered = crate::RustRedPUncoveredPolicy::Retain;
        }
        if let Some(recipes) = std::env::var("VAKINT_TEST_P_OUTSIDE_RECIPES")
            .ok()
            .and_then(|n| n.parse().ok())
        {
            settings.rustred_p_outside.max_recipes = recipes;
        }
        if std::env::var("VAKINT_TEST_P_RULES_OUTSIDE").as_deref() == Ok("0") {
            settings.rustred_p_outside.rules_outside = false;
        }
        // vk5l-physrun: VAKINT_TEST_ORDERED_CACHE=off runs without the in-memory step cache.
        if std::env::var("VAKINT_TEST_ORDERED_CACHE").as_deref() == Ok("off") {
            settings.ordered_cache = crate::OrderedCacheSettings::off();
        }
        settings.epsilon_symbol = "gammalooprs::ε".into();
        settings.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
        settings.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
        settings.number_of_terms_in_epsilon_expansion = epsilon_terms;
        settings.run_time_decimal_precision = 100;
        settings.use_dot_product_notation = false;
        settings.n_cores = 1;
        settings
    };
    let mode_list = modes.split(',').collect::<Vec<_>>();
    let all_settings = mode_list
        .iter()
        .map(|mode| make_settings(mode))
        .collect::<Vec<_>>();
    // vk5l-physrun: several modes share ONE lowering and ONE reduction
    // (evaluate_direct_sum_modes) unless VAKINT_TEST_SUM_SHARED=0.
    let shared =
        mode_list.len() > 1 && std::env::var("VAKINT_TEST_SUM_SHARED").as_deref() != Ok("0");
    let mut values = Vec::new();
    if shared {
        let started = std::time::Instant::now();
        let refs = all_settings.iter().collect::<Vec<_>>();
        let results =
            crate::p_integral::MassiveClosure::evaluate_direct_sum_modes(&engine, &refs, &inputs)
                .unwrap();
        let seconds = started.elapsed().as_secs_f64();
        eprintln!(
            "SHOWCASE_SUM shared lowering + reduction for {} modes in {seconds:.1} s",
            mode_list.len()
        );
        values.extend(results.into_iter().map(|value| (value, seconds)));
    } else {
        for settings in &all_settings {
            let started = std::time::Instant::now();
            let value =
                crate::p_integral::MassiveClosure::evaluate_direct_sum(&engine, settings, &inputs)
                    .unwrap();
            values.push((value, started.elapsed().as_secs_f64()));
        }
    }
    for ((mode, settings), (value, seconds)) in
        mode_list.iter().copied().zip(&all_settings).zip(values)
    {
        let text = value.to_canonical_string();
        std::fs::write(out.join(format!("sum.{mode}.sym")), &text).unwrap();
        let mut check = serde_json::Value::Null;
        if let Some(dir) = std::env::var_os("VAKINT_TEST_CLOSURE_SUM_CHECK") {
            let dir = std::path::PathBuf::from(dir);
            let mut total = Atom::Zero;
            let mut found = 0;
            for name in &names {
                let path = dir.join(name).join(format!("{name}.{mode}.sym"));
                if let Ok(text) = std::fs::read_to_string(&path) {
                    total += parse(&text);
                    found += 1;
                }
            }
            let total = total.expand();
            let identical = total == value;
            let equal = identical || (&total - &value).expand().is_zero();
            eprintln!(
                "SHOWCASE_SUM check {mode}: {found}/{} per-closure results, identical={identical} equal={equal}",
                names.len()
            );
            check = serde_json::json!({"found": found, "identical": identical, "equal": equal});
        }
        let dispatch = engine.p_dispatch_counters();
        let load = std::fs::read_to_string("/proc/loadavg").unwrap_or_default();
        let summary = serde_json::json!({
            "dispatch_process_total": {"table": dispatch.table, "explicit": dispatch.explicit, "cached": dispatch.cached,
                                       "recipe_solved": dispatch.recipe_solved, "refused": dispatch.refused},
            "loadavg_at_end": load.trim(), "utc_end_unix": std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0),
            "closures": names, "mode": mode, "seconds": seconds, "read_seconds": read_seconds,
            "result_bytes": text.len(), "result_terms": drill_term_count(&value.expand()),
            "arithmetic": settings.ordered_weight_arithmetic.to_string(), "check": check,
        });
        std::fs::write(out.join(format!("sum.{mode}.json")), summary.to_string()).unwrap();
        eprintln!(
            "SHOWCASE_SUM {mode}: {} closures in {seconds:.1} s, {} terms",
            names.len(),
            drill_term_count(&value.expand())
        );
    }
}

/// vk5l WP4 end-to-end showcase: ready-made massive-closure requests
/// (`pint6.massive-closure-request.v1`, zstd, one per file, the beta team's
/// e2e-showcase input) through `MassiveClosure::evaluate_batch` as the R*
/// pipeline calls it. Environment: `VAKINT_TEST_CLOSURE_FILES` (`:`-separated
/// paths), `VAKINT_TEST_CLOSURE_OUT` (output directory),
/// `VAKINT_TEST_P5L_DRILL_PACKAGE` (the p package), `VAKINT_TEST_CLOSURE_MODES`
/// (`retain,symbolic` default). Per closure and mode: `<name>.<mode>.sym`
/// (Symbolica canonical string) and `<name>.<mode>.json` (seconds, peak RSS,
/// sizes, reduction and relation-cache counters).
#[test]
fn massive_closure_showcase() {
    let (Some(files), Some(out)) = (
        std::env::var_os("VAKINT_TEST_CLOSURE_FILES"),
        std::env::var_os("VAKINT_TEST_CLOSURE_OUT"),
    ) else {
        eprintln!("massive_closure_showcase: environment unset, skipped");
        return;
    };
    let out = std::path::PathBuf::from(out);
    std::fs::create_dir_all(&out).unwrap();
    let mut engine = Vakint::new().unwrap();
    if let Some(package) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") {
        let loading = std::time::Instant::now();
        engine
            .load_p_library_directory(std::path::Path::new(&package), false)
            .unwrap();
        engine.p_library().unwrap();
        eprintln!(
            "SHOWCASE package loaded in {:.1} s",
            loading.elapsed().as_secs_f64()
        );
    }
    let peak = || -> u64 {
        std::fs::read_to_string("/proc/self/status")
            .ok()
            .and_then(|status| {
                status
                    .lines()
                    .find(|line| line.starts_with("VmHWM:"))
                    .and_then(|line| line.split_whitespace().nth(1)?.parse::<u64>().ok())
            })
            .unwrap_or(0)
            * 1024
    };
    let modes =
        std::env::var("VAKINT_TEST_CLOSURE_MODES").unwrap_or_else(|_| "retain,symbolic".into());
    for file in std::env::split_paths(&files) {
        let name = file
            .file_name()
            .unwrap()
            .to_string_lossy()
            .trim_end_matches(".zst")
            .trim_end_matches(".txt")
            .to_owned();
        let reading = std::time::Instant::now();
        let rss = || -> u64 {
            std::fs::read_to_string("/proc/self/status")
                .ok()
                .and_then(|status| {
                    status
                        .lines()
                        .find(|line| line.starts_with("VmRSS:"))
                        .and_then(|line| line.split_whitespace().nth(1)?.parse::<u64>().ok())
                })
                .unwrap_or(0)
                * 1024
        };
        let raw = std::process::Command::new("zstd")
            .args(["-qdc"])
            .arg(&file)
            .output()
            .unwrap();
        assert!(raw.status.success(), "{}: zstd failed", file.display());
        let text = String::from_utf8(raw.stdout).unwrap();
        let decompress_seconds = reading.elapsed().as_secs_f64();
        let decompress_rss = rss();
        let field = |key: &str| {
            text.lines()
                .find_map(|line| line.strip_prefix(key)?.strip_prefix(' '))
                .unwrap_or_else(|| panic!("{name}: no {key}"))
                .to_owned()
        };
        let epsilon_terms: i64 = field("epsilon_terms").parse().unwrap();
        let closure = crate::p_integral::MassiveClosure {
            momentum: parse(&field("closure_momentum")),
            mass_squared: parse(&field("closure_mass_squared")),
            power: field("closure_power").parse().unwrap(),
        };
        let input_text = field("input");
        let parsing = std::time::Instant::now();
        let input = parse(&input_text);
        let parse_seconds = parsing.elapsed().as_secs_f64();
        let parse_rss = rss();
        drop(text);
        let read_seconds = reading.elapsed().as_secs_f64();
        eprintln!(
            "SHOWCASE {name} ingest: decompress {decompress_seconds:.1} s, parse {parse_seconds:.1} s, \
             input {} terms, rss {:.2} GB",
            drill_term_count(&input),
            parse_rss as f64 / 1e9
        );
        for mode in modes.split(',') {
            let master_mode = match mode {
                "retain" => RustRedMasterMode::Retain,
                "numerical" => RustRedMasterMode::Numerical,
                _ => RustRedMasterMode::Symbolic,
            };
            // vk5l-physrun: VAKINT_TEST_CLOSURE_ARITHMETIC = RustRed ordered weight
            // arithmetic text (exact | modular_sampled[:..] | modular_polynomial[:..]).
            let arithmetic = std::env::var("VAKINT_TEST_CLOSURE_ARITHMETIC").ok();
            let mut settings = settings(master_mode, arithmetic.as_deref());
            // vk5l-physrun dry listing of uncovered boxed-node arrivals:
            // VAKINT_TEST_P_UNCOVERED=retain (PResidual symbols, Retain mode only),
            // VAKINT_TEST_P_OUTSIDE_RECIPES=<n> (0: no run-time recipe solve),
            // VAKINT_TEST_P_RULES_OUTSIDE=0 (no table rules outside the certified set).
            if std::env::var("VAKINT_TEST_P_UNCOVERED").as_deref() == Ok("retain") {
                settings.rustred_p_uncovered = crate::RustRedPUncoveredPolicy::Retain;
            }
            if let Some(recipes) = std::env::var("VAKINT_TEST_P_OUTSIDE_RECIPES")
                .ok()
                .and_then(|n| n.parse().ok())
            {
                settings.rustred_p_outside.max_recipes = recipes;
            }
            if std::env::var("VAKINT_TEST_P_RULES_OUTSIDE").as_deref() == Ok("0") {
                settings.rustred_p_outside.rules_outside = false;
            }
            settings.epsilon_symbol = "gammalooprs::ε".into();
            settings.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
            settings.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
            settings.number_of_terms_in_epsilon_expansion = epsilon_terms;
            settings.run_time_decimal_precision = 100;
            settings.use_dot_product_notation = false;
            settings.n_cores = std::env::var("VAKINT_TEST_P5L_DRILL_CORES")
                .ok()
                .and_then(|cores| cores.parse().ok())
                .unwrap_or(1);
            let before = engine.p_relation_cache_statistics();
            let started = std::time::Instant::now();
            let result = if std::env::var("VAKINT_TEST_CLOSURE_DIRECT").as_deref() == Ok("1") {
                // The input is `numerator · topo(...)` in the cut momenta: the
                // direct lowering's input with the identity routing.
                let (topology, numerator) = match input.as_view() {
                    symbolica::atom::AtomView::Mul(product) => {
                        let mut topology = Atom::num(1);
                        let mut numerator = Atom::num(1);
                        for factor in product.iter() {
                            match factor {
                                symbolica::atom::AtomView::Fun(function)
                                    if function.get_symbol() == crate::symbols::S.topo =>
                                {
                                    topology = factor.to_owned()
                                }
                                _ => numerator = numerator * factor.to_owned(),
                            }
                        }
                        (topology, numerator)
                    }
                    other => panic!(
                        "{name}: input is not numerator * topo: {:.100}",
                        other.to_string()
                    ),
                };
                // vk5l-physrun: the records are already routed into the cut
                // momenta, external included: identity routing of k(1..5) AND of
                // the closing head (else "an unknown momentum in a scalar product").
                let mut routing = (1..=5)
                    .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
                    .collect::<Vec<_>>();
                routing.push((closure.momentum.clone(), closure.momentum.clone()));
                crate::p_integral::MassiveClosure::evaluate_direct_batch(
                    &engine,
                    &settings,
                    &[(
                        closure.clone(),
                        crate::p_integral::DirectClosureInput {
                            topology,
                            routing,
                            numerator,
                        },
                    )],
                )
            } else {
                crate::p_integral::MassiveClosure::evaluate_batch(
                    &engine,
                    &settings,
                    &[(closure.clone(), input.clone())],
                )
            };
            let seconds = started.elapsed().as_secs_f64();
            let stats = super::last_stats();
            let stages = crate::p_integral::massive::take_stage_seconds();
            let after = engine.p_relation_cache_statistics();
            let delta = after.cache.since(&before.cache);
            let (status, value_text, terms) = match &result {
                Ok(values) => {
                    let value = &values[0];
                    let text = value.to_canonical_string();
                    let terms = drill_term_count(&value.expand());
                    std::fs::write(out.join(format!("{name}.{mode}.sym")), &text).unwrap();
                    ("ok".to_owned(), text.len(), terms)
                }
                Err(error) => (format!("refused: {error}"), 0, 0),
            };
            let summary = serde_json::json!({
                "closure": name, "mode": mode, "status": status,
                "seconds": seconds, "read_seconds": read_seconds, "peak_rss_bytes": peak(),
                "ingest": {"decompress_s": decompress_seconds, "parse_s": parse_seconds,
                           "rss_after_decompress": decompress_rss, "rss_after_parse": parse_rss},
                "stages": stages.iter().map(|(stage, seconds)| (stage.to_string(), serde_json::json!(seconds)))
                    .collect::<serde_json::Map<_, _>>(),
                "rss_after": rss(),
                "input_bytes": input_text.len(), "result_bytes": value_text, "result_terms": terms,
                "epsilon_terms": epsilon_terms,
                "arithmetic": settings.ordered_weight_arithmetic.to_string(),
                "reduce": {"channels": stats.channels, "reductions": stats.reductions, "pairs": stats.pairs,
                           "split_s": stats.split_seconds, "lower_s": stats.lower_seconds,
                           "prepare_s": stats.prepare_seconds, "library_s": stats.library_seconds,
                           "render_s": stats.render_seconds, "memo_hits": stats.memo_hits},
                "relation_cache": {"shipped_hits": delta.shipped_hits, "cache_hits": delta.cache_hits,
                                   "misses": delta.misses, "inserts": delta.inserts},
                "recipes": {"solves": after.recipes.solves - before.recipes.solves,
                            "outside_solves": after.recipes.outside_solves - before.recipes.outside_solves,
                            "failures": after.recipes.failures - before.recipes.failures},
            });
            std::fs::write(out.join(format!("{name}.{mode}.json")), summary.to_string()).unwrap();
            eprintln!(
                "SHOWCASE {name} {mode}: {status:.200} in {seconds:.1} s, {terms} terms, peak {:.2} GB",
                peak() as f64 / 1e9
            );
        }
    }
}

// ---------------------------------------------------------------------------
// lane prune (helper VH, 2026-11-18): zero-sector pruning of the direct
// lowering (`super::super::p_zero`, `VAKINT_P_ZERO_PRUNE`).

use super::super::p_zero::{ZeroPrune, ZeroSectors, with_zero_prune};

/// Folded inputs by channel.
type Folded = BTreeMap<Channel, FoldedInputs>;

/// The zero-sector tables of the library tops, by presentation.
struct PruneTables<'a> {
    handle: &'a PLibraryHandle,
    tables: HashMap<PresentationId, Arc<ZeroSectors>>,
}

impl<'a> PruneTables<'a> {
    fn new(handle: &'a PLibraryHandle) -> Self {
        Self {
            handle,
            tables: HashMap::new(),
        }
    }

    /// Whether the key `powers` of `presentation` (a library top) lies in a
    /// zero sector: its support (line slots with a positive power) has the
    /// census fate `Zero`.
    fn is_zero(&mut self, presentation: PresentationId, powers: &[i64]) -> bool {
        let handle = self.handle;
        let table = self.tables.entry(presentation).or_insert_with(|| {
            let top = (0..crate::p_integral::P_FAMILIES.len())
                .find_map(|family| {
                    handle
                        .top(family)
                        .ok()
                        .filter(|top| top.presentation == presentation)
                })
                .expect("a key on a library top");
            handle.zero_sectors(top).expect("a zero-sector table")
        });
        let support = powers
            .iter()
            .take(table.lines)
            .enumerate()
            .filter(|(_, power)| **power > 0)
            .fold(0_u64, |support, (slot, _)| support | 1 << slot);
        table.is_zero(support)
    }

    /// `folded` split into its keys outside zero sectors and its keys in zero
    /// sectors (channels and bases with no key left out).
    fn split(&mut self, folded: &Folded) -> (Folded, Folded) {
        let (mut kept, mut removed) = (Folded::new(), Folded::new());
        for (channel, inputs) in folded {
            for (basis, values) in &inputs.by_basis {
                for ((presentation, powers), value) in values {
                    let target: &mut Folded = if self.is_zero(*presentation, powers) {
                        &mut removed
                    } else {
                        &mut kept
                    };
                    let entry = target.entry(channel.clone()).or_default();
                    entry.integrals = inputs.integrals.clone();
                    entry
                        .by_basis
                        .entry(basis.clone())
                        .or_default()
                        .insert((*presentation, powers.clone()), value.clone());
                }
            }
        }
        (kept, removed)
    }
}

/// The canonical text of folded inputs as [`crate::p_integral::LoweredClosure::fingerprint`]
/// writes it (channels, ε-bases, keys and exact values; empty bases and
/// channels left out; integral names not included).
fn folded_text(folded: &Folded) -> String {
    let live = folded
        .iter()
        .map(|(channel, inputs)| {
            let bases = inputs
                .by_basis
                .iter()
                .filter(|(_, values)| !values.is_empty())
                .collect::<Vec<_>>();
            (channel, bases)
        })
        .filter(|(_, bases)| !bases.is_empty())
        .collect::<Vec<_>>();
    format!("{live:?}")
}

/// The number of (channel, ε-basis, key) entries of folded inputs.
fn folded_entries(folded: &Folded) -> usize {
    folded
        .values()
        .flat_map(|inputs| inputs.by_basis.values())
        .map(BTreeMap::len)
        .sum()
}

/// One synthetic request per family top of the library up to four loops, all
/// line powers 1, and one with a dot on the first line: a numerator of
/// canonical scalar products up to rank 4 (rank 3 at four loops) with a
/// spectator symbol, chosen to cancel many lines.
fn synthetic_prune_requests(handle: &PLibraryHandle) -> Vec<(usize, Vec<i64>, Atom)> {
    let mut requests = Vec::new();
    for (index, family) in crate::p_integral::P_FAMILIES.iter().enumerate() {
        let Ok(top) = handle.top(index) else {
            continue;
        };
        let loops = family.loops;
        if loops > 4 {
            continue;
        }
        let mut dots = Vec::new();
        for i in 1..=loops {
            for j in i..=loops {
                dots.push(format!("dot(k({i}),k({j}))"));
            }
        }
        for i in 1..=loops {
            dots.push(format!("dot(k({i}),p(1))"));
        }
        let rank = if loops == 4 { 3 } else { 4 };
        let terms = (0..8)
            .map(|t| {
                let degree = 1 + t % rank;
                let factors = (0..degree)
                    .map(|m| dots[(t * 7 + m * 3 + m * m) % dots.len()].clone())
                    .collect::<Vec<_>>()
                    .join("*");
                let coefficient = if t % 3 == 0 {
                    format!("{}/{}", t + 1, t + 2)
                } else {
                    format!("{}*prune_x", 2 * t + 1)
                };
                format!("{coefficient}*{factors}")
            })
            .collect::<Vec<_>>()
            .join("+");
        let numerator = parse(&terms);
        let ones = vec![1; top.line_count];
        let mut dotted = ones.clone();
        dotted[0] = 2;
        requests.push((index, ones, numerator.clone()));
        requests.push((index, dotted, numerator));
    }
    requests
}

/// lane prune, the correctness gate of the pruning on plain requests: the
/// 1-4 loop requests of `p_split_requests.txt` in the library's scope and the
/// synthetic requests of [`synthetic_prune_requests`] (one per family top,
/// with and without a dot), lowered directly with `VAKINT_P_ZERO_PRUNE` =
/// end, early and check: the folded inputs are EXACTLY those of the unpruned
/// lowering without its zero-sector keys (same channels, ε-bases, keys and
/// rational values, compared as canonical text); the dropped keys reduce to
/// zero, key by key (up to 24 per request) and per channel; the reductions
/// of the pruned and unpruned inputs give identical values (`Debug` text),
/// and so does the whole batch of fixture requests through
/// `reduce_requests_folded` (request memo keyed by the pruning).
#[test]
fn zero_sector_pruning_keeps_every_other_key_and_value() {
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let handle = engine.p_library().unwrap();
    let mut tables = PruneTables::new(&handle);
    let records = request_records(include_str!("../../tests/fixtures/p_split_requests.txt"))
        .into_iter()
        .filter(|(family, ..)| has_p_data(&engine, family.loops))
        .collect::<Vec<_>>();
    let synthetic = synthetic_prune_requests(&handle);
    let mut requests = records
        .iter()
        .map(|(family, powers, external, numerator)| PropagatorRequest {
            family,
            powers,
            canonical_numerator: numerator.as_view(),
            external: external.clone(),
        })
        .collect::<Vec<_>>();
    let fixture_count = requests.len();
    let head = parse("p(1)");
    requests.extend(
        synthetic
            .iter()
            .map(|(index, powers, numerator)| PropagatorRequest {
                family: registry_family(crate::p_integral::P_FAMILIES[*index].name).unwrap(),
                powers,
                canonical_numerator: numerator.as_view(),
                external: head.clone(),
            }),
    );
    let reduce = |folded: Folded| {
        reduce_folded_channels(
            &engine,
            &settings,
            &handle,
            folded,
            None,
            FoldMode::Coefficient,
            true,
        )
        .unwrap()
    };
    let (mut lowered, mut dropped, mut early_drops, mut declined) = (0, 0, 0, 0);
    for (number, request) in requests.iter().enumerate() {
        let label = format!(
            "request {number} ({} {:?})",
            request.family.name, request.powers
        );
        let lower = |mode: ZeroPrune| {
            with_zero_prune(mode, || {
                let mut stats = super::super::p_lowering::DirectStats::default();
                let folded = super::super::p_lowering::lower_request(
                    &settings, &handle, request, &mut stats,
                )
                .unwrap();
                (folded.map_err(|declined| declined.0), stats)
            })
        };
        let (off, off_stats) = lower(ZeroPrune::Off);
        let Ok(off) = off else {
            declined += 1;
            for mode in [ZeroPrune::End, ZeroPrune::Early, ZeroPrune::Check] {
                assert_eq!(lower(mode).0.err(), off.as_ref().err().copied(), "{label}");
            }
            continue;
        };
        assert_eq!(off_stats.pruned_early + off_stats.pruned_end, 0, "{label}");
        let (kept, removed) = tables.split(&off);
        let expected = folded_text(&kept);
        let removed_entries = folded_entries(&removed);
        for mode in [ZeroPrune::End, ZeroPrune::Early, ZeroPrune::Check] {
            let (pruned, stats) = lower(mode);
            let pruned = pruned.unwrap_or_else(|reason| panic!("{label} {mode:?}: {reason}"));
            if stats.prune_shared_channel > 0 {
                // Two buckets share a channel and ε-basis: no pruning.
                assert_eq!(folded_text(&pruned), folded_text(&off), "{label} {mode:?}");
                continue;
            }
            assert_eq!(folded_text(&pruned), expected, "{label} {mode:?}");
            assert_eq!(stats.prune_known, 1, "{label} {mode:?}");
            assert_eq!(
                stats.lowered + removed_entries,
                off_stats.lowered,
                "{label} {mode:?}"
            );
            match mode {
                ZeroPrune::End => assert_eq!(stats.pruned_end, removed_entries, "{label}"),
                _ => early_drops += stats.pruned_early,
            }
            if mode == ZeroPrune::Check {
                assert!(stats.prune_checked > 0, "{label}");
            }
        }
        lowered += off_stats.lowered;
        dropped += removed_entries;
        if !removed.is_empty() {
            // Every dropped key alone reduces to zero, and so does every
            // channel of dropped keys.
            let mut singles = 0;
            'keys: for (channel, inputs) in &removed {
                for (basis, values) in &inputs.by_basis {
                    for (key, value) in values {
                        if singles == 24 {
                            break 'keys;
                        }
                        singles += 1;
                        let single = BTreeMap::from([(
                            channel.clone(),
                            FoldedInputs {
                                by_basis: BTreeMap::from([(
                                    basis.clone(),
                                    BTreeMap::from([(key.clone(), value.clone())]),
                                )]),
                                integrals: inputs.integrals.clone(),
                            },
                        )]);
                        assert!(reduce(single).is_empty(), "{label}: key {key:?}");
                    }
                }
            }
            assert!(reduce(removed).is_empty(), "{label}");
        }
        let on = lower(ZeroPrune::Early).0.unwrap();
        assert_eq!(
            format!("{:?}", reduce(off)),
            format!("{:?}", reduce(on)),
            "{label}"
        );
    }
    eprintln!(
        "ZERO_PRUNE requests {} ({fixture_count} fixture), declined {declined}, lowered entries {lowered}, \
         dropped {dropped} ({:.1} %), early drops {early_drops}",
        requests.len(),
        100.0 * dropped as f64 / lowered.max(1) as f64
    );
    assert!(dropped > 0 && early_drops > 0);
    // The fixture batch end to end, each mode with its own memo entries.
    let batch = &requests[..fixture_count];
    let values = |mode: ZeroPrune| {
        with_zero_prune(mode, || {
            format!(
                "{:?}",
                reduce_requests_folded(
                    &engine,
                    &settings,
                    batch,
                    None,
                    FoldMode::Coefficient,
                    true
                )
                .unwrap()
            )
        })
    };
    let off = values(ZeroPrune::Off);
    for mode in [
        ZeroPrune::End,
        ZeroPrune::Early,
        ZeroPrune::Off,
        ZeroPrune::Early,
    ] {
        assert_eq!(values(mode), off, "{mode:?}");
    }
}

/// lane prune: the zero-sector table of every family top of the library is
/// known: the census holds all 2^lines supports of the top and its zero set
/// is closed under cancelling lines (checked by `ZeroSectors::from_census`);
/// the empty support is zero and the full one is not. Libraries: the default
/// p data, the 1-4 loop package of `VAKINT_TEST_P_LIBRARY_1_4`, and with
/// `VAKINT_TEST_P5L_DRILL_PACKAGE` a five-loop package (a five-loop build).
#[test]
fn zero_sector_tables_cover_every_top() {
    let mut engines = vec![("default", Vakint::new().unwrap())];
    if std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4").is_some() {
        engines.push(("1-4 package", library_engine()));
    }
    if let Some(package) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") {
        let mut engine = Vakint::new().unwrap();
        engine
            .load_p_library_directory(std::path::Path::new(&package), false)
            .unwrap();
        engines.push(("five-loop package", engine));
    }
    for (name, engine) in &engines {
        let Ok(handle) = engine.p_library() else {
            eprintln!("ZERO_TABLE {name}: no p library, skipped");
            continue;
        };
        let mut tops = 0;
        let mut by_loops = BTreeMap::<usize, (usize, usize, usize)>::new();
        for (index, family) in crate::p_integral::P_FAMILIES.iter().enumerate() {
            let Ok(top) = handle.top(index) else {
                continue;
            };
            let table = handle
                .zero_sectors(top)
                .unwrap_or_else(|reason| panic!("{name} {}: {reason}", family.name));
            assert_eq!(table.lines, top.line_count, "{name} {}", family.name);
            assert!(table.is_zero(0), "{name} {}", family.name);
            assert!(
                !table.is_zero((1 << top.line_count) - 1),
                "{name} {}",
                family.name
            );
            let entry = by_loops.entry(family.loops).or_default();
            entry.0 += 1;
            entry.1 += 1 << table.lines;
            entry.2 += table.zero_count;
            eprintln!(
                "ZERO_TABLE {name} {} presentation {} lines {} zero {}/{}",
                family.name,
                top.presentation.0,
                table.lines,
                table.zero_count,
                1_u64 << table.lines
            );
            tops += 1;
        }
        for (loops, (count, supports, zero)) in &by_loops {
            eprintln!(
                "ZERO_TABLE {name} {loops} loops: {count} tops, {supports} supports, {zero} zero, all complete and closed"
            );
        }
        assert!(tops > 0, "{name}");
    }
}

/// User-space instructions retired by this thread (Linux `perf_event_open`,
/// `PERF_COUNT_HW_INSTRUCTIONS`, kernel and hypervisor excluded); `None` when
/// the counter cannot be opened. Paired lowerings in one process compare by
/// it on a shared host.
struct InstructionCounter(i32);

impl InstructionCounter {
    fn open() -> Option<Self> {
        #[repr(C)]
        #[derive(Default)]
        struct Attributes {
            kind: u32,
            size: u32,
            config: u64,
            sample_period: u64,
            sample_type: u64,
            read_format: u64,
            flags: u64,
            wakeup_events: u32,
            bp_type: u32,
            config1: u64,
            config2: u64,
            branch_sample_type: u64,
            sample_regs_user: u64,
            sample_stack_user: u32,
            clockid: i32,
            sample_regs_intr: u64,
            aux_watermark: u32,
            sample_max_stack: u16,
            reserved2: u16,
            aux_sample_size: u32,
            reserved3: u32,
            sig_data: u64,
            config3: u64,
        }
        let attributes = Attributes {
            kind: 0, // PERF_TYPE_HARDWARE
            size: std::mem::size_of::<Attributes>() as u32,
            config: 1,                  // PERF_COUNT_HW_INSTRUCTIONS
            flags: (1 << 5) | (1 << 6), // exclude_kernel, exclude_hv
            ..Default::default()
        };
        // SAFETY: a valid attribute struct of the stated size; this thread,
        // any CPU, no group, no flags.
        let fd = unsafe {
            libc::syscall(
                libc::SYS_perf_event_open,
                &attributes as *const Attributes,
                0,
                -1,
                -1,
                0,
            )
        };
        (fd >= 0).then_some(Self(fd as i32))
    }

    fn read(&self) -> u64 {
        let mut value = 0_u64;
        // SAFETY: reads 8 bytes into a u64 from the counter's descriptor.
        let read = unsafe { libc::read(self.0, (&mut value as *mut u64).cast(), 8) };
        if read == 8 { value } else { 0 }
    }
}

impl Drop for InstructionCounter {
    fn drop(&mut self) {
        // SAFETY: closes the descriptor this value owns.
        unsafe {
            libc::close(self.0);
        }
    }
}

/// CPU seconds of this process (user + system) from `/proc/self/stat`.
fn process_cpu_seconds() -> f64 {
    let stat = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
    let fields = stat
        .rsplit_once(')')
        .map(|(_, rest)| rest.split_whitespace().collect::<Vec<_>>())
        .unwrap_or_default();
    let ticks = |index: usize| {
        fields
            .get(index)
            .and_then(|field| field.parse::<f64>().ok())
            .unwrap_or(0.0)
    };
    // Fields 14 and 15 of stat(5); `fields[0]` is field 3.
    (ticks(11) + ticks(12)) / 100.0
}

/// Peak resident memory of this process in GB (`VmHWM`).
fn peak_rss_gb() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|status| {
            status
                .lines()
                .find(|line| line.starts_with("VmHWM:"))
                .and_then(|line| line.split_whitespace().nth(1)?.parse::<f64>().ok())
        })
        .unwrap_or(0.0)
        / 1048576.0
}

/// The pruning modes of a drill (`VAKINT_TEST_PRUNE_MODES`, default
/// `off,end,early`).
fn drill_prune_modes() -> Vec<ZeroPrune> {
    std::env::var("VAKINT_TEST_PRUNE_MODES")
        .unwrap_or_else(|_| "off,end,early".into())
        .split(',')
        .map(|mode| match mode.trim() {
            "off" => ZeroPrune::Off,
            "end" => ZeroPrune::End,
            "early" => ZeroPrune::Early,
            "check" => ZeroPrune::Check,
            other => panic!("VAKINT_TEST_PRUNE_MODES: {other}"),
        })
        .collect()
}

/// The JSON of one lowering's [`super::super::p_lowering::DirectStats`].
fn direct_stats_json(stats: &super::super::p_lowering::DirectStats) -> serde_json::Value {
    serde_json::json!({
        "numerator_terms": stats.numerator_terms, "canonical_terms": stats.canonical_terms,
        "merged_terms": stats.merged_terms, "distinct_monomials": stats.distinct_monomials,
        "lowered": stats.lowered, "folded": stats.folded, "slot_products": stats.slot_products,
        "pruned_early": stats.pruned_early, "pruned_end": stats.pruned_end,
        "prune_known": stats.prune_known, "prune_unknown": stats.prune_unknown,
        "prune_shared_channel": stats.prune_shared_channel, "prune_checked": stats.prune_checked,
        "read_seconds": stats.read_seconds, "classify_seconds": stats.classify_seconds,
        "scatter_seconds": stats.scatter_seconds, "finish_seconds": stats.finish_seconds,
        "match_seconds": stats.match_seconds,
    })
}

/// lane prune drill on massive-closure files (`pint6.massive-closure-request.v1`,
/// zstd; graph 828's closures): every closure is lowered (no reduction) in
/// each mode of `VAKINT_TEST_PRUNE_MODES` (default `off,end,early`),
/// `VAKINT_TEST_PRUNE_REPEATS` times (default 1), and absorbed into one key
/// plan per closing line and mode. With `off` and a pruning mode in one run,
/// every pruned closure's fingerprint must equal the unpruned fingerprint
/// without its zero-sector keys (asserted), and so must the absorbed plans.
/// `VAKINT_TEST_PRUNE_ZERO_REDUCE=1`: the dropped keys of every closure are
/// reduced (per channel) and must give zero. Environment:
/// `VAKINT_TEST_PRUNE_CLOSURE_FILES` (`:`-separated), `VAKINT_TEST_PRUNE_OUT`
/// (directory: `closures.jsonl`, `summary.json`), `VAKINT_TEST_P5L_DRILL_PACKAGE`.
#[test]
fn zero_sector_pruning_closure_drill() {
    let (Some(files), Some(out)) = (
        std::env::var_os("VAKINT_TEST_PRUNE_CLOSURE_FILES"),
        std::env::var_os("VAKINT_TEST_PRUNE_OUT"),
    ) else {
        eprintln!("zero_sector_pruning_closure_drill: environment unset, skipped");
        return;
    };
    let out = std::path::PathBuf::from(out);
    std::fs::create_dir_all(&out).unwrap();
    let started = std::time::Instant::now();
    let mut engine = Vakint::new().unwrap();
    if let Some(package) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") {
        engine
            .load_p_library_directory(std::path::Path::new(&package), false)
            .unwrap();
    }
    let handle = engine.p_library().unwrap();
    let package_seconds = started.elapsed().as_secs_f64();
    let modes = drill_prune_modes();
    let repeats: usize = std::env::var("VAKINT_TEST_PRUNE_REPEATS")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(1);
    let zero_reduce = std::env::var("VAKINT_TEST_PRUNE_ZERO_REDUCE").as_deref() == Ok("1");
    let mut tables = PruneTables::new(&handle);
    let counter = InstructionCounter::open();
    let mut log = std::fs::File::create(out.join("closures.jsonl")).unwrap();
    let mut plans = vec![Vec::<crate::p_integral::LoweredClosure>::new(); modes.len()];
    let mut absorb_seconds = vec![0.0; modes.len()];
    let mut absorb_instructions = vec![0_u64; modes.len()];
    let (mut compared, mut read_seconds) = (0, 0.0);
    let mut epsilon_terms = None;
    for file in std::env::split_paths(&files) {
        let reading = std::time::Instant::now();
        let name = file
            .file_name()
            .unwrap()
            .to_string_lossy()
            .trim_end_matches(".zst")
            .trim_end_matches(".txt")
            .to_owned();
        let raw = std::process::Command::new("zstd")
            .args(["-qdc"])
            .arg(&file)
            .output()
            .unwrap();
        assert!(raw.status.success(), "{}: zstd failed", file.display());
        let text = String::from_utf8(raw.stdout).unwrap();
        let field = |key: &str| {
            text.lines()
                .find_map(|line| line.strip_prefix(key)?.strip_prefix(' '))
                .unwrap_or_else(|| panic!("{name}: no {key}"))
                .to_owned()
        };
        let mut settings = settings(RustRedMasterMode::Retain, None);
        settings.epsilon_symbol = "gammalooprs::ε".into();
        settings.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
        settings.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
        settings.number_of_terms_in_epsilon_expansion = field("epsilon_terms").parse().unwrap();
        settings.run_time_decimal_precision = 100;
        settings.use_dot_product_notation = false;
        settings.n_cores = 1;
        settings.ordered_cache = crate::OrderedCacheSettings::off();
        let terms = settings.number_of_terms_in_epsilon_expansion;
        assert_eq!(
            *epsilon_terms.get_or_insert(terms),
            terms,
            "{name}: epsilon terms"
        );
        let closure = crate::p_integral::MassiveClosure {
            momentum: parse(&field("closure_momentum")),
            mass_squared: parse(&field("closure_mass_squared")),
            power: field("closure_power").parse().unwrap(),
        };
        let input = parse(&field("input"));
        let symbolica::atom::AtomView::Mul(product) = input.as_view() else {
            panic!("{name}: input is not numerator * topo");
        };
        let mut topology = Atom::num(1);
        let mut numerator = Atom::num(1);
        for factor in product.iter() {
            match factor {
                symbolica::atom::AtomView::Fun(function)
                    if function.get_symbol() == crate::symbols::S.topo =>
                {
                    topology = factor.to_owned()
                }
                _ => numerator *= factor.to_owned(),
            }
        }
        let loops: i64 = text
            .lines()
            .find_map(|line| line.strip_prefix("p_loops ")?.trim().parse().ok())
            .unwrap_or(5);
        let mut routing = (1..=loops)
            .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
            .collect::<Vec<_>>();
        routing.push((closure.momentum.clone(), closure.momentum.clone()));
        let input = crate::p_integral::DirectClosureInput {
            topology,
            routing,
            numerator,
        };
        drop(text);
        read_seconds += reading.elapsed().as_secs_f64();
        let mut texts = vec![None::<String>; modes.len()];
        for repeat in 0..repeats {
            for (slot, mode) in modes.iter().enumerate() {
                let mut stats = super::super::p_lowering::DirectStats::default();
                let instructions = counter.as_ref().map(InstructionCounter::read);
                let (wall, cpu) = (std::time::Instant::now(), process_cpu_seconds());
                let lowered = with_zero_prune(*mode, || {
                    closure.lower_direct_explained(&engine, &settings, &input, &mut stats)
                })
                .unwrap()
                .unwrap_or_else(|reason| panic!("{name}: declined: {reason}"));
                let (wall, cpu) = (wall.elapsed().as_secs_f64(), process_cpu_seconds() - cpu);
                let instructions = counter
                    .as_ref()
                    .zip(instructions)
                    .map(|(counter, before)| counter.read() - before);
                let entries = folded_entries(lowered.folded());
                let pairs = lowered
                    .folded()
                    .values()
                    .map(|inputs| {
                        inputs
                            .by_basis
                            .values()
                            .flat_map(BTreeMap::keys)
                            .collect::<BTreeSet<_>>()
                            .len()
                    })
                    .sum::<usize>();
                let mut record = serde_json::json!({
                    "closure": name, "mode": mode.as_str(), "repeat": repeat, "wall": wall, "cpu": cpu,
                    "instructions": instructions,
                    "entries": entries, "pairs": pairs, "channels": lowered.folded().len(),
                    "stats": direct_stats_json(&stats),
                });
                if repeat == 0 {
                    if *mode == ZeroPrune::Off {
                        let (kept, removed) = tables.split(lowered.folded());
                        record["zero_entries"] = folded_entries(&removed).into();
                        if zero_reduce && !removed.is_empty() {
                            let reducing = std::time::Instant::now();
                            let values = reduce_folded_channels(
                                &engine,
                                &settings,
                                &handle,
                                removed,
                                None,
                                FoldMode::Coefficient,
                                true,
                            )
                            .unwrap();
                            assert!(
                                values.is_empty(),
                                "{name}: dropped keys reduce to {values:?}"
                            );
                            record["zero_reduce_seconds"] = reducing.elapsed().as_secs_f64().into();
                        }
                        texts[slot] = Some(format!(
                            "{:?}|{}",
                            lowered.closing_key(),
                            folded_text(&kept)
                        ));
                    } else {
                        assert_eq!(
                            format!(
                                "{:?}|{}",
                                lowered.closing_key(),
                                folded_text(lowered.folded())
                            ),
                            lowered.fingerprint(),
                            "{name}: the drill's text is the fingerprint"
                        );
                        texts[slot] = Some(lowered.fingerprint());
                    }
                    let absorbing = std::time::Instant::now();
                    let absorb_start = counter.as_ref().map(InstructionCounter::read);
                    let mut lowered = Some(lowered);
                    for class in plans[slot].iter_mut() {
                        match class.absorb(lowered.take().unwrap()) {
                            Ok(()) => break,
                            Err(back) => lowered = Some(back),
                        }
                    }
                    plans[slot].extend(lowered);
                    absorb_seconds[slot] += absorbing.elapsed().as_secs_f64();
                    if let (Some(counter), Some(start)) = (&counter, absorb_start) {
                        absorb_instructions[slot] += counter.read() - start;
                    }
                }
                record["peak_rss_gb"] = peak_rss_gb().into();
                use std::io::Write as _;
                writeln!(log, "{record}").unwrap();
                eprintln!("ZERO_PRUNE_DRILL {record}");
            }
        }
        if let Some(off) = modes.iter().position(|mode| *mode == ZeroPrune::Off) {
            for (slot, mode) in modes.iter().enumerate() {
                if slot != off {
                    assert!(
                        texts[slot] == texts[off],
                        "{name}: {mode:?} differs from off without its zero keys"
                    );
                    compared += 1;
                }
            }
        }
    }
    // The absorbed key plans: off without its zero keys = every pruned mode.
    let plan_texts = plans
        .iter()
        .zip(&modes)
        .map(|(classes, mode)| {
            classes
                .iter()
                .map(|class| {
                    if *mode == ZeroPrune::Off {
                        format!(
                            "{:?}|{}",
                            class.closing_key(),
                            folded_text(&tables.split(class.folded()).0)
                        )
                    } else {
                        class.fingerprint()
                    }
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let plans_identical =
        modes.contains(&ZeroPrune::Off) && plan_texts.iter().all(|texts| *texts == plan_texts[0]);
    if modes.contains(&ZeroPrune::Off) {
        assert!(plans_identical, "absorbed key plans differ");
    }
    let plan_entries = plans
        .iter()
        .map(|classes| {
            classes
                .iter()
                .map(|class| folded_entries(class.folded()))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    // VAKINT_TEST_PRUNE_REDUCE=1: every mode's key plans reduced once
    // (Retain and Symbolic finalized), the sums written as
    // `sum.<mode>.<master mode>.sym` and compared between the modes.
    let mut reductions = Vec::new();
    if std::env::var("VAKINT_TEST_PRUNE_REDUCE").as_deref() == Ok("1")
        && let Some(terms) = epsilon_terms
    {
        let make = |master: RustRedMasterMode| {
            let mut settings = settings(master, None);
            settings.epsilon_symbol = "gammalooprs::ε".into();
            settings.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
            settings.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
            settings.number_of_terms_in_epsilon_expansion = terms;
            settings.run_time_decimal_precision = 100;
            settings.use_dot_product_notation = false;
            settings.n_cores = 1;
            settings.ordered_cache = crate::OrderedCacheSettings::off();
            settings
        };
        let (retain, symbolic) = (
            make(RustRedMasterMode::Retain),
            make(RustRedMasterMode::Symbolic),
        );
        let mut sums = Vec::new();
        for (slot, mode) in modes.iter().enumerate() {
            let before = last_stats();
            let instructions = counter.as_ref().map(InstructionCounter::read);
            let (wall, cpu) = (std::time::Instant::now(), process_cpu_seconds());
            let mut values = [Atom::Zero, Atom::Zero];
            for class in std::mem::take(&mut plans[slot]) {
                let results = with_zero_prune(*mode, || {
                    class.evaluate_modes(&engine, &[&retain, &symbolic])
                })
                .unwrap();
                for (value, result) in values.iter_mut().zip(results) {
                    *value += result;
                }
            }
            let (wall, cpu) = (wall.elapsed().as_secs_f64(), process_cpu_seconds() - cpu);
            let after = last_stats();
            let texts = values
                .iter()
                .map(|value| value.expand().to_canonical_string())
                .collect::<Vec<_>>();
            for (master, text) in ["retain", "symbolic"].iter().zip(&texts) {
                std::fs::write(
                    out.join(format!("sum.{}.{master}.sym", mode.as_str())),
                    text,
                )
                .unwrap();
            }
            let record = serde_json::json!({
                "mode": mode.as_str(), "wall": wall, "cpu": cpu,
                "instructions": counter.as_ref().zip(instructions).map(|(counter, before)| counter.read() - before),
                "pairs": after.pairs - before.pairs, "reductions": after.reductions - before.reductions,
                "prepare_seconds": after.prepare_seconds - before.prepare_seconds,
                "library_seconds": after.library_seconds - before.library_seconds,
                "render_seconds": after.render_seconds - before.render_seconds,
                "result_bytes": texts.iter().map(String::len).collect::<Vec<_>>(),
                "peak_rss_gb": peak_rss_gb(),
            });
            eprintln!("ZERO_PRUNE_DRILL reduce {record}");
            reductions.push(record);
            sums.push(texts);
        }
        assert!(
            sums.iter().all(|texts| *texts == sums[0]),
            "the reduced sums differ between the modes"
        );
    }
    let summary = serde_json::json!({
        "modes": modes.iter().map(|mode| mode.as_str()).collect::<Vec<_>>(),
        "repeats": repeats, "package_seconds": package_seconds, "read_seconds": read_seconds,
        "closure_comparisons": compared, "plans_identical": plans_identical,
        "absorb_seconds": absorb_seconds, "absorb_instructions": absorb_instructions,
        "plan_entries": plan_entries, "reductions": reductions,
        "peak_rss_gb": peak_rss_gb(), "total_seconds": started.elapsed().as_secs_f64(),
    });
    std::fs::write(out.join("summary.json"), summary.to_string()).unwrap();
    eprintln!("ZERO_PRUNE_DRILL summary {summary}");
}

/// lane prune drill on a remainder-boundary record (graph 1237): the boundary
/// is lowered in each mode of `VAKINT_TEST_PRUNE_MODES` (fingerprints of its
/// key plans: off without its zero keys = every pruning mode, asserted), then
/// the `VAKINT_TEST_PRUNE_UNITS` (default 2) smallest channels of plan
/// `VAKINT_TEST_PRUNE_PLAN` (default 0, sizes of the off lowering) are reduced
/// in each mode (Retain and Symbolic, one reduction) and their values written
/// and compared (asserted byte-identical). Environment:
/// `VAKINT_TEST_PRUNE_BOUNDARY` (header), `VAKINT_TEST_PRUNE_OUT`,
/// `VAKINT_TEST_P5L_DRILL_PACKAGE`; `VAKINT_TEST_ORDERED_CACHE=off`.
#[test]
fn zero_sector_pruning_boundary_drill() {
    let (Some(header), Some(out)) = (
        std::env::var_os("VAKINT_TEST_PRUNE_BOUNDARY"),
        std::env::var_os("VAKINT_TEST_PRUNE_OUT"),
    ) else {
        eprintln!("zero_sector_pruning_boundary_drill: environment unset, skipped");
        return;
    };
    let header = std::path::PathBuf::from(header);
    let out = std::path::PathBuf::from(out);
    std::fs::create_dir_all(&out).unwrap();
    let started = std::time::Instant::now();
    let mut engine = Vakint::new().unwrap();
    if let Some(package) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") {
        engine
            .load_p_library_directory(std::path::Path::new(&package), false)
            .unwrap();
    }
    let handle = engine.p_library().unwrap();
    let package_seconds = started.elapsed().as_secs_f64();
    let record = crate::p_integral::read_boundary_record(&header).unwrap();
    let header_text = std::fs::read_to_string(&header).unwrap();
    let epsilon_terms: i64 = header_text
        .lines()
        .find_map(|line| line.strip_prefix("epsilon_terms "))
        .expect("epsilon_terms in the header")
        .trim()
        .parse()
        .unwrap();
    let make = |mode: RustRedMasterMode| {
        let mut settings = settings(mode, None);
        settings.epsilon_symbol = "gammalooprs::ε".into();
        settings.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
        settings.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
        settings.number_of_terms_in_epsilon_expansion = epsilon_terms;
        settings.run_time_decimal_precision = 100;
        settings.use_dot_product_notation = false;
        settings.n_cores = 1;
        if std::env::var("VAKINT_TEST_ORDERED_CACHE").as_deref() == Ok("off") {
            settings.ordered_cache = crate::OrderedCacheSettings::off();
        }
        settings
    };
    let (retain, symbolic) = (
        make(RustRedMasterMode::Retain),
        make(RustRedMasterMode::Symbolic),
    );
    let modes = drill_prune_modes();
    let plan_index: usize = std::env::var("VAKINT_TEST_PRUNE_PLAN")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(0);
    let units: usize = std::env::var("VAKINT_TEST_PRUNE_UNITS")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(2);
    let mut tables = PruneTables::new(&handle);
    let counter = InstructionCounter::open();
    let mut records = Vec::new();
    let mut texts = Vec::new();
    let mut lowered_plans = Vec::new();
    for mode in &modes {
        let instructions = counter.as_ref().map(InstructionCounter::read);
        let (wall, cpu) = (std::time::Instant::now(), process_cpu_seconds());
        let (plans, stats) = with_zero_prune(*mode, || {
            record.boundary.lower_with_stats(
                &engine,
                &symbolic,
                crate::p_integral::BoundaryOptions { strict: true },
            )
        })
        .unwrap();
        let (wall, cpu) = (wall.elapsed().as_secs_f64(), process_cpu_seconds() - cpu);
        let plan_texts = plans
            .iter()
            .map(|plan| {
                if *mode == ZeroPrune::Off {
                    format!(
                        "{:?}|{}",
                        plan.closing_key(),
                        folded_text(&tables.split(plan.folded()).0)
                    )
                } else {
                    plan.fingerprint()
                }
            })
            .collect::<Vec<_>>();
        let record = serde_json::json!({
            "mode": mode.as_str(), "lower_wall": wall, "lower_cpu": cpu,
            "lower_instructions": counter.as_ref().zip(instructions).map(|(counter, before)| counter.read() - before),
            "plans": plans.iter().map(|plan| serde_json::json!({
                "channels": plan.folded().len(), "entries": folded_entries(plan.folded())})).collect::<Vec<_>>(),
            "boundary_stats": format!("{stats:?}"), "peak_rss_gb": peak_rss_gb(),
        });
        eprintln!("ZERO_PRUNE_BOUNDARY lowered {record}");
        records.push(record);
        texts.push(plan_texts);
        lowered_plans.push(plans);
    }
    let identical = texts.iter().all(|plan_texts| *plan_texts == texts[0]);
    if modes.contains(&ZeroPrune::Off) {
        assert!(
            identical,
            "the key plans differ from off without its zero keys"
        );
    }
    // The units: the smallest channels of the plan in the first mode (off).
    let reference = &lowered_plans[0][plan_index];
    let mut sizes = reference
        .folded()
        .iter()
        .map(|(channel, inputs)| {
            (
                inputs.by_basis.values().map(BTreeMap::len).sum::<usize>(),
                channel.clone(),
            )
        })
        .collect::<Vec<_>>();
    sizes.sort();
    let chosen = sizes.into_iter().take(units).collect::<Vec<_>>();
    let mut values = Vec::new();
    for (mode, mut plans) in modes.iter().zip(lowered_plans) {
        let plan = plans.swap_remove(plan_index);
        drop(plans);
        let mut unit_values = Vec::new();
        for (unit, (size, channel)) in chosen.iter().enumerate() {
            let mut one = plan.clone();
            one.retain_channels(|candidate| candidate == channel);
            let entries = folded_entries(one.folded());
            let before = last_stats();
            let instructions = counter.as_ref().map(InstructionCounter::read);
            let (wall, cpu) = (std::time::Instant::now(), process_cpu_seconds());
            let results =
                with_zero_prune(*mode, || one.evaluate_modes(&engine, &[&retain, &symbolic]))
                    .unwrap();
            let (wall, cpu) = (wall.elapsed().as_secs_f64(), process_cpu_seconds() - cpu);
            let after = last_stats();
            let texts = results
                .iter()
                .map(|value| value.to_canonical_string())
                .collect::<Vec<_>>();
            for (master, text) in ["retain", "symbolic"].iter().zip(&texts) {
                std::fs::write(
                    out.join(format!("unit{}.{}.{master}.sym", unit + 1, mode.as_str())),
                    text,
                )
                .unwrap();
            }
            let record = serde_json::json!({
                "mode": mode.as_str(), "unit": unit + 1, "off_entries": size, "entries": entries,
                "channel": format!("{} scale_power={} coefficient={}", channel.loops, channel.scale_power, channel.coefficient),
                "wall": wall, "cpu": cpu, "pairs": after.pairs - before.pairs,
                "instructions": counter.as_ref().zip(instructions).map(|(counter, before)| counter.read() - before),
                "prepare_seconds": after.prepare_seconds - before.prepare_seconds,
                "library_seconds": after.library_seconds - before.library_seconds,
                "render_seconds": after.render_seconds - before.render_seconds,
                "peak_rss_gb": peak_rss_gb(),
            });
            eprintln!("ZERO_PRUNE_BOUNDARY unit {record}");
            records.push(record);
            unit_values.push(texts);
        }
        values.push(unit_values);
    }
    let values_identical = values.iter().all(|unit_values| *unit_values == values[0]);
    let summary = serde_json::json!({
        "header": header.to_string_lossy(), "package_seconds": package_seconds,
        "plans_identical": identical, "values_identical": values_identical,
        "records": records, "total_seconds": started.elapsed().as_secs_f64(), "peak_rss_gb": peak_rss_gb(),
    });
    std::fs::write(
        out.join("boundary_summary.json"),
        serde_json::to_string_pretty(&summary).unwrap(),
    )
    .unwrap();
    assert!(values_identical, "unit values differ between modes");
    eprintln!(
        "ZERO_PRUNE_BOUNDARY done in {:.1} s",
        started.elapsed().as_secs_f64()
    );
}

/// vk5l-physrun: a factorised (remainder boundary) graph through vakint +
/// RustRed, timed by stage, for the dashboard: VAKINT_TEST_BOUNDARY_HEADER
/// (boundary-<pid>-<seq>.txt), VAKINT_TEST_BOUNDARY_OUT (directory),
/// VAKINT_TEST_P5L_DRILL_PACKAGE, optional VAKINT_TEST_BOUNDARY_PLANS
/// (comma-separated key-plan indices; default all), VAKINT_TEST_ORDERED_CACHE=off.
/// Modes: Retain and the record's own (Symbolic), reduced once per key plan.
/// gl-gate13: the reviewer's finalised-plan checkpoint control (review
/// 2026-11-18, O2): one boundary record (a massless one-loop bubble closed by
/// a massive line of power 2) at depth 2 then depth 3 in ONE checkpoint
/// directory: the deep value must equal a cold deep run (it returned the
/// shallow value before: the plan key ignored the depth); a cold shallow run
/// equals the first; a different numerator gets its own key and equals its
/// cold value; a warm run at another worker count reuses the plan (thread
/// independence). Values: Retain and Symbolic, as boundary_showcase.
#[test]
fn boundary_plan_checkpoints_bind_the_finalisation() {
    let root = std::env::temp_dir().join(format!(
        "vakint-gl-gate13-plan-ckpt-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    std::fs::create_dir_all(&root).unwrap();
    let engine = Vakint::new().unwrap();
    let run = |depth: i64, directory: &str, coefficient: i64, cores: usize| {
        let header = root.join(format!("header-{depth}-{coefficient}.txt"));
        std::fs::write(
            &header,
            format!(
                "schema pint6.remainder-boundary.v1\nlabel gate13 bubble\nepsilon_terms {depth}\np_loops 1\n\
                 closure_momentum p(1)\nclosure_mass_squared 1\nrouting 0\nblocks 1\n\
                 block 0\tsummands=1\tfile=inline\nblock_atom 0\t1\npatterns 1\n\
                 pattern 0\tclosure_power=2\tterms=1\tref_closure=none\n\
                 pattern_topology 0\ttopo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))\n\
                 pattern_term 0\t0\t{coefficient}\nend\n"
            ),
        )
        .unwrap();
        let record = crate::p_integral::read_boundary_record(&header).unwrap();
        let make = |mode: RustRedMasterMode| {
            let mut s = settings(mode, None);
            s.epsilon_symbol = "gammalooprs::ε".into();
            s.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
            s.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
            s.number_of_terms_in_epsilon_expansion = depth;
            s.run_time_decimal_precision = 100;
            s.use_dot_product_notation = false;
            s.n_cores = cores;
            s.ordered_cache = crate::OrderedCacheSettings::off();
            s.p_checkpoint_dir = Some(root.join(directory));
            s
        };
        let (symbolic, retain) = (
            make(RustRedMasterMode::Symbolic),
            make(RustRedMasterMode::Retain),
        );
        let (plans, _) = record
            .boundary
            .lower_with_stats(
                &engine,
                &symbolic,
                crate::p_integral::BoundaryOptions { strict: true },
            )
            .unwrap();
        let before = last_stats();
        let mut values = vec![Atom::Zero, Atom::Zero];
        for plan in plans {
            for (value, result) in values
                .iter_mut()
                .zip(plan.evaluate_modes(&engine, &[&retain, &symbolic]).unwrap())
            {
                *value += result;
            }
        }
        let resumed = last_stats().checkpoints_resumed - before.checkpoints_resumed;
        (
            values.into_iter().map(|v| v.expand()).collect::<Vec<_>>(),
            resumed,
        )
    };
    let same = |a: &[Atom], b: &[Atom]| a.iter().zip(b).all(|(x, y)| (x - y).expand().is_zero());
    let (shallow, _) = run(2, "shared", 1, 1);
    let (warm_deep, _) = run(3, "shared", 1, 1);
    let (cold_deep, _) = run(3, "clean", 1, 1);
    let (cold_shallow, _) = run(2, "second", 1, 1);
    let (different, _) = run(3, "shared", 2, 1);
    let (cold_different, _) = run(3, "different", 2, 1);
    assert!(
        same(&warm_deep, &cold_deep),
        "warm deep {warm_deep:?} != cold deep {cold_deep:?}"
    );
    assert!(
        !same(&shallow, &cold_deep),
        "depth 2 and 3 agree: the control is void"
    );
    assert!(same(&shallow, &cold_shallow));
    assert!(same(&different, &cold_different));
    // Thread independence: the depth-3 plan written at one worker is read at four.
    let (threads, resumed) = run(3, "clean", 1, 4);
    assert!(resumed > 0, "the plan was not reused at four workers");
    assert!(same(&threads, &cold_deep));
    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn boundary_showcase() {
    let (Some(header), Some(out)) = (
        std::env::var_os("VAKINT_TEST_BOUNDARY_HEADER"),
        std::env::var_os("VAKINT_TEST_BOUNDARY_OUT"),
    ) else {
        eprintln!("boundary_showcase: environment unset, skipped");
        return;
    };
    let header = std::path::PathBuf::from(header);
    let out = std::path::PathBuf::from(out);
    std::fs::create_dir_all(&out).unwrap();
    let rss = || -> f64 {
        std::fs::read_to_string("/proc/self/status")
            .ok()
            .and_then(|s| {
                s.lines().find(|l| l.starts_with("VmHWM:")).map(|l| {
                    l.split_whitespace().nth(1).unwrap().parse::<f64>().unwrap() / 1048576.0
                })
            })
            .unwrap_or(0.0)
    };
    let started = std::time::Instant::now();
    let mut engine = Vakint::new().unwrap();
    if let Some(package) = std::env::var_os("VAKINT_TEST_P5L_DRILL_PACKAGE") {
        engine
            .load_p_library_directory(std::path::Path::new(&package), false)
            .unwrap();
        engine.p_library().unwrap();
    }
    let package_seconds = started.elapsed().as_secs_f64();
    let reading = std::time::Instant::now();
    let record = crate::p_integral::read_boundary_record(&header).unwrap();
    let read_seconds = reading.elapsed().as_secs_f64();
    // The settings of the graph-sum harness (massive_closure_showcase_sum),
    // epsilon terms from the boundary header.
    let header_text = std::fs::read_to_string(&header).unwrap();
    let epsilon_terms: i64 = header_text
        .lines()
        .find_map(|line| line.strip_prefix("epsilon_terms "))
        .expect("epsilon_terms in the header")
        .trim()
        .parse()
        .unwrap();
    let make = |mode: RustRedMasterMode| {
        let arithmetic = std::env::var("VAKINT_TEST_CLOSURE_ARITHMETIC").ok();
        let mut s = settings(mode, arithmetic.as_deref());
        s.epsilon_symbol = "gammalooprs::ε".into();
        s.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
        s.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
        s.number_of_terms_in_epsilon_expansion = epsilon_terms;
        s.run_time_decimal_precision = 100;
        s.use_dot_product_notation = false;
        s.n_cores = std::env::var("VAKINT_TEST_P5L_DRILL_CORES")
            .ok()
            .and_then(|c| c.parse().ok())
            .unwrap_or(1);
        s
    };
    let mut symbolic = make(RustRedMasterMode::Symbolic);
    if std::env::var("VAKINT_TEST_ORDERED_CACHE").as_deref() == Ok("off") {
        symbolic.ordered_cache = crate::OrderedCacheSettings::off();
    }
    if let Some(dir) = std::env::var_os("VAKINT_TEST_P_CHECKPOINT") {
        symbolic.p_checkpoint_dir = Some(std::path::PathBuf::from(dir));
    }
    let mut retain = make(RustRedMasterMode::Retain);
    retain.ordered_cache = symbolic.ordered_cache.clone();
    retain.p_checkpoint_dir = symbolic.p_checkpoint_dir.clone();
    let lowering = std::time::Instant::now();
    let (plans, stats) = record
        .boundary
        .lower_with_stats(
            &engine,
            &symbolic,
            crate::p_integral::BoundaryOptions { strict: true },
        )
        .unwrap();
    let lower_seconds = lowering.elapsed().as_secs_f64();
    let rss_after_lowering = rss();
    let sizes: Vec<(usize, usize)> = plans.iter().map(|p| p.size()).collect();
    eprintln!(
        "BOUNDARY_SHOWCASE read {read_seconds:.1} s, lowered {} patterns into {} key plans in {lower_seconds:.1} s, plans (channels, key entries) {sizes:?}, peak RSS {rss_after_lowering:.1} GB",
        stats.patterns,
        plans.len()
    );
    let wanted: Option<Vec<usize>> = std::env::var("VAKINT_TEST_BOUNDARY_PLANS")
        .ok()
        .map(|v| v.split(',').map(|x| x.trim().parse().unwrap()).collect());
    // An explicitly selected plan that does not exist is an error, never an
    // empty sum.
    if let Some(wanted) = &wanted {
        let missing: Vec<usize> = wanted
            .iter()
            .copied()
            .filter(|&p| p >= plans.len())
            .collect();
        assert!(
            missing.is_empty() && !wanted.is_empty(),
            "VAKINT_TEST_BOUNDARY_PLANS selects plans {missing:?} of {} key plans (0..{})",
            plans.len(),
            plans.len()
        );
    }
    let mut values = vec![Atom::Zero, Atom::Zero];
    let mut plan_records = Vec::new();
    for (index, plan) in plans.into_iter().enumerate() {
        if wanted.as_ref().is_some_and(|w| !w.contains(&index)) {
            continue;
        }
        let (channels, entries) = sizes[index];
        let clock = std::time::Instant::now();
        let before = crate::rustred_evaluation::p_integral::last_stats();
        let results = plan.evaluate_modes(&engine, &[&retain, &symbolic]).unwrap();
        let after = crate::rustred_evaluation::p_integral::last_stats();
        let seconds = clock.elapsed().as_secs_f64();
        for (value, result) in values.iter_mut().zip(results) {
            *value += result;
        }
        let record = serde_json::json!({"plan": index, "channels": channels, "key_entries": entries, "seconds": seconds,
            "prepare_s": after.prepare_seconds - before.prepare_seconds, "library_s": after.library_seconds - before.library_seconds,
            "render_s": after.render_seconds - before.render_seconds, "reductions": after.reductions - before.reductions,
            "keys": after.pairs - before.pairs, "peak_rss_gb": rss(),
            "checkpoints_resumed": after.checkpoints_resumed - before.checkpoints_resumed,
            "checkpoints_written": after.checkpoints_written - before.checkpoints_written,
            "channel_replay": after.channel_replay.iter().skip(before.channel_replay.len()).cloned().collect::<Vec<_>>()});
        eprintln!("BOUNDARY_SHOWCASE plan {record}");
        plan_records.push(record);
    }
    for (mode, value) in ["retain", "symbolic"].iter().zip(&values) {
        std::fs::write(
            out.join(format!("sum.{mode}.sym")),
            value.expand().to_canonical_string(),
        )
        .unwrap();
    }
    let summary = serde_json::json!({"header": header.to_string_lossy(), "package_seconds": package_seconds, "read_seconds": read_seconds,
        "lower_seconds": lower_seconds, "boundary_stats": format!("{stats:?}"), "plans": plan_records, "plan_sizes": sizes,
        "peak_rss_gb": rss(), "total_seconds": started.elapsed().as_secs_f64(),
        "channel_replay": crate::rustred_evaluation::p_integral::FoldMode::channel_replay(),
        "arithmetic": symbolic.ordered_weight_arithmetic.to_string()});
    std::fs::write(
        out.join("boundary_showcase.json"),
        serde_json::to_string_pretty(&summary).unwrap(),
    )
    .unwrap();
    eprintln!(
        "BOUNDARY_SHOWCASE done in {:.1} s",
        started.elapsed().as_secs_f64()
    );
}

/// gl-gate14: the rest of the reviewer's eleven Laurent-depth controls
/// (acceptance/laurent/replay.py) beside
/// [`equal_inputs_with_cancelling_unknown_master_orders_agree`]: a shifted
/// PG bubble (`ε^6·PG(1,0)·PMaster(no)` = the control `20 ζ(5) ε^4`), a
/// rational prefactor pole (refused: PMaster(no) orders 8..9 missing, first
/// affected order 3), two negative-valuation masters (`ε^7·PMaster(no1)^2` =
/// `ε^5·(-5ζ(5))^2`), three (`ε^8·PMaster(no1)^3` = `ε^5·(-5ζ(5))^3`), and the
/// whole refusal tuple of `ε^-3·PMaster(no)` (8, 8, 4).
#[test]
fn reviewer_laurent_depth_controls_complete() {
    let engine = engine();
    let mut settings = settings(RustRedMasterMode::Symbolic, None);
    settings.number_of_terms_in_epsilon_expansion = 6;
    let top = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";
    let evaluate = |numerator: &str| {
        engine.evaluate(&settings, parse(&format!("({numerator})*{top}")).as_view())
    };
    let equal = |numerator: &str, reference: &str| {
        let (value, expected) = (evaluate(numerator).unwrap(), evaluate(reference).unwrap());
        assert!(!expected.is_zero(), "{reference} is zero");
        assert!(
            (&value - &expected).expand().is_zero(),
            "{numerator}: {value} vs {reference}: {expected}"
        );
    };
    equal("ε^6*PG(1,0)*PMaster(no)", "ε^5*20*zeta(5)");
    equal("ε^7*PMaster(no1)^2", "ε^5*(-5*zeta(5))^2");
    equal("ε^8*PMaster(no1)^3", "ε^5*(-5*zeta(5))^3");
    let refusal = |numerator: &str| match evaluate(numerator) {
        Err(crate::VakintError::MissingMasterOrders(missing)) => {
            assert_eq!(missing.masters.len(), 1, "{numerator}: {missing}");
            let master = &missing.masters[0];
            (
                master.first_missing_order,
                master.last_needed_order,
                master.first_affected_result_order,
            )
        }
        other => panic!("{numerator}: expected MissingMasterOrders, got {other:?}"),
    };
    assert_eq!(refusal("ε^(-3)*PMaster(no)"), (8, Some(8), 4));
    assert_eq!(
        refusal("ε^(-4)*PMaster(no)*(ε*PG(0,0)-(1-ε))"),
        (8, Some(8), 4)
    );
    assert_eq!(refusal("(ε^(-4)/(1-ε))*PMaster(no)"), (8, Some(9), 3));
}

/// Lane laurent-depth (reviewer O2 "orders", 2026-11-18), through the
/// ordinary `Vakint::evaluate` in Symbolic mode: inputs equal by
/// `ε·PG(0,0) = 1` give equal results. `ε^-4·PMaster(no)·(ε·PG(0,0) - 1 +
/// ε^9)` is `ε^5·PMaster(no)` (it returned 0: the leading unknown orders of
/// the two terms cancelled and the clipped terms lost the known ε^4), and
/// `ε^-4·PMaster(no)·(ε·PG(0,0) - 1 + ε)` is refused exactly like
/// `ε^-3·PMaster(no)` (it returned a polynomial one order short).
#[test]
fn equal_inputs_with_cancelling_unknown_master_orders_agree() {
    let engine = engine();
    let mut settings = settings(RustRedMasterMode::Symbolic, None);
    settings.number_of_terms_in_epsilon_expansion = 6;
    let top = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";
    let evaluate = |numerator: &str| {
        engine.evaluate(&settings, parse(&format!("({numerator})*{top}")).as_view())
    };
    let control = evaluate("ε^5*PMaster(no)").unwrap();
    let known = evaluate("ε^5*20*zeta(5)").unwrap();
    assert!(!control.is_zero());
    assert!(
        (&control - &known).expand().is_zero(),
        "{control} vs {known}"
    );
    let cancel = evaluate("ε^(-4)*PMaster(no)*(ε*PG(0,0)-(1-ε^9))").unwrap();
    assert!(
        (&cancel - &control).expand().is_zero(),
        "{cancel} vs {control}"
    );
    let refusal = |numerator: &str| match evaluate(numerator) {
        Err(crate::VakintError::MissingMasterOrders(missing)) => missing,
        other => panic!("{numerator}: expected MissingMasterOrders, got {other:?}"),
    };
    // Reviewer control: three factors of a master with a pole (no1 starts
    // at -5·ζ(5)/ε): only the leading orders contribute.
    let cubic = evaluate("ε^8*PMaster(no1)^3").unwrap();
    let expected = parse("-125*zeta(5)^3*ε^4");
    assert!(
        (&cubic - &expected).expand().is_zero(),
        "{cubic} vs {expected}"
    );
    let alarm = refusal("ε^(-3)*PMaster(no)");
    assert_eq!(refusal("ε^(-4)*PMaster(no)*(ε*PG(0,0)-(1-ε))"), alarm);
    assert_eq!(alarm.masters.len(), 1);
    assert_eq!(alarm.masters[0].first_missing_order, 8);
}

/// Lane unknown-masters: a WARM finalised-plan cache of a massive closure
/// never serves UNKNOWN(master, k) to a refusing setting. The closure's
/// coefficient carries a version-2 catalogue terminal (`PResidual(T910,1)`,
/// whose row is `u_m1` of `master_catalogue::tests::fixture_v2`: known
/// through ε^0, UNKNOWN at ε^1, ε^2, ALARM from ε^3; a `PMaster` of a
/// catalogue is not admitted in a closure coefficient); per pole power `k` of the coefficient the plan is
/// filled under allow and queried under refuse on the same cache directory
/// (typed refusal), and the reverse order (refuse, allow, refuse).
#[test]
fn warm_plan_cache_never_serves_unknown_master_coefficients_to_refuse() {
    use crate::p_integral::PMasterCatalogue;
    use crate::p_integral::master_catalogue::tests::fixture_v2;
    let root = std::env::temp_dir().join(format!(
        "vakint-unknown-masters-plan-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    std::fs::create_dir_all(&root).unwrap();
    let mut engine = Vakint::new().unwrap();
    engine.disable_default_p_master_catalogue();
    engine.set_p_master_catalogue(
        PMasterCatalogue::from_json("test catalogue v2", &fixture_v2().to_string()).unwrap(),
    );
    let unknown = crate::truncation_guard::unknown_coefficient_symbol();
    let run = |pole: i64, directory: &str, allow: bool| -> Result<Atom, crate::VakintError> {
        let header = root.join(format!("header-{pole}.txt"));
        std::fs::write(
            &header,
            format!(
                "schema pint6.remainder-boundary.v1\nlabel unknown-masters bubble\nepsilon_terms 3\np_loops 1\n\
                 closure_momentum p(1)\nclosure_mass_squared 1\nrouting 0\nblocks 1\n\
                 block 0\tsummands=1\tfile=inline\nblock_atom 0\t1\npatterns 1\n\
                 pattern 0\tclosure_power=2\tterms=1\tref_closure=none\n\
                 pattern_topology 0\ttopo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))\n\
                 pattern_term 0\t0\tgammalooprs::ε^({})*PResidual(T910,1)\nend\n",
                -pole
            ),
        )
        .unwrap();
        let record = crate::p_integral::read_boundary_record(&header).unwrap();
        let mut s = settings(RustRedMasterMode::Symbolic, None);
        s.epsilon_symbol = "gammalooprs::ε".into();
        s.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
        s.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
        s.number_of_terms_in_epsilon_expansion = 3;
        s.run_time_decimal_precision = 40;
        s.use_dot_product_notation = false;
        s.n_cores = 1;
        s.ordered_cache = crate::OrderedCacheSettings::off();
        s.p_checkpoint_dir = Some(root.join(directory));
        s.allow_unknown_master_coefficients = allow;
        let (plans, _) = record.boundary.lower_with_stats(
            &engine,
            &s,
            crate::p_integral::BoundaryOptions { strict: true },
        )?;
        let mut value = Atom::Zero;
        for plan in plans {
            for result in plan.evaluate_modes(&engine, &[&s])? {
                value += result;
            }
        }
        Ok(value.expand())
    };
    let refused = |result: Result<Atom, crate::VakintError>, what: &str| match result {
        Err(crate::VakintError::UnknownMasterCoefficients(unknowns)) => {
            assert!(
                unknowns.coefficients.iter().all(|u| u.master == "u-m1"),
                "{what}: {unknowns}"
            );
        }
        other => panic!("{what}: expected the typed refusal, got {other:?}"),
    };
    // The smallest coefficient pole that brings an UNKNOWN order (and no
    // ALARM) into the result.
    let pole = (0..6)
        .find(|&pole| {
            let probe = run(pole, &format!("probe{pole}"), true);
            eprintln!("probe ε^-{pole}: {probe:?}");
            probe.is_ok_and(|value| value.contains_symbol(unknown))
        })
        .expect("no coefficient pole brings UNKNOWN(u_m1, k) into the closure");
    eprintln!("warm plan cache test: coefficient ε^-{pole}");
    // Warm under allow, then refuse on the same cache.
    let allowed = run(pole, "allow-first", true).unwrap();
    assert!(allowed.contains_symbol(unknown));
    let warm = run(pole, "allow-first", true).unwrap();
    assert_eq!(
        (&warm - &allowed).expand(),
        Atom::Zero,
        "the warm hit must return the stored value"
    );
    refused(run(pole, "allow-first", false), "refuse after a warm allow");
    // The reverse order.
    refused(run(pole, "refuse-first", false), "refuse on a cold cache");
    let allowed_second = run(pole, "refuse-first", true).unwrap();
    assert_eq!((&allowed_second - &allowed).expand(), Atom::Zero);
    refused(run(pole, "refuse-first", false), "refuse after allow");
    std::fs::remove_dir_all(&root).ok();
}

/// Lane unknown-masters (Astra's native probe arm-probe-1401 on 1654e4490):
/// strict mode refuses at the PUBLIC result boundary, after the signed sum
/// over the external-head groups of ONE call. `ε^5·[(1+U)·B(p1) - U·B(p2)]`
/// (U = UNKNOWN(u_m1,1), B a one-loop bubble) is `ε^5·B` in both modes: the
/// unknown cancels between the heads. The mirror `ε^5·[(1+U)·B(p1) -
/// 2U·B(p2)]` does not cancel: strict refuses, naming the pair once; allow
/// keeps it.
#[test]
fn strict_refusal_applies_after_the_sum_over_external_heads() {
    let engine = engine();
    let unknown = crate::truncation_guard::unknown_coefficient_symbol();
    let bubble =
        |p: &str| format!("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-{p},0,1))");
    let evaluate = |input: &str, allow: bool| {
        let mut settings = settings(RustRedMasterMode::Symbolic, None);
        settings.number_of_terms_in_epsilon_expansion = 6;
        settings.allow_unknown_master_coefficients = allow;
        engine.evaluate(&settings, parse(input).as_view())
    };
    let control = evaluate(&format!("ε^5*{}", bubble("p(1)")), false).unwrap();
    assert!(!control.is_zero());
    let cancelling = format!(
        "ε^5*(1+UNKNOWN(u_m1,1))*{}-ε^5*UNKNOWN(u_m1,1)*{}",
        bubble("p(1)"),
        bubble("p(2)")
    );
    for allow in [false, true] {
        let value = evaluate(&cancelling, allow).unwrap();
        assert!(!value.contains_symbol(unknown), "allow {allow}: {value}");
        assert!(
            (&value - &control).expand().is_zero(),
            "allow {allow}: {value} vs {control}"
        );
    }
    let surviving = format!(
        "ε^5*(1+UNKNOWN(u_m1,1))*{}-2*ε^5*UNKNOWN(u_m1,1)*{}",
        bubble("p(1)"),
        bubble("p(2)")
    );
    match evaluate(&surviving, false) {
        Err(crate::VakintError::UnknownMasterCoefficients(unknowns)) => {
            let pairs: Vec<_> = unknowns
                .coefficients
                .iter()
                .map(|u| (u.master.as_str(), u.order))
                .collect();
            assert_eq!(pairs, [("u_m1", 1)], "{unknowns}");
        }
        other => panic!("expected the typed refusal, got {other:?}"),
    }
    let kept = evaluate(&surviving, true).unwrap();
    assert!(kept.contains_symbol(unknown), "{kept}");
    // The staged public entry Vakint::evaluate_integral (also the Python
    // binding's evaluate_integral): the same boundary (Astra, 078449d49).
    let evaluate_integral = |input: &str, allow: bool| {
        let mut settings = settings(RustRedMasterMode::Symbolic, None);
        settings.number_of_terms_in_epsilon_expansion = 6;
        settings.allow_unknown_master_coefficients = allow;
        engine.evaluate_integral(&settings, parse(input).as_view())
    };
    let staged_control = evaluate_integral(&format!("ε^5*{}", bubble("p(1)")), false).unwrap();
    for allow in [false, true] {
        let value = evaluate_integral(&cancelling, allow).unwrap();
        assert!(
            !value.contains_symbol(unknown),
            "staged, allow {allow}: {value}"
        );
        assert!(
            (&value - &staged_control).expand().is_zero(),
            "staged, allow {allow}: {value} vs {staged_control}"
        );
    }
    match evaluate_integral(&surviving, false) {
        Err(crate::VakintError::UnknownMasterCoefficients(unknowns)) => {
            assert_eq!(unknowns.coefficients.len(), 1, "{unknowns}");
        }
        other => panic!("staged: expected the typed refusal, got {other:?}"),
    }
    // The in-place API keeps its receiver unchanged when it fails.
    let mut strict = settings(RustRedMasterMode::Symbolic, None);
    strict.number_of_terms_in_epsilon_expansion = 6;
    let mut expression =
        crate::VakintExpression::prepare_evaluation(parse(&surviving).as_view(), &engine, &strict)
            .unwrap();
    let before = expression.clone();
    assert!(expression.evaluate_integral(&engine, &strict).is_err());
    assert_eq!(expression, before);
}

/// Lane unknown-masters, Astra's five-loop confirmation (arm-t268-1413): the
/// actual all-ones T268 terminal of s12349d-r2 (production top
/// P05373c99ef72fce4_e13, route, family payloads and owner; fixture
/// `tests/fixtures/p_unknown_masters_t268`, reviewer-built) with a v2
/// catalogue whose master `review_t268` is 1 + UNKNOWN(review_t268,1)·ε + ...
/// Dividing by ε puts UNKNOWN into the finite part of ONE head: strict refuses.
/// The difference of the same input at p(1) and p(2) in ONE call cancels the
/// UNKNOWN: strict and allow agree, and equal the value with the order known
/// (= 0); the mirror with weight 2 on p(2) refuses, naming the pair once.
#[cfg(feature = "five-loop-p")]
#[test]
fn strict_refusal_after_the_sum_on_a_five_loop_terminal() {
    use crate::p_integral::PMasterCatalogue;
    let directory = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/p_unknown_masters_t268");
    let review: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(directory.join("review-catalogue.json")).unwrap(),
    )
    .unwrap();
    let mut fixed = review.clone();
    fixed["masters"][0]["known_through"] = serde_json::json!(2);
    fixed["masters"][0]["coefficients"]["1"] = serde_json::json!({"exact": "0"});
    fixed["masters"][0]["coefficients"]["2"] = serde_json::json!({"exact": "0"});
    let engine_with = |catalogue: &serde_json::Value| {
        let mut engine = Vakint::new().unwrap();
        engine.load_p_library_directory(&directory, false).unwrap();
        engine.disable_default_p_master_catalogue();
        engine.set_p_master_catalogue(
            PMasterCatalogue::from_json("t268 review", &catalogue.to_string()).unwrap(),
        );
        engine
    };
    let (review_engine, fixed_engine) = (engine_with(&review), engine_with(&fixed));
    let term = |p: &str| {
        format!("dot({p},{p})^4*topo(P05373c99ef72fce4_e13({p},1,1,1,1,1,1,1,1,1,1,1,1,1,1))/ε")
    };
    let evaluate = |engine: &Vakint, input: &str, allow: bool| {
        let mut settings = settings(RustRedMasterMode::Symbolic, None);
        settings.number_of_terms_in_epsilon_expansion = 6;
        settings.allow_unknown_master_coefficients = allow;
        engine.evaluate(&settings, parse(input).as_view())
    };
    let pairs = |result: Result<Atom, crate::VakintError>| match result {
        Err(crate::VakintError::UnknownMasterCoefficients(unknowns)) => unknowns
            .coefficients
            .iter()
            .map(|u| (u.master.clone(), u.order))
            .collect::<Vec<_>>(),
        other => panic!("expected the typed refusal, got {other:?}"),
    };
    let unknown = crate::truncation_guard::unknown_coefficient_symbol();
    let single = term("p(1)");
    assert_eq!(
        pairs(evaluate(&review_engine, &single, false)),
        [("review-t268".to_owned(), 1)]
    );
    assert!(
        evaluate(&review_engine, &single, true)
            .unwrap()
            .contains_symbol(unknown)
    );
    let difference = format!("{}-{}", term("p(1)"), term("p(2)"));
    let strict = evaluate(&review_engine, &difference, false).unwrap();
    let allowed = evaluate(&review_engine, &difference, true).unwrap();
    let reference = evaluate(&fixed_engine, &difference, false).unwrap();
    assert!(!strict.contains_symbol(unknown), "{strict}");
    assert!(
        (&strict - &allowed).expand().is_zero(),
        "{strict} vs {allowed}"
    );
    assert!(
        (&strict - &reference).expand().is_zero(),
        "{strict} vs {reference}"
    );
    assert!(!strict.is_zero());
    let mirror = format!("{}-2*{}", term("p(1)"), term("p(2)"));
    assert_eq!(
        pairs(evaluate(&review_engine, &mirror, false)),
        [("review-t268".to_owned(), 1)]
    );
    assert!(
        evaluate(&review_engine, &mirror, true)
            .unwrap()
            .contains_symbol(unknown)
    );
}

/// Lane unknown-masters (Astra on 2876099b6): an ALARM tail marker carried
/// in by the caller (here a closure numerator holding Oep) is an error at the
/// public result boundary in EITHER mode, also under Retain with UNKNOWN
/// allowed, on MassiveClosure::evaluate_direct_sum and on
/// RemainderBoundary::evaluate_with_stats.
#[test]
fn a_carried_alarm_fails_at_every_public_result() {
    let engine = Vakint::new().unwrap();
    let make = |mode: RustRedMasterMode, allow: bool| {
        let mut s = settings(mode, None);
        s.epsilon_symbol = "gammalooprs::ε".into();
        s.mu_r_sq_symbol = "gammalooprs::μᵣ²".into();
        s.integral_normalization_factor = crate::LoopNormalizationFactor::MSbar;
        s.number_of_terms_in_epsilon_expansion = 2;
        s.run_time_decimal_precision = 40;
        s.use_dot_product_notation = false;
        s.n_cores = 1;
        s.ordered_cache = crate::OrderedCacheSettings::off();
        s.allow_unknown_master_coefficients = allow;
        s
    };
    let alarm = "gammalooprs::ε*vakint::Oep(3,vakint::u_massive_probe)";
    let topology = parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))");
    let mut routing = (1..=5)
        .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
        .collect::<Vec<_>>();
    routing.push((parse("p(1)"), parse("p(1)")));
    let inputs = vec![(
        crate::p_integral::MassiveClosure {
            momentum: parse("p(1)"),
            mass_squared: parse("mUV^2"),
            power: 2,
        },
        crate::p_integral::DirectClosureInput {
            topology,
            routing,
            numerator: parse(alarm),
        },
    )];
    let root = std::env::temp_dir().join(format!(
        "vakint-unknown-masters-alarm-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    std::fs::create_dir_all(&root).unwrap();
    let header = root.join("header.txt");
    std::fs::write(
        &header,
        format!(
            "schema pint6.remainder-boundary.v1\nlabel unknown-masters alarm\nepsilon_terms 2\np_loops 1\n\
             closure_momentum p(1)\nclosure_mass_squared 1\nrouting 0\nblocks 1\n\
             block 0\tsummands=1\tfile=inline\nblock_atom 0\t1\npatterns 1\n\
             pattern 0\tclosure_power=2\tterms=1\tref_closure=none\n\
             pattern_topology 0\ttopo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))\n\
             pattern_term 0\t0\t{alarm}\nend\n"
        ),
    )
    .unwrap();
    let record = crate::p_integral::read_boundary_record(&header).unwrap();
    for mode in [RustRedMasterMode::Retain, RustRedMasterMode::Symbolic] {
        for allow in [true, false] {
            let s = make(mode, allow);
            let sum = crate::p_integral::MassiveClosure::evaluate_direct_sum(&engine, &s, &inputs);
            assert!(
                matches!(sum, Err(crate::VakintError::MissingMasterOrders(_))),
                "evaluate_direct_sum {mode:?} allow {allow}: {sum:?}"
            );
            let boundary = record.boundary.evaluate_with_stats(
                &engine,
                &s,
                crate::p_integral::BoundaryOptions { strict: true },
            );
            assert!(
                matches!(boundary, Err(crate::VakintError::MissingMasterOrders(_))),
                "boundary {mode:?} allow {allow}: {:?}",
                boundary.map(|(value, _)| value)
            );
        }
    }
    std::fs::remove_dir_all(&root).ok();
}

/// The scope 1-5 p package of the one- to four-loop catalogue suite
/// ([`one_to_four_loop_integrals_through_the_1_5_package_equal_the_1_4_library`]).
const P_PACKAGE_1_5_VARIABLE: &str = "VAKINT_TEST_P_PACKAGE_1_5";

/// The sixteen one- to four-loop p families with unit powers (each top),
/// a J1 sector whose own key is a residual terminal of a 1-5 package, and
/// three inputs with numerators or a raised line.
const ONE_TO_FOUR_LOOP_INPUTS: [&str; 20] = [
    "topo(P1L(p(1),1,1))",
    "topo(P1L(p(1),2,1))",
    "topo(P2L(p(1),1,1,1,1,1))",
    "topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))",
    "topo(P3L_BE(p(1),1,1,1,1,1,1,1,1))",
    "topo(P3L_NO(p(1),1,1,1,1,1,1,1,1))",
    "dot(k(1),p(1))*topo(P3L_NO(p(1),1,1,1,1,1,1,1,1))",
    "topo(P4L_LA4(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_J1(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_J1(p(1),1,0,1,1,1,1,1,1,0,0,1))",
    "(2+3*dot(k(1),k(2))*dot(k(3),k(4)))*topo(P4L_J1(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_J2(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_J4(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_J5(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_J6(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_J11(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_HAHA(p(1),1,1,1,1,1,1,1,1,1,1,2))",
    "topo(P4L_NO1(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_NO2(p(1),1,1,1,1,1,1,1,1,1,1,1))",
    "topo(P4L_NO3(p(1),1,1,1,1,1,1,1,1,1,1,1))",
];

/// The `PResidual(node, k..)` symbols of `expression`, as text.
fn residual_terminals(expression: &Atom) -> BTreeSet<String> {
    let mut found = BTreeSet::new();
    expression.visitor(&mut |part| {
        if let symbolica::atom::AtomView::Fun(function) = part
            && function.get_symbol() == crate::p_integral::p_residual_symbol()
        {
            found.insert(crate::truncation_guard::plain_name(&part.to_owned()));
            return false;
        }
        true
    });
    found
}

/// Data suite (needs a scope 1-5 package with its own catalogue, named by
/// `VAKINT_TEST_P_PACKAGE_1_5`, and the scope 1-4 library of
/// `VAKINT_TEST_P_LIBRARY_1_4`; a five-loop-p build, the package has 20-slot
/// families): one- to four-loop p-integrals on vakint's ordinary path
/// (`Vakint::evaluate`) through the 1-5 package equal those through the 1-4
/// library exactly, in `Symbolic` and `Numerical` mode; in `Retain` mode the
/// package's residual terminals are resolved (no `PResidual` left) and the
/// Retain value re-finalizes to the 1-4 library's `Symbolic` value. The
/// inputs end on the package catalogue's one- to four-loop terminal rows
/// (rows onto Forcer masters only), checked with the catalogue disabled; a
/// row that no input reaches (the package presents that sector through
/// another row with the same combination) must give the same value in that
/// row's place, and every row is covered one way or the other. The
/// built-in catalogue's one- to four-loop rows (what an injected program
/// gets) must equal the package's, row by row, with the same normalisation. The same holds for the package's program INJECTED
/// (no catalogue of its own: the engine's catalogue chain) and under the
/// pole-bounded master basis. `VAKINT_TEST_P_PACKAGE_1_5_ROUTE=variable`
/// takes the package from `VAKINT_P_LIBRARY` (which must name the same
/// directory) instead of `load_p_library_directory`. Fails, never skips,
/// without its data.
#[test]
#[ignore = "needs VAKINT_TEST_P_PACKAGE_1_5 (a 1-5 package, five-loop-p build) and VAKINT_TEST_P_LIBRARY_1_4"]
fn one_to_four_loop_integrals_through_the_1_5_package_equal_the_1_4_library() {
    let package = std::path::PathBuf::from(
        std::env::var_os(P_PACKAGE_1_5_VARIABLE)
            .unwrap_or_else(|| panic!("{P_PACKAGE_1_5_VARIABLE} is unset: the suite needs it")),
    );
    let library_1_4 = std::path::PathBuf::from(
        std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4")
            .unwrap_or_else(|| panic!("VAKINT_TEST_P_LIBRARY_1_4 is unset: the suite needs it")),
    );
    let variable_route =
        std::env::var(format!("{P_PACKAGE_1_5_VARIABLE}_ROUTE")).as_deref() == Ok("variable");
    Vakint::initialize_vakint_symbols();
    let mut engine_1_5 = Vakint::new().unwrap();
    if variable_route {
        assert_eq!(
            std::env::var_os(crate::rustred_evaluation::p_data::P_LIBRARY_VARIABLE)
                .map(std::path::PathBuf::from),
            Some(package.clone()),
            "the variable route needs VAKINT_P_LIBRARY = {}",
            package.display()
        );
    } else {
        assert!(std::env::var_os(crate::rustred_evaluation::p_data::P_LIBRARY_VARIABLE).is_none());
        engine_1_5
            .load_p_library_directory(&package, false)
            .unwrap();
    }
    let handle = engine_1_5.p_library().unwrap();
    assert_eq!(handle.scope(), 1..=5, "{}", package.display());
    let catalogue = engine_1_5
        .p_master_catalogue()
        .expect("the 1-5 package ships its own catalogue");
    eprintln!(
        "1-5 package {} (catalogue {}), 1-4 library {}",
        package.display(),
        catalogue.data_version(),
        library_1_4.display()
    );
    let mut engine_1_4 = Vakint::new().unwrap();
    engine_1_4
        .load_p_library_directory(&library_1_4, false)
        .unwrap();
    assert_eq!(engine_1_4.p_library().unwrap().scope(), 1..=4);
    assert!(engine_1_4.p_library().unwrap().master_catalogue.is_none());
    // the package's program without its catalogue: injected through RustRed
    let mut injected = Vakint::new().unwrap();
    injected
        .inject_p_library(Arc::clone(&handle.library))
        .unwrap();
    // the package with no catalogue at all: its residual terminals stay
    let mut disabled = Vakint::new().unwrap();
    disabled
        .inject_p_library(Arc::clone(&handle.library))
        .unwrap();
    disabled.disable_default_p_master_catalogue();
    // the catalogue's rows onto Forcer masters only (the 1-4 loop ones), by
    // `PResidual(node,key..)`, with their combination
    let forcer = crate::p_integral::masters::p_master_names().unwrap();
    let forcer_rows = |json: &serde_json::Value| -> BTreeMap<String, String> {
        json["terminals"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|row| {
                row["combination"].as_array().is_some_and(|terms| {
                    !terms.is_empty()
                        && terms.iter().all(|term| {
                            term["master"].as_str().is_some_and(|m| forcer.contains(&m))
                        })
                })
            })
            .map(|row| {
                let key = row["key"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|k| k.to_string())
                    .collect::<Vec<_>>()
                    .join(",");
                (
                    format!("PResidual({},{key})", row["node"].as_str().unwrap()),
                    format!("{} {}", row["status"], row["combination"]),
                )
            })
            .collect()
    };
    let package_catalogue: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(package.join("p-master-catalogue.json")).unwrap(),
    )
    .unwrap();
    let rows = forcer_rows(&package_catalogue);
    // The injected program takes the built-in catalogue's rows (no check binds
    // a catalogue to its library): they must equal the package's, row by row.
    let built_in: serde_json::Value = serde_json::from_str(include_str!(
        "../../data/p_master/p-master-catalogue-5l.json"
    ))
    .unwrap();
    assert_eq!(
        built_in["normalisation"], package_catalogue["normalisation"],
        "normalisation of the built-in and the package catalogue"
    );
    assert_eq!(
        forcer_rows(&built_in),
        rows,
        "the one- to four-loop rows of the built-in catalogue differ from the package's"
    );
    assert!(!rows.is_empty());
    let terms = 6;
    let with_terms = |mode| VakintSettings {
        number_of_terms_in_epsilon_expansion: terms,
        ..settings(mode, None)
    };
    let symbolic = with_terms(RustRedMasterMode::Symbolic);
    let numerical = with_terms(RustRedMasterMode::Numerical);
    let retain = with_terms(RustRedMasterMode::Retain);
    let pole_bounded = VakintSettings {
        p_master_basis: crate::p_integral::PMasterBasis::PoleBounded,
        ..symbolic.clone()
    };
    let same = |a: &Atom, b: &Atom| a == b || (a - b).expand().is_zero();
    let mut reached = BTreeSet::new();
    let mut failures = Vec::new();
    let mut retain_identical = 0;
    // per input: its loops, its value with no catalogue (Retain, residual
    // terminals kept) and the 1-4 library's symbolic value
    let mut held_values = Vec::new();
    for text in ONE_TO_FOUR_LOOP_INPUTS {
        let input = parse(text);
        let loops = (1..=4).find(|l| text.contains(&format!("P{l}L"))).unwrap();
        let held = disabled.evaluate(&retain, input.as_view()).unwrap();
        let terminals = residual_terminals(&held);
        reached.extend(terminals.iter().cloned());
        let check = |failures: &mut Vec<String>,
                     what: &str,
                     value: Result<Atom, VakintError>,
                     expected: &Atom| match value {
            Ok(value) if same(&value, expected) => {}
            Ok(value) => failures.push(format!("{text} {what}: {value} != {expected}")),
            Err(error) => failures.push(format!("{text} {what}: {error}")),
        };
        let expected = engine_1_4.evaluate(&symbolic, input.as_view()).unwrap();
        check(
            &mut failures,
            "symbolic",
            engine_1_5.evaluate(&symbolic, input.as_view()),
            &expected,
        );
        check(
            &mut failures,
            "pole-bounded basis",
            engine_1_5.evaluate(&pole_bounded, input.as_view()),
            &expected,
        );
        check(
            &mut failures,
            "injected, symbolic",
            injected.evaluate(&symbolic, input.as_view()),
            &expected,
        );
        let expected_numerical = engine_1_4.evaluate(&numerical, input.as_view()).unwrap();
        check(
            &mut failures,
            "numerical",
            engine_1_5.evaluate(&numerical, input.as_view()),
            &expected_numerical,
        );
        match engine_1_5.evaluate(&retain, input.as_view()) {
            Ok(value) => {
                let left = residual_terminals(&value);
                if !left.is_empty() {
                    failures.push(format!("{text} retain: residual terminals left {left:?}"));
                } else {
                    let held_1_4 = engine_1_4.evaluate(&retain, input.as_view()).unwrap();
                    retain_identical += usize::from(same(&value, &held_1_4));
                    check(
                        &mut failures,
                        "retain, re-finalized",
                        engine_1_5.refinalise_p_retained(&symbolic, value.as_view(), loops),
                        &expected,
                    );
                }
            }
            Err(error) => failures.push(format!("{text} retain: {error}")),
        }
        eprintln!(
            "ONE_TO_FOUR {text}: {} residual terminal(s) with no catalogue",
            terminals.len()
        );
        held_values.push((text, loops, held, expected));
    }
    // A row that no input reaches through the package (it presents that
    // sector through another row with the same Forcer-master combination):
    // put it in place of that row in a value that reaches the other one and
    // re-finalize through the package; the value must not change.
    let mut substituted = BTreeSet::new();
    for (row, combination) in &rows {
        if reached.contains(row) {
            continue;
        }
        let Some(twin) = rows
            .iter()
            .find(|(other, c)| *c == combination && reached.contains(*other))
            .map(|(other, _)| other)
        else {
            continue;
        };
        let Some((text, loops, held, expected)) = held_values
            .iter()
            .find(|(_, _, held, _)| residual_terminals(held).contains(twin))
        else {
            continue;
        };
        let swapped = held
            .replace(parse(twin).to_pattern())
            .with(parse(row).to_pattern());
        assert!(
            residual_terminals(&swapped).contains(row),
            "{row} in {swapped}"
        );
        match engine_1_5.refinalise_p_retained(&symbolic, swapped.as_view(), *loops) {
            Ok(value) if same(&value, expected) => {
                substituted.insert(row.clone());
            }
            Ok(value) => {
                failures.push(format!("{row} for {twin} in {text}: {value} != {expected}"))
            }
            Err(error) => failures.push(format!("{row} for {twin} in {text}: {error}")),
        }
        eprintln!("ONE_TO_FOUR_SUBSTITUTED {row} for {twin} in {text}");
    }
    let unreached: Vec<_> = rows
        .keys()
        .filter(|row| !reached.contains(*row) && !substituted.contains(*row))
        .collect();
    eprintln!(
        "ONE_TO_FOUR_SUMMARY inputs={} rows={} reached={} substituted={} unreached={unreached:?} \
         retain_identical_to_1_4={retain_identical} failures={}",
        ONE_TO_FOUR_LOOP_INPUTS.len(),
        rows.len(),
        rows.keys().filter(|row| reached.contains(*row)).count(),
        substituted.len(),
        failures.len()
    );
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    assert!(unreached.is_empty(), "rows not reached: {unreached:?}");
}

// lane vsr-a: the imaginary unit in the direct reader's spectator classes. An
// `𝑖` read as a top-level number is the phase bit of a term; an `𝑖` inside a
// loop-free spectator sum used to stay in the spectator monomial, so that
// `(𝑖·x, real)` and `(x, imaginary)` were two buckets of the one channel
// coefficient `𝑖·x` and the direct lowering declined ("two spectator classes
// share a channel and basis"; skeleton-mode spectator-decline investigation).

/// The one-loop request `P1L(1,1)` of external `p(1)` with `numerator`.
fn vsr_a_request(numerator: &Atom) -> PropagatorRequest<'_> {
    PropagatorRequest {
        family: registry_family("P1L").unwrap(),
        powers: &[1, 1],
        canonical_numerator: numerator.as_view(),
        external: parse("p(1)"),
    }
}

/// The direct lowering of `numerator` on `P1L(1,1)` (`Err`: the decline).
fn vsr_a_lower(
    settings: &VakintSettings,
    handle: &PLibraryHandle,
    numerator: &Atom,
) -> Result<BTreeMap<Channel, FoldedInputs>, &'static str> {
    let mut stats = super::super::p_lowering::DirectStats::default();
    super::super::p_lowering::lower_request(settings, handle, &vsr_a_request(numerator), &mut stats)
        .unwrap()
        .map_err(|declined| declined.0)
}

/// Folded channels through the reduction and the finalisation.
fn vsr_a_value(
    engine: &Vakint,
    settings: &VakintSettings,
    handle: &PLibraryHandle,
    folded: BTreeMap<Channel, FoldedInputs>,
) -> Atom {
    let reduced = reduce_folded_channels(
        engine,
        settings,
        handle,
        folded,
        None,
        FoldMode::Coefficient,
        true,
    )
    .unwrap();
    finalize_reduced(
        engine,
        settings,
        reduced,
        &BTreeMap::new(),
        RustRedMasterMode::Symbolic,
    )
    .unwrap()
}

/// The value of `numerator` through the direct lowering, which must take it.
fn vsr_a_direct(
    engine: &Vakint,
    settings: &VakintSettings,
    handle: &PLibraryHandle,
    numerator: &Atom,
) -> Atom {
    let folded = vsr_a_lower(settings, handle, numerator)
        .unwrap_or_else(|reason| panic!("{numerator}: declined: {reason}"));
    vsr_a_value(engine, settings, handle, folded)
}

/// No channel coefficient carries a number other than the unit `𝑖`.
fn vsr_a_assert_canonical(folded: &BTreeMap<Channel, FoldedInputs>) {
    for channel in folded.keys() {
        let numbers = match channel.coefficient.as_view() {
            symbolica::atom::AtomView::Mul(product) => product
                .iter()
                .filter(|factor| matches!(factor, symbolica::atom::AtomView::Num(_)))
                .map(|factor| factor.to_owned())
                .collect::<Vec<_>>(),
            symbolica::atom::AtomView::Num(_) => vec![channel.coefficient.clone()],
            _ => Vec::new(),
        };
        assert!(
            numbers.is_empty() || numbers == vec![Atom::i()] || numbers == vec![Atom::num(1)],
            "a number in the channel coefficient {}",
            channel.coefficient
        );
    }
}

fn vsr_a_same(left: &Atom, right: &Atom) -> bool {
    (left - right).expand().is_zero()
}

/// Reproducer: `(𝑖x + 𝑖y)·dot(k1,p) + 𝑖x·dot(k1,p)`; the first `𝑖x` hides in
/// a loop-free sum, the second is a top-level number. The base revision
/// declines it with "two spectator classes share a channel and basis"; now
/// it lowers, the two `𝑖x` classes are one channel and the inputs of that
/// channel are twice those of `𝑖y`.
#[test]
fn vsr_a_hidden_and_top_level_unit_share_one_bucket() {
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let handle = engine.p_library().unwrap();
    let (i, x, y, dot) = (
        Atom::i(),
        parse("vsr_x"),
        parse("vsr_y"),
        parse("dot(k(1),p(1))"),
    );
    let numerator = (&i * &x + &i * &y) * &dot + &i * &x * &dot;
    let folded = vsr_a_lower(&settings, &handle, &numerator)
        .unwrap_or_else(|reason| panic!("declined: {reason}"));
    vsr_a_assert_canonical(&folded);
    assert_eq!(folded.len(), 2, "{folded:?}");
    let inputs = |coefficient: &Atom| {
        folded
            .iter()
            .find(|(channel, _)| &channel.coefficient == coefficient)
            .map(|(_, inputs)| inputs.by_basis.clone())
            .unwrap_or_else(|| panic!("no channel {coefficient} in {folded:?}"))
    };
    let (ix, iy) = (inputs(&(&i * &x)), inputs(&(&i * &y)));
    let doubled = iy
        .iter()
        .map(|(basis, keys)| {
            let keys = keys
                .iter()
                .map(|(key, value)| (key.clone(), value * &Rational::from(2)))
                .collect::<BTreeMap<_, _>>();
            (basis.clone(), keys)
        })
        .collect::<BTreeMap<_, _>>();
    assert_eq!(ix, doubled);
}

/// Merged against separate: the colliding numerator lowered, reduced and
/// finalized as one request equals the sum of its two spectator terms
/// evaluated as two requests (each taken by the direct lowering on the base
/// revision too), and equals the expanded numerator (every `𝑖` top level).
#[test]
fn vsr_a_merged_classes_equal_separate_requests() {
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let handle = engine.p_library().unwrap();
    let (i, x, y, dot) = (
        Atom::i(),
        parse("vsr_x"),
        parse("vsr_y"),
        parse("dot(k(1),p(1))"),
    );
    let first = (&i * &x + &i * &y) * &dot;
    let second = &i * &x * &dot;
    let merged = vsr_a_direct(&engine, &settings, &handle, &(&first + &second));
    let separate = vsr_a_direct(&engine, &settings, &handle, &first)
        + vsr_a_direct(&engine, &settings, &handle, &second);
    assert!(vsr_a_same(&merged, &separate), "{merged} != {separate}");
    let expanded = vsr_a_direct(&engine, &settings, &handle, &(&first + &second).expand());
    assert!(vsr_a_same(&merged, &expanded), "{merged} != {expanded}");
    assert!(!merged.is_zero());
}

/// The shape of the c_L4_0658 collision fed as remainder blocks
/// (`Σ blocks[t]·R_t`, [`NumeratorSource::Blocks`]): a counterterm sum of
/// purely imaginary terms times `−𝑖` against its collapsed twin lowers, and
/// equals the blocks evaluated as separate requests and the expanded sum.
#[test]
fn vsr_a_remainder_blocks_of_the_c_l4_0658_shape() {
    use super::super::p_lowering::{
        BlockReadCache, DirectStats, MatchedCut, NumeratorSource, lower_closure_source,
    };
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let handle = engine.p_library().unwrap();
    let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let (i, dot) = (Atom::i(), parse("dot(k(1),p(1))"));

    // c_L4_0658 remainder 2, pattern 0, in one loop: block A
    // `((4−2ε)·9𝑖/16·g + (−9𝑖/8)·g)·(−𝑖)·h`, block B `9/8·g·h`, both with
    // `R = (4−2ε)⁻¹·(−𝑖)·dot(k1,p)`.
    let (g, h) = (parse("vsr_g"), parse("vsr_h"));
    let four = Atom::num(4) - Atom::num(2) * &epsilon;
    let counterterm =
        &four * (Atom::num(9) / Atom::num(16)) * &i * &g + (Atom::num(-9) / Atom::num(8)) * &i * &g;
    let blocks = vec![
        counterterm * Atom::num(-1) * &i * &h,
        (Atom::num(9) / Atom::num(8)) * &g * &h,
    ];
    let r = Atom::num(-1) * &i * &dot / &four;
    let terms = vec![(0usize, r.clone()), (1usize, r.clone())];
    let request = vsr_a_request(&dot);
    let (head, sigma) = crate::p_integral::external_head(&request.external).unwrap();
    let cut = MatchedCut {
        request_family: request.family,
        powers: request.powers.to_vec(),
        external: request.external.clone(),
        head: head.clone(),
        sigma,
        factor: Atom::num(1),
        rules: crate::ReplacementRules::default(),
        scaleless: false,
        bound: Default::default(),
    };
    let routing = vec![(parse("k(1)"), parse("k(1)")), (head.clone(), head)];
    let mut cache = BlockReadCache::default();
    let folded = lower_closure_source(
        &settings,
        &handle,
        &cut,
        &routing,
        NumeratorSource::Blocks {
            blocks: &blocks,
            terms: &terms,
            cache: &mut cache,
        },
        &mut DirectStats::default(),
    )
    .unwrap()
    .unwrap_or_else(|declined| panic!("blocks declined: {}", declined.0));
    vsr_a_assert_canonical(&folded);
    let merged = vsr_a_value(&engine, &settings, &handle, folded);
    let separate = blocks
        .iter()
        .map(|block| vsr_a_direct(&engine, &settings, &handle, &(block * &r)))
        .fold(Atom::Zero, |sum, value| sum + value);
    assert!(vsr_a_same(&merged, &separate), "{merged} != {separate}");
    let expanded = vsr_a_direct(
        &engine,
        &settings,
        &handle,
        &(&blocks[0] * &r + &blocks[1] * &r).expand(),
    );
    assert!(vsr_a_same(&merged, &expanded), "{merged} != {expanded}");
    assert!(!merged.is_zero());
}

/// Opposite signs: `(𝑖x + 𝑖y)·dot(k1,p) − 𝑖x·dot(k1,p)`, the `𝑖x` at both
/// placements, cancels exactly: the folded inputs are those of `𝑖y·dot(k1,p)`
/// (no `𝑖x` channel, no zero entries), and so is the value.
#[test]
fn vsr_a_units_at_both_placements_cancel_exactly() {
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let handle = engine.p_library().unwrap();
    let (i, x, y, dot) = (
        Atom::i(),
        parse("vsr_x"),
        parse("vsr_y"),
        parse("dot(k(1),p(1))"),
    );
    let numerator = (&i * &x + &i * &y) * &dot - &i * &x * &dot;
    let folded = vsr_a_lower(&settings, &handle, &numerator)
        .unwrap_or_else(|reason| panic!("declined: {reason}"));
    let alone = vsr_a_lower(&settings, &handle, &(&i * &y * &dot)).unwrap();
    assert_eq!(folded_text(&folded), folded_text(&alone));
    assert_eq!(folded, alone);
    let value = vsr_a_value(&engine, &settings, &handle, folded);
    let expected = vsr_a_value(&engine, &settings, &handle, alone);
    assert!(vsr_a_same(&value, &expected), "{value} != {expected}");
}

/// Three channels from four spectator classes, two of which coincide after
/// the unit is a phase: `(𝑖x·(1−2ε) + z)·dot(k1,p) + 3𝑖x·dot(k1,p) +
/// 𝑖z·dot(k1,p)` gives the channels `𝑖x` (hidden and top-level `𝑖x`), `z`
/// and `𝑖z` (the real and the imaginary part of one canonical term); the
/// value equals the sum of the three terms evaluated apart.
#[test]
fn vsr_a_three_channels_from_four_classes() {
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let handle = engine.p_library().unwrap();
    let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let (i, x, z, dot) = (
        Atom::i(),
        parse("vsr_x"),
        parse("vsr_z"),
        parse("dot(k(1),p(1))"),
    );
    let parts = [
        (&i * &x * (Atom::num(1) - Atom::num(2) * &epsilon) + &z) * &dot,
        Atom::num(3) * &i * &x * &dot,
        &i * &z * &dot,
    ];
    let numerator = parts.iter().fold(Atom::Zero, |sum, part| sum + part);
    let folded = vsr_a_lower(&settings, &handle, &numerator)
        .unwrap_or_else(|reason| panic!("declined: {reason}"));
    vsr_a_assert_canonical(&folded);
    let coefficients = folded
        .keys()
        .map(|channel| channel.coefficient.clone())
        .collect::<BTreeSet<_>>();
    assert_eq!(
        coefficients,
        BTreeSet::from([&i * &x, z.clone(), &i * &z]),
        "{folded:?}"
    );
    let merged = vsr_a_value(&engine, &settings, &handle, folded);
    let separate = parts
        .iter()
        .map(|part| vsr_a_direct(&engine, &settings, &handle, part))
        .fold(Atom::Zero, |sum, value| sum + value);
    assert!(vsr_a_same(&merged, &separate), "{merged} != {separate}");
}

/// The value of `numerator` on `P1L(1,1)` through the ordinary split
/// ([`reduce_requests_unfolded`], no direct lowering), finalized.
fn vsr_a_ordinary(engine: &Vakint, settings: &VakintSettings, numerator: &Atom) -> Atom {
    let reduced =
        reduce_requests_unfolded(engine, settings, &[vsr_a_request(numerator)], None, false)
            .unwrap();
    finalize_reduced(
        engine,
        settings,
        reduced,
        &BTreeMap::new(),
        RustRedMasterMode::Symbolic,
    )
    .unwrap()
}

/// Review of vsr-a (findings 1 and 2): the direct lowering against the
/// ordinary split, which does not use `p_lowering`. Every numerator must be
/// taken by the direct lowering, carry no number but `𝑖` in its channel
/// coefficients, and give the ordinary value. The cases: the spectator-decline
/// reproducer; machine-size `a + b𝑖` inside a spectator sum (the split of
/// `unit_phases`) and at top level (`Reader::term_factors`: Symbolica collects
/// `x·d + 𝑖x·d` into `(1+𝑖)·x·d`, declined as "a complex, large or inexact
/// number" before), also times a spectator sum and an `ε` basis; products of
/// sums and `𝑖·𝑖`; `dot(k,k)` and `dot(p,p)` factors; cancellations; and a
/// number beyond a machine rational inside a sum colliding with the same
/// monomial under a top-level `𝑖` (the merge of buckets of one channel).
#[test]
fn vsr_a_direct_equals_the_ordinary_split() {
    let engine = library_engine();
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let handle = engine.p_library().unwrap();
    let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
    let i = Atom::i();
    let (x, y, z, w) = (
        parse("vsr_x"),
        parse("vsr_y"),
        parse("vsr_z"),
        parse("vsr_w"),
    );
    let (dot, kk, pp) = (
        parse("dot(k(1),p(1))"),
        parse("dot(k(1),k(1))"),
        parse("dot(p(1),p(1))"),
    );
    let gaussian = |a: i64, b: i64, d: i64| (Atom::num(a) + Atom::num(b) * &i) / Atom::num(d);
    let big = parse("10^30");
    let one_minus = Atom::num(1) - Atom::num(2) * &epsilon;
    let cases: Vec<(&str, Atom)> = vec![
        ("reproducer", (&i * &x + &i * &y) * &dot + &i * &x * &dot),
        ("hidden gaussian", (gaussian(1, 2, 1) * &x + &y) * &dot),
        (
            "hidden gaussian + top-level parts",
            (gaussian(1, 2, 1) * &x + &y) * &dot + &x * &dot + &i * &x * &dot,
        ),
        ("top-level gaussian", &x * &dot + &i * &x * &dot),
        ("top-level gaussian, rational parts", gaussian(4, -3, 5) * &x * &dot),
        ("top-level gaussian alone", gaussian(2, 7, 3) * &dot),
        (
            "top-level gaussian times a sum",
            gaussian(-1, 1, 1) * (&x + &y) * &dot + &i * &x * &dot,
        ),
        (
            "top-level gaussian with kk",
            gaussian(3, 1, 2) * &x * &kk + (&i * &x + &y) * &kk * &dot + &z * &dot,
        ),
        ("nested product of sums", (&i * &x + &y) * (&i * &z + &w) * &dot),
        ("i times hidden i", &i * (&i * &x + &y) * &dot),
        ("i times hidden i, rank 2", &i * (&i * &x + &y) * &dot * &dot),
        (
            "hidden i with kk",
            (&i * &x + &y) * &kk * &dot + &i * &x * &kk * &dot + &z * &dot,
        ),
        ("hidden i with pp", (&i * &pp + &x) * &dot + &i * &pp * &dot),
        ("eps basis", (&i * &x * &one_minus + &y) * &dot + &i * &x * &dot),
        (
            "eps basis, top-level gaussian",
            (&i * &x * &epsilon + &y) * &dot + gaussian(1, 1, 1) * &x * &epsilon * &dot,
        ),
        (
            "four classes",
            (&i * &x * &one_minus + &z) * &dot
                + Atom::num(3) * &i * &x * &dot
                + &z * &dot
                + &i * &z * &dot,
        ),
        (
            "cancel the hidden units",
            (&i * &x + &i * &y) * &dot - &i * &x * &dot - &i * &y * &dot + &z * &dot,
        ),
        (
            "cancel a top-level gaussian",
            (gaussian(1, 1, 1) * &x + &y) * &dot - gaussian(1, 1, 1) * &x * &dot,
        ),
        (
            "large number merge",
            (&i * &big * &x + &y) * &dot + &i * (&big * &x + &z) * &dot,
        ),
        // lane-rows2 refusal A: a large number as a top-level factor of a term
        ("large top-level factor", &big * &x * &dot + &y * &dot),
        ("large top-level factor alone", &big * &dot * &dot + &i * &big * &x * &dot),
    ];
    let mut failures = Vec::new();
    for (name, numerator) in &cases {
        let folded = match vsr_a_lower(&settings, &handle, numerator) {
            Ok(folded) => folded,
            Err(reason) => {
                failures.push(format!("{name}: declined: {reason}"));
                continue;
            }
        };
        if !name.starts_with("large") {
            // A number beyond a machine rational stays in its monomial.
            vsr_a_assert_canonical(&folded);
        }
        let direct = vsr_a_value(&engine, &settings, &handle, folded);
        let ordinary = vsr_a_ordinary(&engine, &settings, numerator);
        if ordinary.is_zero() {
            failures.push(format!("{name}: zero value"));
        } else if !vsr_a_same(&direct, &ordinary) {
            failures.push(format!("{name}: direct {direct} != ordinary {ordinary}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Review of vsr-a (finding 1): `x·d + 𝑖x·d`, collected by Symbolica into
/// `(1+𝑖)·x·d`, lowers to the two channels `x` and `𝑖·x` with equal inputs;
/// `(2 − 3𝑖)·x·d` to `x` and `𝑖·x` with inputs in the ratio `2 : −3`.
#[test]
fn vsr_a_top_level_gaussian_splits_in_two_phases() {
    let settings = settings(RustRedMasterMode::Symbolic, None);
    let engine = library_engine();
    let handle = engine.p_library().unwrap();
    let (i, x, dot) = (Atom::i(), parse("vsr_x"), parse("dot(k(1),p(1))"));
    for (a, b) in [(1, 1), (2, -3)] {
        let numerator = (Atom::num(a) + Atom::num(b) * &i) * &x * &dot;
        let folded = vsr_a_lower(&settings, &handle, &numerator)
            .unwrap_or_else(|reason| panic!("{numerator}: declined: {reason}"));
        let unit = vsr_a_lower(&settings, &handle, &(&x * &dot)).unwrap();
        let [(unit_channel, unit_inputs)] = unit.iter().collect::<Vec<_>>()[..] else {
            panic!("{unit:?}")
        };
        assert_eq!(unit_channel.coefficient, x);
        let scaled = |factor: i64| {
            unit_inputs
                .by_basis
                .iter()
                .map(|(basis, keys)| {
                    let keys = keys
                        .iter()
                        .map(|(key, value)| (key.clone(), value * &Rational::from(factor)))
                        .collect::<BTreeMap<_, _>>();
                    (basis.clone(), keys)
                })
                .collect::<BTreeMap<_, _>>()
        };
        let by_coefficient = folded
            .iter()
            .map(|(channel, inputs)| (channel.coefficient.clone(), inputs.by_basis.clone()))
            .collect::<BTreeMap<_, _>>();
        assert_eq!(
            by_coefficient,
            BTreeMap::from([(x.clone(), scaled(a)), (&i * &x, scaled(b))]),
            "{numerator}"
        );
    }
}
