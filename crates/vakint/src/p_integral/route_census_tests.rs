//! The fallback sites of the p-integral paths reached by small inputs: each
//! is counted outside strict mode (the value that of the other route) and
//! refused, naming the site, inside a strict scope ([`super`]).
use std::collections::BTreeMap;
use std::sync::LazyLock;

use symbolica::atom::{Atom, AtomCore};

use super::{Site, StrictScope, in_strict_scope, snapshot, take};
use crate::p_integral::{
    BoundaryOptions, DirectClosureInput, MassiveClosure, P_FAMILIES, PropagatorRequest,
    RemainderBoundary,
};
use crate::rustred_evaluation::RustRedMasterMode;
use crate::symbols::S;
use crate::utils::vakint_macros::vk_parse;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions, Vakint,
    VakintError, VakintSettings,
};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| Vakint::new().unwrap());

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

/// The counts of the calling thread (reset) as a map with zero defaults.
fn count(counts: &BTreeMap<&'static str, u64>, site: Site) -> u64 {
    counts.get(site.key()).copied().unwrap_or(0)
}

/// Whether the environment makes every thread strict (the tests of the
/// non-strict behaviour do not apply then).
fn environment_strict() -> bool {
    super::strict_environment() || std::env::var_os("VAKINT_P_DIRECT_STRICT").is_some()
}

/// No `fallback:` key among `counts`.
fn assert_no_fallback(counts: &BTreeMap<&'static str, u64>) {
    assert!(
        counts.keys().all(|key| !key.starts_with("fallback:")),
        "{counts:?}"
    );
}

fn assert_refused<T: std::fmt::Debug>(result: Result<T, VakintError>, site: Site, reason: &str) {
    match result {
        Err(VakintError::StrictFallback {
            site: refused,
            reason: text,
        }) => {
            assert_eq!(refused, site.key(), "{text}");
            assert!(text.contains(reason), "{site:?}: {text}");
        }
        other => panic!("{site:?}: expected a strict refusal, got {other:?}"),
    }
}

fn assert_equal(left: &Atom, right: &Atom) {
    assert!(
        (left - right).expand().is_zero(),
        "\n left: {left}\nright: {right}"
    );
}

/// RustRed alone (symbolic masters), G-scheme, as the massive-closure tests.
fn closure_settings() -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::GScheme,
        n_cores: 1,
        number_of_terms_in_epsilon_expansion: 2,
        use_dot_product_notation: true,
        ..Default::default()
    }
}

fn closure() -> MassiveClosure {
    MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: Atom::one(),
        power: 2,
    }
}

/// A one-loop bubble cut, closed by the vacuum momentum `k(2) = p(1)`.
fn input(numerator: &str) -> DirectClosureInput {
    DirectClosureInput {
        topology: parse("topo(prop(1,edge(0,1),k(1),0,1)*prop(2,edge(0,1),p(1)-k(1),0,1))"),
        routing: vec![(S.k.call(2), S.p.call(1)), (S.k.call(1), S.k.call(1))],
        numerator: parse(numerator),
    }
}

/// A number the direct reader declines ("a complex or inexact number": a
/// complex number beyond a machine word; a large REAL rational is read
/// exactly since lane-rows2's refusal A); the ordinary path takes it exactly.
const LARGE: &str = "10^40*(1+2*𝑖)";

/// massive.rs `evaluate_direct_batch` (V1) and `evaluate_direct_sum` (V23):
/// the declined closure takes the ordinary path, `10^40` times the value of
/// the lowered one; strict refuses it.
#[test]
fn a_declined_direct_closure_is_counted_and_refused_when_strict() {
    if environment_strict() {
        return;
    }
    let s = closure_settings();
    let c = closure();
    let inputs = [(c.clone(), input("1")), (c.clone(), input(LARGE))];
    take();
    let values = MassiveClosure::evaluate_direct_batch(&VAKINT, &s, &inputs).unwrap();
    let counts = take();
    eprintln!("ROUTE_CENSUS direct batch {counts:?}");
    assert!(!values[0].is_zero());
    assert_equal(&values[1], &(&values[0] * parse(LARGE)));
    assert_eq!(count(&counts, Site::DirectClosure), 1);
    assert_eq!(count(&counts, Site::DirectClosureDeclined), 1);
    // The value of the other route, explicitly.
    let ordinary =
        MassiveClosure::evaluate_batch(&VAKINT, &s, &[(c.clone(), input(LARGE).ordinary())])
            .unwrap();
    assert_equal(&values[1], &ordinary[0]);
    take();
    // Strict: the first closure alone is fine, the declined one is refused.
    let strict = in_strict_scope(|| {
        MassiveClosure::evaluate_direct_batch(&VAKINT, &s, &inputs[..1]).unwrap()
    });
    assert_equal(&strict[0], &values[0]);
    assert_refused(
        in_strict_scope(|| MassiveClosure::evaluate_direct_batch(&VAKINT, &s, &inputs)),
        Site::DirectClosureDeclined,
        "complex",
    );
    assert_eq!(count(&take(), Site::DirectClosureDeclined), 1);

    // The direct sum of both: one decline, named with its reason.
    let sum = MassiveClosure::evaluate_direct_sum(&VAKINT, &s, &inputs).unwrap();
    let counts = take();
    assert_eq!(count(&counts, Site::DirectSumDeclined), 1);
    assert_eq!(count(&counts, Site::DirectSumDirect), 1);
    assert_equal(&sum, &(&values[0] + &values[1]));
    assert_refused(
        in_strict_scope(|| MassiveClosure::evaluate_direct_sum(&VAKINT, &s, &inputs)),
        Site::DirectSumDeclined,
        "closure 1 of a direct sum: a complex or inexact number",
    );
    take();
    // The same for several modes at once.
    let modes = MassiveClosure::evaluate_direct_sum_modes(&VAKINT, &[&s, &s], &inputs).unwrap();
    assert_eq!(count(&take(), Site::DirectSumDeclined), 1);
    assert_equal(&modes[0], &sum);
    assert_equal(&modes[1], &sum);
    assert_refused(
        in_strict_scope(|| MassiveClosure::evaluate_direct_sum_modes(&VAKINT, &[&s, &s], &inputs)),
        Site::DirectSumDeclined,
        "complex",
    );
    take();
}

/// massive.rs `evaluate_direct_batch` / `evaluate_direct_sum(_modes)`
/// (review finding 1): a closure with an analytic weight takes the analytic
/// path (`evaluate_raised_direct`, as `RemainderBoundary`), a route in both
/// modes: the same value as the boundary and as `evaluate_batch`, no
/// `fallback:` count, and strict accepts it.
#[test]
fn an_analytic_direct_closure_is_a_route_in_both_modes() {
    if environment_strict() {
        return;
    }
    let s = closure_settings();
    let c = closure();
    for numerator in ["ep(k(2),1)*ep(k(1),1)/ε^4", "ep(k(1),1)*dot(k(1),p(1))/ε^2"] {
        let inputs = [(c.clone(), input(numerator))];
        take();
        let reference = MassiveClosure::evaluate_batch(
            &VAKINT,
            &s,
            &[(c.clone(), input(numerator).ordinary())],
        )
        .unwrap()
        .pop()
        .unwrap();
        assert!(!reference.is_zero());
        let boundary = RemainderBoundary::from_direct(&c, &input(numerator))
            .evaluate(&VAKINT, &s, BoundaryOptions::default())
            .unwrap();
        assert_equal(&boundary, &reference);
        take();
        for strict in [false, true] {
            let _scope = StrictScope::set(strict);
            let batch = MassiveClosure::evaluate_direct_batch(&VAKINT, &s, &inputs).unwrap();
            let counts = take();
            eprintln!("ROUTE_CENSUS analytic closure strict={strict} {numerator}: {counts:?}");
            assert_equal(&batch[0], &reference);
            assert_eq!(count(&counts, Site::DirectClosureAnalytic), 1, "{counts:?}");
            assert_eq!(count(&counts, Site::DirectClosure), 0, "{counts:?}");
            assert_no_fallback(&counts);
            let sum = MassiveClosure::evaluate_direct_sum(&VAKINT, &s, &inputs).unwrap();
            let counts = take();
            assert_equal(&sum, &reference);
            assert_eq!(count(&counts, Site::DirectClosureAnalytic), 1, "{counts:?}");
            assert_no_fallback(&counts);
            let modes =
                MassiveClosure::evaluate_direct_sum_modes(&VAKINT, &[&s, &s], &inputs).unwrap();
            let counts = take();
            assert_equal(&modes[0], &reference);
            assert_equal(&modes[1], &reference);
            assert_eq!(count(&counts, Site::DirectClosureAnalytic), 1, "{counts:?}");
            assert_no_fallback(&counts);
        }
    }
}

/// boundary.rs (V6/vakint-02): a declined pattern is counted and expanded on
/// the ordinary path; the scope (with default options) refuses it; the old
/// per-call `BoundaryOptions::strict` still refuses with its old error.
#[test]
fn a_declined_boundary_pattern_is_counted_and_refused_when_strict() {
    if environment_strict() {
        return;
    }
    let s = closure_settings();
    let c = closure();
    let plain = RemainderBoundary::from_direct(&c, &input("1"));
    let large = RemainderBoundary::from_direct(&c, &input(LARGE));
    take();
    let (reference, stats) = plain
        .evaluate_with_stats(&VAKINT, &s, BoundaryOptions::default())
        .unwrap();
    assert!(stats.declined.is_empty());
    let counts = take();
    assert_eq!(count(&counts, Site::BoundaryPatternDirect), 1);
    assert_eq!(count(&counts, Site::BoundaryPatternDeclined), 0);
    let (value, stats) = large
        .evaluate_with_stats(&VAKINT, &s, BoundaryOptions::default())
        .unwrap();
    assert_eq!(stats.declined.len(), 1);
    let counts = take();
    eprintln!("ROUTE_CENSUS boundary {counts:?}");
    assert_eq!(count(&counts, Site::BoundaryPatternDeclined), 1);
    assert_equal(&value, &(&reference * parse(LARGE)));
    // Strict scope, default options.
    let strict = in_strict_scope(|| {
        plain
            .evaluate_with_stats(&VAKINT, &s, BoundaryOptions::default())
            .unwrap()
            .0
    });
    assert_equal(&strict, &reference);
    assert_refused(
        in_strict_scope(|| large.evaluate(&VAKINT, &s, BoundaryOptions::default())),
        Site::BoundaryPatternDeclined,
        "complex",
    );
    // The per-call option alone: the old error, now counted.
    take();
    match large.evaluate(&VAKINT, &s, BoundaryOptions { strict: true }) {
        Err(VakintError::InvalidIntegralFormat(text)) => {
            assert!(text.contains("strict mode"), "{text}")
        }
        other => panic!("expected the per-call strict error, got {other:?}"),
    }
    assert_eq!(count(&take(), Site::BoundaryPatternDeclined), 1);
}

/// boundary.rs (V5/vakint-01): a pattern with an analytic weight takes the
/// analytic path, counted as a route; under strict it is classified before
/// any attempt of the direct reader, with the same value. (The reader
/// declines these patterns anyway, so the strict order only skips one failing
/// attempt; what this shows is that strict does not refuse them.)
#[test]
fn an_analytic_boundary_pattern_is_a_route_in_both_modes() {
    if environment_strict() {
        return;
    }
    let s = closure_settings();
    let c = closure();
    let analytic = RemainderBoundary::from_direct(&c, &input("ep(k(2),1)*ep(k(1),1)/ε^4"));
    take();
    let (value, stats) = analytic
        .evaluate_with_stats(&VAKINT, &s, BoundaryOptions::default())
        .unwrap();
    assert!(stats.declined.is_empty());
    assert!(stats.analytic_seconds > 0.);
    let counts = take();
    eprintln!("ROUTE_CENSUS analytic {counts:?}");
    assert_eq!(count(&counts, Site::BoundaryAnalyticWeight), 1);
    assert_eq!(count(&counts, Site::BoundaryPatternDeclined), 0);
    assert!(count(&counts, Site::RaisedCut) >= 1);
    let (strict, stats) = in_strict_scope(|| {
        analytic
            .evaluate_with_stats(&VAKINT, &s, BoundaryOptions::default())
            .unwrap()
    });
    assert!(stats.declined.is_empty());
    assert_equal(&strict, &value);
    let counts = take();
    assert_eq!(count(&counts, Site::BoundaryAnalyticWeight), 1);
    assert_eq!(count(&counts, Site::BoundaryPatternDirect), 0);
    assert_no_fallback(&counts);
}

/// Integration of vsr-b and vsr-c: a loop-free pattern (a one-loop remainder
/// cut at its closing line) is the route `BoundaryLoopFree` in both modes;
/// a strict scope does not refuse it as a declined pattern, and its value is
/// the lenient one (which vsr-b's tests compare with the expanded path).
#[test]
fn a_loop_free_boundary_pattern_is_a_route_in_both_modes() {
    if environment_strict() {
        return;
    }
    let s = closure_settings();
    let boundary = RemainderBoundary::new(
        "loops=1",
        parse("p(1)"),
        parse("msq"),
        vec![(parse("k(1)"), Atom::num(-1) * parse("p(1)"))],
        vec![parse("dot(k(1),k(1))+x")],
        vec![
            crate::p_integral::BoundaryPattern {
                topology: parse("1"),
                closure_power: 2,
                terms: vec![(0, parse("y"))],
            },
            crate::p_integral::BoundaryPattern {
                topology: parse("dot(p(1),p(1))^-1"),
                closure_power: 1,
                terms: vec![(0, parse("-2"))],
            },
        ],
    )
    .unwrap();
    take();
    let (value, stats) = boundary
        .evaluate_with_stats(&VAKINT, &s, BoundaryOptions::default())
        .unwrap();
    assert!(stats.declined.is_empty());
    assert_eq!(stats.local, 2);
    assert!(!value.is_zero());
    let counts = take();
    eprintln!("ROUTE_CENSUS loop-free {counts:?}");
    assert_eq!(count(&counts, Site::BoundaryLoopFree), 2);
    assert_eq!(count(&counts, Site::BoundaryAnalyticWeight), 0);
    assert_no_fallback(&counts);
    let (strict, stats) = in_strict_scope(|| {
        boundary
            .evaluate_with_stats(&VAKINT, &s, BoundaryOptions::default())
            .unwrap()
    });
    assert!(stats.declined.is_empty());
    assert_equal(&strict, &value);
    let counts = take();
    assert_eq!(count(&counts, Site::BoundaryLoopFree), 2);
    assert_no_fallback(&counts);
}

/// A plain request on a fresh library (empty request memo): the closure
/// that reduces one request through `reduce_requests`.
fn request_engine() -> Vakint {
    let mut engine = Vakint::new().unwrap();
    engine
        .inject_p_library(rustred::propagator::testing::one_loop_reference_library().unwrap())
        .unwrap();
    engine
}

fn p1l() -> &'static crate::p_integral::PFamilyData {
    P_FAMILIES
        .iter()
        .find(|family| family.name == "P1L")
        .unwrap()
}

/// rustred p_integral.rs (V7, review findings 2 and 8): strict refuses a
/// declined plain request on its first route (an empty memo), and a memo
/// entry made by the ordinary split after a decline is counted at every hit
/// and never served under strict, also through `fold_requests`, which looks
/// the memo up itself on beta/vakint-reciprocal-lines.
#[test]
fn a_declined_request_is_refused_on_its_first_route_and_from_the_memo() {
    if environment_strict() {
        return;
    }
    let engine = request_engine();
    let settings = closure_settings();
    let handle = engine.p_library().unwrap();
    let numerator = parse(&format!("{LARGE}*dot(k(1),p(1))"));
    let request = PropagatorRequest {
        family: p1l(),
        powers: &[1, 1],
        canonical_numerator: numerator.as_view(),
        external: parse("p(1)"),
    };
    let fold = || {
        crate::rustred_evaluation::p_integral::fold_requests(
            &handle,
            &settings,
            std::slice::from_ref(&request),
        )
    };
    take();
    // First route, nothing memoised: the decline itself is refused.
    assert_refused(
        in_strict_scope(|| {
            crate::rustred_evaluation::p_integral::reduce_requests(
                &engine,
                &settings,
                std::slice::from_ref(&request),
                None,
            )
        }),
        Site::RequestDeclined,
        "the direct reader declined",
    );
    assert_eq!(count(&take(), Site::RequestDeclined), 1);
    assert_eq!(handle.request_memo().hits, 0);
    // Not strict: the ordinary split, memoised; the next fold is a memo hit,
    // counted at the same site.
    let first = fold().unwrap();
    assert_eq!(count(&take(), Site::RequestDeclined), 1);
    let hits = handle.request_memo().hits;
    let second = fold().unwrap();
    assert_eq!(handle.request_memo().hits, hits + 1);
    assert_eq!(count(&take(), Site::RequestDeclined), 1);
    assert_eq!(first, second);
    // Strict, through fold_requests: the memoised entry is not served.
    assert_refused(
        in_strict_scope(fold),
        Site::RequestDeclined,
        "the direct reader declined",
    );
    assert_eq!(handle.request_memo().hits, hits + 1);
    take();
}

/// rustred p_integral.rs `fold_request` (V7): a plain request the direct
/// reader declines takes the ordinary split (`10^40` times the value of the
/// lowered request); strict refuses it. A non-integer coefficient is read
/// again over rationals (counted as a widening, never refused).
#[test]
fn a_declined_plain_request_is_counted_and_refused_when_strict() {
    if environment_strict() {
        return;
    }
    let mut engine = Vakint::new().unwrap();
    engine
        .inject_p_library(rustred::propagator::testing::one_loop_reference_library().unwrap())
        .unwrap();
    let settings = closure_settings();
    let family = P_FAMILIES
        .iter()
        .find(|family| family.name == "P1L")
        .unwrap();
    let reduce = |numerator: &str| {
        let numerator = parse(numerator);
        let request = PropagatorRequest {
            family,
            powers: &[1, 1],
            canonical_numerator: numerator.as_view(),
            external: parse("p(1)"),
        };
        crate::rustred_evaluation::p_integral::reduce_requests(&engine, &settings, &[request], None)
            .map(|values| {
                Atom::add_many(values.into_values().flatten().map(|value| {
                    value.value().into_owned() * parse("w").pow(Atom::num(value.scale_power))
                }))
            })
    };
    take();
    let plain = reduce("dot(k(1),p(1))").unwrap();
    let counts = take();
    assert_eq!(count(&counts, Site::RequestDirect), 1);
    assert_eq!(count(&counts, Site::RequestDeclined), 0);
    let large = reduce(&format!("{LARGE}*dot(k(1),p(1))")).unwrap();
    let counts = take();
    eprintln!("ROUTE_CENSUS request {counts:?}");
    assert_eq!(count(&counts, Site::RequestDeclined), 1);
    assert_equal(&large, &(&plain * parse(LARGE)));
    assert_refused(
        in_strict_scope(|| reduce(&format!("{LARGE}*dot(k(1),p(1))"))),
        Site::RequestDeclined,
        "complex",
    );
    take();
    // A widening, allowed under strict.
    let third = in_strict_scope(|| reduce("1/3*dot(k(1),p(1))")).unwrap();
    let counts = take();
    eprintln!("ROUTE_CENSUS widening {counts:?}");
    assert_eq!(count(&counts, Site::ReadI128ToRational), 1);
    assert_eq!(count(&counts, Site::RequestDirect), 1);
    assert_equal(&third, &(&plain / Atom::num(3)));
}

/// parts.rs `numerator_parts` (V8): a numerator the grouped split does not
/// take is expanded whole (the parts of its expansion, which the grouped split
/// takes); strict refuses it.
#[test]
fn an_expanded_split_is_counted_and_refused_when_strict() {
    if environment_strict() {
        return;
    }
    let family = P_FAMILIES
        .iter()
        .find(|family| family.name == "P2L")
        .unwrap();
    let external = parse("p(1)");
    let split = |numerator: &Atom| {
        crate::p_integral::parts::split_parts(&PropagatorRequest {
            family,
            powers: &[1, 1, 1, 1, 1],
            canonical_numerator: numerator.as_view(),
            external: external.clone(),
        })
    };
    let numerator = parse("(2-ε)^-1*(dot(k(1),p(1))*(2-ε)^-1+1)*dot(k(2),k(2))");
    let expanded = numerator.expand();
    take();
    let reference = split(&expanded).unwrap();
    assert_eq!(count(&take(), Site::PartsExpanded), 0);
    let parts = split(&numerator).unwrap();
    assert_eq!(count(&take(), Site::PartsExpanded), 1);
    assert_eq!(parts, reference);
    assert_refused(
        in_strict_scope(|| split(&numerator)),
        Site::PartsExpanded,
        "grouped split",
    );
    assert_eq!(in_strict_scope(|| split(&expanded)).unwrap(), reference);
    take();
}

/// massive.rs `finalize_with_catalogue` (V17; lane vsr-d): a value with a
/// spectator takes the route of the spectator's form, decided before any
/// expansion, in and out of a strict scope: factored for a rational spectator
/// with monomial symbolic denominators, joint for a symbolic sum in a
/// denominator (whose generic series strict refuses at its own site). Before
/// lane vsr-d every spectator tried the factored route first and fell back
/// (`fallback:vakint_finalize_joint_expansion`).
#[test]
fn a_spectator_takes_the_route_of_its_form() {
    if environment_strict() {
        return;
    }
    let mut engine = Vakint::new().unwrap();
    engine
        .inject_p_library(rustred::propagator::testing::one_loop_reference_library().unwrap())
        .unwrap();
    let s = VakintSettings {
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: 6,
        ..closure_settings()
    };
    let c = closure();
    let topology = "topo(prop(1,edge(0,1),k(1),0,1)*prop(2,edge(0,1),p(1)-k(1),0,1))";
    let factored = parse(&format!("dot(k(1),p(1))/(3-2*ε)/nf^2*{topology}"));
    let joint = parse(&format!("dot(k(1),p(1))/(3*nf-6)*{topology}"));
    let generic = parse(&format!("dot(k(1),p(1))/(muvsq-ε)*{topology}"));
    for (numerator, site) in [
        (&factored, Site::FinalizeFactored),
        (&joint, Site::FinalizeJoint),
    ] {
        take();
        let value =
            MassiveClosure::evaluate_batch(&engine, &s, &[(c.clone(), numerator.clone())]).unwrap();
        let counts = take();
        eprintln!("ROUTE_CENSUS {site:?} {counts:?}");
        assert!(count(&counts, site) >= 1);
        assert_no_fallback(&counts);
        let strict = in_strict_scope(|| {
            MassiveClosure::evaluate_batch(&engine, &s, &[(c.clone(), numerator.clone())])
        })
        .unwrap();
        assert_eq!(value, strict);
        let counts = take();
        assert!(count(&counts, site) >= 1);
        assert_no_fallback(&counts);
    }
    let value = MassiveClosure::evaluate_batch(&engine, &s, &[(c.clone(), generic.clone())]);
    assert!(!value.unwrap()[0].is_zero());
    let counts = take();
    eprintln!("ROUTE_CENSUS generic {counts:?}");
    assert!(count(&counts, Site::FinalizeJoint) >= 1);
    assert_eq!(count(&counts, Site::FinalizeFactored), 0);
    assert_refused(
        in_strict_scope(|| MassiveClosure::evaluate_batch(&engine, &s, &[(c.clone(), generic)])),
        Site::SeriesGeneric,
        "exact rational series declined",
    );
    take();
}

/// laurent.rs `monomial_term` (V19): a rational factor with a symbolic
/// denominator in ε is expanded with Symbolica's generic series; strict
/// refuses it.
#[test]
fn a_generic_series_is_counted_and_refused_when_strict() {
    if environment_strict() {
        return;
    }
    let epsilon = crate::utils::vakint_macros::vk_symbol!("ε");
    let expand = || {
        crate::p_integral::laurent::expand(&Atom::num(1), &parse("1/(muvsq-ε)"), epsilon, 2)
    };
    take();
    let value = expand().unwrap();
    assert!(!value.is_zero());
    let counts = take();
    eprintln!("ROUTE_CENSUS generic {counts:?}");
    assert!(count(&counts, Site::SeriesGeneric) >= 1);
    assert_refused(
        in_strict_scope(expand),
        Site::SeriesGeneric,
        "exact rational series declined",
    );
    take();
}

/// vakint's own worker threads (`map_ordered`) inherit the strict scope and
/// hand their counts back to the caller's thread.
#[test]
fn workers_inherit_the_scope_and_return_their_counts() {
    std::thread::spawn(|| {
        take();
        let seen = in_strict_scope(|| {
            crate::rustred_evaluation::map_ordered(3, &[0, 1, 2, 3, 4, 5], |_, _| {
                super::route(Site::RaisedCut);
                super::in_scope()
            })
        });
        assert!(seen.iter().all(|strict| *strict));
        let outside = crate::rustred_evaluation::map_ordered(2, &[0, 1], |_, _| super::in_scope());
        assert!(outside.iter().all(|strict| !*strict));
        assert_eq!(take(), BTreeMap::from([(Site::RaisedCut.key(), 6)]));
        // A refusal on a worker reaches the caller as a value of the map.
        let refused = {
            let _scope = StrictScope::enter();
            crate::rustred_evaluation::map_ordered(2, &[0, 1], |_, _| {
                super::fallback(Site::SeriesGeneric, || "worker".into())
            })
        };
        assert!(refused.iter().all(Result::is_err));
        assert_eq!(snapshot().get(Site::SeriesGeneric.key()), Some(&2));
        take();
    })
    .join()
    .unwrap();
}

/// Run the test `name` of this binary again in a child process with the
/// environment variable `variable=1` (and without the other strict variable),
/// and check that it passed there.
fn rerun_with(name: &str, variable: &str) {
    let other = if variable == super::STRICT_ENV {
        "VAKINT_P_DIRECT_STRICT"
    } else {
        super::STRICT_ENV
    };
    let output = std::process::Command::new(std::env::current_exe().unwrap())
        .args([name, "--exact", "--nocapture", "--test-threads", "1"])
        .env(variable, "1")
        .env_remove(other)
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success() && stdout.contains("1 passed"),
        "{name} with {variable}=1:\n{stdout}\n{stderr}"
    );
    eprintln!("ROUTE_CENSUS rerun {name} with {variable}=1: passed");
}

/// Review finding 4: `VAKINT_P_DIRECT_STRICT=1` keeps its old meaning. It
/// makes the boundary's pattern decline an error with the old error type
/// (`InvalidIntegralFormat`), and nothing else: a declined direct closure
/// still takes the ordinary path (counted), the thread is not strict.
#[test]
fn the_old_environment_variable_keeps_its_boundary_meaning() {
    if std::env::var_os("VAKINT_P_DIRECT_STRICT").is_none() {
        return rerun_with(
            "p_integral::route_census::site_tests::the_old_environment_variable_keeps_its_boundary_meaning",
            "VAKINT_P_DIRECT_STRICT",
        );
    }
    assert!(!super::strict());
    let s = closure_settings();
    let c = closure();
    take();
    match RemainderBoundary::from_direct(&c, &input(LARGE)).evaluate(
        &VAKINT,
        &s,
        BoundaryOptions::default(),
    ) {
        Err(VakintError::InvalidIntegralFormat(text)) => {
            assert!(text.contains("(strict mode)"), "{text}")
        }
        other => panic!("expected the old boundary error, got {other:?}"),
    }
    assert_eq!(count(&take(), Site::BoundaryPatternDeclined), 1);
    let values =
        MassiveClosure::evaluate_direct_batch(&VAKINT, &s, &[(c.clone(), input(LARGE))]).unwrap();
    assert!(!values[0].is_zero());
    assert_eq!(count(&take(), Site::DirectClosureDeclined), 1);
}

/// `VAKINT_STRICT=1` makes every thread strict (the scope's meaning), and a
/// scope lifted with `StrictScope::set(false)` does not lift it.
#[test]
fn the_strict_environment_variable_makes_every_thread_strict() {
    if !super::strict_environment() {
        return rerun_with(
            "p_integral::route_census::site_tests::the_strict_environment_variable_makes_every_thread_strict",
            super::STRICT_ENV,
        );
    }
    assert!(super::strict());
    assert!(!super::in_scope());
    assert!(std::thread::spawn(super::strict).join().unwrap());
    let _lifted = StrictScope::set(false);
    assert!(super::strict());
    let s = closure_settings();
    let c = closure();
    assert_refused(
        MassiveClosure::evaluate_direct_batch(&VAKINT, &s, &[(c.clone(), input(LARGE))]),
        Site::DirectClosureDeclined,
        "complex",
    );
    assert_refused(
        RemainderBoundary::from_direct(&c, &input(LARGE)).evaluate(
            &VAKINT,
            &s,
            BoundaryOptions::default(),
        ),
        Site::BoundaryPatternDeclined,
        "complex",
    );
    // A first route stays fine.
    MassiveClosure::evaluate_direct_batch(&VAKINT, &s, &[(c, input("1"))]).unwrap();
    take();
}

/// Review finding 8: each site test fails when its site alone is removed
/// from the sources (`with_site_removed`: no count, no refusal there), so
/// every listed site is shown to be what its test detects.
#[test]
fn every_site_test_fails_with_its_site_removed() {
    if environment_strict() {
        return;
    }
    let cases: &[(Site, fn())] = &[
        (
            Site::DirectClosureDeclined,
            a_declined_direct_closure_is_counted_and_refused_when_strict,
        ),
        (
            Site::DirectClosure,
            a_declined_direct_closure_is_counted_and_refused_when_strict,
        ),
        (
            Site::DirectSumDeclined,
            a_declined_direct_closure_is_counted_and_refused_when_strict,
        ),
        (
            Site::DirectSumDirect,
            a_declined_direct_closure_is_counted_and_refused_when_strict,
        ),
        (
            Site::DirectClosureAnalytic,
            an_analytic_direct_closure_is_a_route_in_both_modes,
        ),
        (
            Site::BoundaryPatternDeclined,
            a_declined_boundary_pattern_is_counted_and_refused_when_strict,
        ),
        (
            Site::BoundaryPatternDirect,
            a_declined_boundary_pattern_is_counted_and_refused_when_strict,
        ),
        (
            Site::BoundaryAnalyticWeight,
            an_analytic_boundary_pattern_is_a_route_in_both_modes,
        ),
        (
            Site::RaisedCut,
            an_analytic_boundary_pattern_is_a_route_in_both_modes,
        ),
        (
            Site::BoundaryLoopFree,
            a_loop_free_boundary_pattern_is_a_route_in_both_modes,
        ),
        (
            Site::RequestDeclined,
            a_declined_request_is_refused_on_its_first_route_and_from_the_memo,
        ),
        (
            Site::RequestDeclined,
            a_declined_plain_request_is_counted_and_refused_when_strict,
        ),
        (
            Site::RequestDirect,
            a_declined_plain_request_is_counted_and_refused_when_strict,
        ),
        (
            Site::ReadI128ToRational,
            a_declined_plain_request_is_counted_and_refused_when_strict,
        ),
        (
            Site::PartsExpanded,
            an_expanded_split_is_counted_and_refused_when_strict,
        ),
        (Site::FinalizeFactored, a_spectator_takes_the_route_of_its_form),
        (Site::FinalizeJoint, a_spectator_takes_the_route_of_its_form),
        (
            Site::SeriesGeneric,
            a_generic_series_is_counted_and_refused_when_strict,
        ),
    ];
    // Green first: each test passes with every site in place.
    for (_, test) in cases {
        test();
        take();
    }
    let mut passed = Vec::new();
    for (site, test) in cases {
        let outcome = std::panic::catch_unwind(|| super::with_site_removed(*site, test));
        take();
        eprintln!(
            "ROUTE_CENSUS removed {:?}: the test {}",
            site,
            if outcome.is_err() {
                "fails (red)"
            } else {
                "PASSES"
            }
        );
        if outcome.is_ok() {
            passed.push(*site);
        }
    }
    assert!(
        passed.is_empty(),
        "passed with their site removed: {passed:?}"
    );
}

/// Merge with beta/vakint-stages (review finding 3): the staged twin of
/// `evaluate_direct_batch` counts and refuses a declined closure as the
/// control does, and takes an analytic closure as a route.
#[test]
fn the_staged_direct_twin_counts_and_refuses_as_the_direct_batch() {
    if environment_strict() {
        return;
    }
    use crate::p_integral::stages::{LowerOptions, RemnantPolicy};
    let s = closure_settings();
    let c = closure();
    let options = LowerOptions {
        remnant: RemnantPolicy::evaluate_all(),
        ..Default::default()
    };
    let inputs = [(c.clone(), input("1")), (c.clone(), input(LARGE))];
    take();
    MassiveClosure::lower_direct_staged(&VAKINT, &s, &inputs, &options).unwrap();
    let counts = take();
    eprintln!("ROUTE_CENSUS staged direct {counts:?}");
    assert_eq!(count(&counts, Site::DirectClosure), 1);
    assert_eq!(count(&counts, Site::DirectClosureDeclined), 1);
    let refused = in_strict_scope(|| {
        MassiveClosure::lower_direct_staged(&VAKINT, &s, &inputs, &options)
    })
    .map(|_| ())
    .unwrap_err()
    .to_string();
    assert!(
        refused.contains(Site::DirectClosureDeclined.key()) && refused.contains("complex"),
        "{refused}"
    );
    take();
    for numerator in ["ep(k(2),1)*ep(k(1),1)/ε^4", "ep(k(1),1)*dot(k(1),p(1))/ε^2"] {
        in_strict_scope(|| {
            MassiveClosure::lower_direct_staged(&VAKINT, &s, &[(c.clone(), input(numerator))], &options)
        })
        .unwrap();
        let counts = take();
        eprintln!("ROUTE_CENSUS staged analytic {numerator}: {counts:?}");
        assert_eq!(count(&counts, Site::DirectClosureAnalytic), 1, "{counts:?}");
        assert_no_fallback(&counts);
    }
}
