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
    std::env::var_os("VAKINT_P_DIRECT_STRICT").is_some_and(|value| value == "1")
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

/// A number the direct reader declines ("a complex, large or inexact
/// number"); the ordinary path takes it exactly.
const LARGE: &str = "10^40";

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
        "large",
    );
    assert_eq!(count(&take(), Site::DirectClosureDeclined), 1);

    // The direct sum of both: one decline.
    let sum = MassiveClosure::evaluate_direct_sum(&VAKINT, &s, &inputs).unwrap();
    assert_eq!(count(&take(), Site::DirectSumDeclined), 1);
    assert_equal(&sum, &(&values[0] + &values[1]));
    assert_refused(
        in_strict_scope(|| MassiveClosure::evaluate_direct_sum(&VAKINT, &s, &inputs)),
        Site::DirectSumDeclined,
        "closure 1",
    );
    take();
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
        "large",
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
/// any attempt of the direct reader, with the same value.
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
    assert!(
        counts.keys().all(|key| !key.starts_with("fallback:")),
        "{counts:?}"
    );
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
        "large",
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

/// massive.rs `finalize_with_catalogue` (V17) and laurent.rs
/// `monomial_term` (V19): a spectator with a symbolic denominator in ε is
/// finalised jointly with Symbolica's generic series; strict refuses it at
/// the first of the two sites. A rational spectator is finalised factored.
#[test]
fn a_joint_finalisation_is_counted_and_refused_when_strict() {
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
    let factored = parse(&format!("dot(k(1),p(1))/(3-2*ε)*{topology}"));
    let joint = parse(&format!("dot(k(1),p(1))/(muvsq-ε)*{topology}"));
    take();
    MassiveClosure::evaluate_batch(&engine, &s, &[(c.clone(), factored.clone())]).unwrap();
    let counts = take();
    eprintln!("ROUTE_CENSUS factored {counts:?}");
    assert!(count(&counts, Site::FinalizeFactored) >= 1);
    assert_eq!(count(&counts, Site::FinalizeJointExpansion), 0);
    in_strict_scope(|| MassiveClosure::evaluate_batch(&engine, &s, &[(c.clone(), factored)]))
        .unwrap();
    take();
    let value = MassiveClosure::evaluate_batch(&engine, &s, &[(c.clone(), joint.clone())]).unwrap();
    assert!(!value[0].is_zero());
    let counts = take();
    eprintln!("ROUTE_CENSUS joint {counts:?}");
    assert!(count(&counts, Site::FinalizeJointExpansion) >= 1);
    assert!(count(&counts, Site::SeriesGeneric) >= 1);
    assert_refused(
        in_strict_scope(|| MassiveClosure::evaluate_batch(&engine, &s, &[(c.clone(), joint)])),
        Site::FinalizeJointExpansion,
        "factored finalisation",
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
