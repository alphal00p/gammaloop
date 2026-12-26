use std::cell::Cell;

use super::*;
use crate::{
    EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions, VakintExpression,
    vakint_parse,
};

fn settings(mode: RustRedMasterMode, nterms: i64) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { master_mode: mode },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: nterms,
        form_exe_path: "/outcome-tests-must-not-call-form".into(),
        ..Default::default()
    }
}

fn symbolic(nterms: i64) -> VakintSettings {
    settings(RustRedMasterMode::Symbolic, nterms)
}

/// The one term of `input`, in canonical form.
fn term(engine: &Vakint, input: &str) -> VakintTerm {
    let settings = symbolic(3);
    let mut expression = VakintExpression::try_from(vakint_parse!(input).unwrap()).unwrap();
    expression
        .canonicalize(&settings, &engine.topologies, false)
        .unwrap();
    assert_eq!(expression.0.len(), 1, "{input}");
    expression.0.remove(0)
}

fn massless() -> VakintTerm {
    VakintTerm {
        integral: vakint_parse!("topo(prop(1,edge(1,1),k(1),0,2))").unwrap(),
        numerator: vakint_parse!("dot(k(1),k(1))").unwrap(),
        vectors: Vec::new(),
    }
}

fn outcomes(
    engine: &Vakint,
    settings: &VakintSettings,
    terms: &[VakintTerm],
) -> Vec<IntegralOutcome> {
    engine
        .evaluate_integral_outcomes(settings, terms)
        .unwrap()
        .into_iter()
        .map(Result::unwrap)
        .collect()
}

/// The sum that the old call gives for `term` alone.
fn alone(engine: &Vakint, settings: &VakintSettings, term: &VakintTerm) -> Atom {
    let mut expression = VakintExpression(vec![term.clone()]);
    expression.evaluate_integral(engine, settings).unwrap();
    Atom::from(expression).expand()
}

/// `d (k^2 - m^2) - 2 k^2` over `(k^2 - m^2)^2` is a total derivative. Both
/// signs of the mass term are tried, since the metric is a convention here.
fn total_derivative(engine: &Vakint, sign: &str) -> VakintTerm {
    let epsilon = symbolic(3).epsilon_symbol;
    term(
        engine,
        &format!("((2-2*{epsilon})*dot(k(1),k(1)){sign}(4-2*{epsilon})*muvsq)*topo(I1L(muvsq,2))"),
    )
}

#[test]
fn every_term_has_its_outcome_in_its_place() {
    let engine = Vakint::new().unwrap();
    let settings = symbolic(2);
    let mut zero_numerator = term(&engine, "topo(I1L(muvsq,2))");
    zero_numerator.numerator =
        vakint_parse!("(dot(k(1),k(1))+1)^2-dot(k(1),k(1))^2-2*dot(k(1),k(1))-1").unwrap();
    assert!(
        !zero_numerator.numerator.is_zero(),
        "zero only once expanded"
    );
    let terms = [
        term(&engine, "topo(I1L(muvsq,2))"),
        massless(),
        zero_numerator,
        term(&engine, "dot(k(1),k(2))*topo(I2L(muvsq,2,2,0))"),
        term(&engine, "topo(I2L(muvsq,2,2,2))"),
        term(&engine, "dot(k(1),k(2))*topo(I2L(muvsq,2,1,1))"),
    ];
    let found = outcomes(&engine, &settings, &terms);
    assert_eq!(found.len(), terms.len());
    let reasons: Vec<_> = found.iter().map(IntegralOutcome::zero_reason).collect();
    assert_eq!(
        reasons,
        [
            None,
            Some(ZeroReason::NoScale),
            Some(ZeroReason::ZeroNumerator),
            Some(ZeroReason::OddNumerator),
            Some(ZeroReason::AboveWindow { first_order: 0 }),
            None,
        ]
    );
    for (term, outcome) in terms.iter().zip(found) {
        assert_eq!(
            outcome.into_atom().expand(),
            alone(&engine, &settings, term)
        );
    }
}

#[test]
fn an_exactly_zero_reduction_is_confirmed() {
    let engine = Vakint::new().unwrap();
    for nterms in [2, 4] {
        let settings = symbolic(nterms);
        let terms = ["+", "-"].map(|sign| total_derivative(&engine, sign));
        let reasons: Vec<_> = outcomes(&engine, &settings, &terms)
            .iter()
            .map(IntegralOutcome::zero_reason)
            .collect();
        assert_eq!(
            reasons
                .iter()
                .filter(|reason| **reason == Some(ZeroReason::ZeroReduction))
                .count(),
            1,
            "{reasons:?}"
        );
        assert_eq!(reasons.iter().filter(|reason| reason.is_none()).count(), 1);
    }
}

/// The first order is the one that a longer window shows.
#[test]
fn the_first_order_above_the_window_is_the_true_one() {
    let engine = Vakint::new().unwrap();
    let epsilon = symbolic(1).epsilon_symbol;
    for (loops, input) in [
        (1, "topo(I1L(muvsq,3))".to_owned()),
        (1, format!("{epsilon}^3*topo(I1L(muvsq,1))")),
        (2, "topo(I2L(muvsq,2,2,2))".to_owned()),
        (2, format!("{epsilon}^2*topo(I2L(muvsq,2,2,1))")),
        (3, "topo(I3L(muvsq,2,2,2,2,2,2))".to_owned()),
    ] {
        let term = term(&engine, &input);
        let nterms = 1;
        let kmax = nterms - loops - 1;
        let settings = symbolic(nterms);
        let outcome = outcomes(&engine, &settings, std::slice::from_ref(&term)).remove(0);
        let Some(ZeroReason::AboveWindow { first_order }) = outcome.zero_reason() else {
            panic!("{input}: {outcome:?}");
        };
        assert!(first_order > kmax, "{input}");
        let through = |order: i64| alone(&engine, &symbolic(order + loops + 1), &term);
        assert!(through(first_order - 1).is_zero(), "{input}");
        assert!(!through(first_order).is_zero(), "{input}");
        assert_eq!(
            engine.evaluate_scalar_vacuum_fast_outcome(&settings, &term),
            None,
            "{input}: the fast path"
        );
    }
}

/// Eight orders are searched: `ε^8` times a simple pole is found, `ε^9` times
/// it is an error.
#[test]
fn the_search_above_the_window_ends() {
    let engine = Vakint::new().unwrap();
    let settings = symbolic(1);
    let epsilon = &settings.epsilon_symbol;
    let [found, beyond] =
        [8, 9].map(|power| term(&engine, &format!("{epsilon}^{power}*topo(I1L(muvsq,2))")));
    let above = IntegralOutcome::Zero(ZeroReason::AboveWindow { first_order: 7 });
    let answers = engine
        .evaluate_integral_outcomes(&settings, &[found, beyond])
        .unwrap();
    assert_eq!(*answers[0].as_ref().unwrap(), above);
    assert!(matches!(
        answers[1],
        Err(VakintError::MissingIntegral { .. })
    ));
}

/// A longer series confirms a zero only if it starts right above the window,
/// with a coefficient that is known.
#[test]
fn a_longer_series_that_contradicts_the_zero_is_an_error() {
    let settings = symbolic(1);
    let answer = |series: &str, supported: bool| {
        let series = vakint_parse!(series.replace("eps", &settings.epsilon_symbol)).unwrap();
        first_order_above(&settings, -1, 1, &|_| supported, &|deeper| {
            // the constant is asked for first
            assert_eq!(deeper.number_of_terms_in_epsilon_expansion, 2);
            Ok(series.clone())
        })
    };
    let above = ZeroReason::AboveWindow { first_order: 0 };
    assert_eq!(answer("3", true), Ok(above));
    assert_eq!(answer("3+eps*UNKNOWN(1,1)", true), Ok(above));
    for (series, found) in [
        ("eps^-1+3", "starts at ε^-1"),
        ("eps^-3*muvsq", "starts at ε^-3"),
        ("eps", "starts at ε^1"),
        ("UNKNOWN(1,1)", "not available"),
        ("3+Oep(1)", "not available"),
        ("log(eps)", "no Laurent series"),
    ] {
        let error = answer(series, true).unwrap_err();
        assert!(error.contains(found), "{series}: {error}");
    }
    let error = answer("3", false).unwrap_err();
    assert!(error.contains("does not go that far"), "{error}");
}

/// A term that is taken out inside is an error in its own place, whatever the
/// weights of the reduction; the others keep their values.
#[test]
fn a_term_lost_in_the_reduction_is_an_error() {
    let engine = Vakint::new().unwrap();
    for arithmetic in [
        OrderedWeightArithmetic::default(),
        OrderedWeightArithmetic::exact(),
    ] {
        let mut settings = symbolic(3);
        settings.ordered_weight_arithmetic = arithmetic;
        let terms = [
            term(&engine, "topo(I2L(muvsq,1,1,1))"),
            term(&engine, "dot(k(1),k(2))*topo(I2L(muvsq,2,1,1))"),
            term(&engine, "topo(I2L(muvsq,2,2,1))"),
        ];
        let whole = outcomes(&engine, &settings, &terms);
        let calls = Cell::new(0);
        let lossy = |settings: &VakintSettings, contribution: MatchedContribution| {
            calls.set(calls.get() + 1);
            if calls.get() == 2 {
                return Ok(Atom::Zero);
            }
            engine.rustred_reduce_ordered(settings, vec![contribution], None, None)
        };
        let mut found = engine.outcomes_with(&settings, &terms, &lossy).unwrap();
        assert_eq!(found.len(), 3);
        assert_eq!(found.remove(2).unwrap(), whole[2]);
        let error = found.remove(1).unwrap_err();
        assert!(
            matches!(
                &error,
                VakintError::MissingIntegral {
                    highest_order: 0,
                    ..
                }
            ),
            "{error}"
        );
        assert_eq!(found.remove(0).unwrap(), whole[0]);
    }
}

/// A reduction that loses the pole and keeps a higher term gives a zero through
/// the window with a first order above it. The second reduction shows the pole:
/// an error. With the pole at its place above the window the zero stands, and
/// a first reduction that has a term where the second has none is an error.
#[test]
fn a_lost_pole_is_no_zero_above_the_window() {
    let engine = Vakint::new().unwrap();
    let settings = symbolic(1);
    let bubble = term(&engine, "topo(I1L(muvsq,2))");
    let answer = |input: &VakintTerm, first: &Atom, second: &Atom| {
        let calls = Cell::new(0);
        let faulty = |settings: &VakintSettings, contribution: MatchedContribution| {
            calls.set(calls.get() + 1);
            let exact = settings.ordered_weight_arithmetic == OrderedWeightArithmetic::exact()
                && settings.ordered_cache.mode == OrderedCacheMode::Off;
            assert_eq!(
                exact,
                calls.get() == 2,
                "the second reduction is the exact one"
            );
            let raw = engine.rustred_reduce_ordered(settings, vec![contribution], None, None)?;
            Ok(raw * if exact { second } else { first })
        };
        let (confirmations, time) = zero_confirmations();
        let outcome = engine
            .outcomes_with(&settings, std::slice::from_ref(input), &faulty)
            .unwrap()
            .remove(0);
        if calls.get() == 2 {
            let after = zero_confirmations();
            assert!(after.0 > confirmations && after.1 > time);
        }
        (outcome, calls.get())
    };
    let one = Atom::num(1);
    // the reduction's result is in ε already: one factor `2ε` takes the pole
    // of the bubble away
    let lost = Atom::num(2) * vakint_parse!(settings.epsilon_symbol.as_str()).unwrap();
    let (value, calls) = answer(&bubble, &one, &one);
    assert!(matches!(value, Ok(IntegralOutcome::Value(_))) && calls == 1);
    let (outcome, _) = answer(&bubble, &lost, &one);
    assert!(
        matches!(&outcome, Err(VakintError::MissingIntegral { highest_order: -1, detail, .. }) if detail.contains("starts at ε^-1")),
        "{outcome:?}"
    );
    let (outcome, _) = answer(&bubble, &lost, &lost);
    let above = ZeroReason::AboveWindow { first_order: 0 };
    assert_eq!(outcome.unwrap(), IntegralOutcome::Zero(above));
    let (outcome, _) = answer(&bubble, &lost, &Atom::Zero);
    assert!(
        matches!(&outcome, Err(VakintError::MissingIntegral { detail, .. }) if detail.contains("nothing")),
        "{outcome:?}"
    );
}

/// The values are those of the old joint call, read off by a marker per term.
#[test]
fn values_equal_the_joint_reduction() {
    let engine = Vakint::new().unwrap();
    let settings = symbolic(4);
    let epsilon = &settings.epsilon_symbol;
    let terms: Vec<_> = [
        "topo(I3L(muvsq,1,1,1,1,1,1))".to_owned(),
        "topo(I3L(muvsq,2,1,1,1,1,0))".to_owned(),
        "dot(k(1),k(2))*dot(k(2),k(3))*topo(I3L(muvsq,2,2,1,1,1,1))".to_owned(),
        format!("dot(k(1),k(3))^2*{epsilon}^-1*topo(I3L(muvsq,1,1,1,1,1,1))"),
        "dot(k(1),k(2))*topo(I2L(muvsq,1,1,1))".to_owned(),
        "topo(I2L(muvsq,2,1,0))".to_owned(),
        format!("dot(k(1),k(1))^2*{epsilon}^-2*topo(I1L(muvsq,3))"),
    ]
    .iter()
    .map(|input| term(&engine, input))
    .collect();
    let marker = |index: usize| vakint_parse!(format!("outcome_test_marker({index})")).unwrap();
    let mut joint = VakintExpression(
        terms
            .iter()
            .enumerate()
            .map(|(index, term)| VakintTerm {
                numerator: &term.numerator * marker(index),
                ..term.clone()
            })
            .collect(),
    );
    joint.evaluate_integral(&engine, &settings).unwrap();
    let mut sum = Atom::Zero;
    for (index, outcome) in outcomes(&engine, &settings, &terms).into_iter().enumerate() {
        assert_eq!(outcome.zero_reason(), None, "{index}");
        sum += outcome.into_atom() * marker(index);
    }
    assert_eq!(sum.expand(), Atom::from(joint).expand());
}

#[test]
fn the_fast_path_states_its_reasons_or_declines() {
    let engine = Vakint::new().unwrap();
    let settings = symbolic(2);
    let fast = |term: &VakintTerm| {
        engine
            .evaluate_scalar_vacuum_fast_outcome(&settings, term)
            .map(|outcome| outcome.zero_reason())
    };
    assert_eq!(fast(&massless()), Some(Some(ZeroReason::NoScale)));
    let mut zero = term(&engine, "topo(I1L(muvsq,2))");
    assert_eq!(fast(&zero), Some(None));
    zero.numerator = Atom::Zero;
    assert_eq!(fast(&zero), Some(Some(ZeroReason::ZeroNumerator)));
    // zero in every order or through the window: only the confirmation may say so
    for input in [
        "dot(k(1),k(2))*topo(I2L(muvsq,2,2,0))",
        "topo(I2L(muvsq,2,2,2))",
    ] {
        assert_eq!(fast(&term(&engine, input)), None, "{input}");
    }
}

/// A numerical zero is given the reason of the symbolic series, and `Retain`
/// has no window to be above of.
#[test]
fn the_other_master_modes_state_the_same_reasons() {
    let engine = Vakint::new().unwrap();
    let terms = [
        term(&engine, "topo(I2L(muvsq,1,1,1))"),
        term(&engine, "topo(I2L(muvsq,2,2,2))"),
        term(&engine, "dot(k(1),k(2))*topo(I2L(muvsq,2,2,0))"),
    ];
    let reasons = |mode| {
        outcomes(&engine, &settings(mode, 2), &terms)
            .iter()
            .map(IntegralOutcome::zero_reason)
            .collect::<Vec<_>>()
    };
    let odd = Some(ZeroReason::OddNumerator);
    let above = Some(ZeroReason::AboveWindow { first_order: 0 });
    assert_eq!(reasons(RustRedMasterMode::Numerical), [None, above, odd]);
    assert_eq!(reasons(RustRedMasterMode::Retain), [None, None, odd]);
}

/// MATAD answers per term as well. It needs FORM.
#[test]
fn matad_answers_per_term() {
    let engine = Vakint::new().unwrap();
    let symbolic_matad = VakintSettings {
        evaluation_order: EvaluationOrder::matad_only(Some(crate::MATADOptions {
            susbstitute_masters: false,
            substitute_hpls: false,
            direct_numerical_substition: false,
            ..Default::default()
        })),
        number_of_terms_in_epsilon_expansion: 2,
        ..Default::default()
    };
    let terms = [
        term(&engine, "topo(I2L(muvsq,1,1,1))"),
        term(&engine, "topo(I2L(muvsq,2,2,2))"),
        term(&engine, "dot(k(1),k(2))*topo(I2L(muvsq,2,2,0))"),
    ];
    let reasons: Vec<_> = outcomes(&engine, &symbolic_matad, &terms)
        .iter()
        .map(IntegralOutcome::zero_reason)
        .collect();
    assert_eq!(
        reasons,
        [
            None,
            Some(ZeroReason::AboveWindow { first_order: 0 }),
            Some(ZeroReason::OddNumerator),
        ]
    );
    // MATAD has five terms at most: the first order is out of its reach
    let settings = VakintSettings {
        number_of_terms_in_epsilon_expansion: 5,
        ..symbolic_matad.clone()
    };
    let epsilon = &settings.epsilon_symbol;
    let late = term(&engine, &format!("{epsilon}^6*topo(I2L(muvsq,2,1,1))"));
    let answer = engine
        .evaluate_integral_outcomes(&settings, &[late])
        .unwrap()
        .remove(0);
    assert!(
        matches!(&answer, Err(VakintError::MissingIntegral { detail, .. }) if detail.contains("does not go that far")),
        "{answer:?}"
    );
    // a numerical zero states nothing
    let numerical = VakintSettings {
        evaluation_order: EvaluationOrder::matad_only(None),
        ..symbolic_matad
    };
    let answers = engine
        .evaluate_integral_outcomes(&numerical, &terms)
        .unwrap();
    assert!(matches!(answers[0], Ok(IntegralOutcome::Value(_))));
    assert!(matches!(
        answers[1],
        Err(VakintError::MissingIntegral { .. })
    ));
}

#[test]
fn a_p_integral_is_refused_by_name() {
    let engine = Vakint::new().unwrap();
    let term = VakintTerm {
        integral: vakint_parse!("topo(P1L(p(1),1,1))").unwrap(),
        numerator: Atom::one(),
        vectors: Vec::new(),
    };
    let answer = engine
        .evaluate_integral_outcomes(&symbolic(2), &[term])
        .unwrap()
        .remove(0);
    assert!(
        matches!(&answer, Err(VakintError::MissingIntegral { detail, .. }) if detail.contains("p-integral")),
        "{answer:?}"
    );
}
