//! The decomposition of [`super::absorb`], exactly, without a reduction (the
//! reduced values are compared in `rustred_evaluation::p_reciprocal_tests`).

use symbolica::atom::{Atom, AtomCore};

use super::*;
use crate::p_integral::P_FAMILIES;
use crate::utils::vakint_macros::vk_parse;

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

fn family(name: &str) -> &'static PFamilyData {
    P_FAMILIES.iter().find(|f| f.name == name).unwrap()
}

/// The numerator `Σ_v N_v · Π_l dot(q_l,q_l)^(-v_l)` that `derived` stands for.
fn recombined(family: &'static PFamilyData, external: &Atom, derived: &[DerivedRequest]) -> Atom {
    let lines = canonical_lines(family).unwrap();
    let mut sum = Atom::Zero;
    for request in derived {
        let mut term = request.numerator.clone();
        for (line, v) in lines.iter().zip(&request.shift) {
            if *v != 0 {
                let q = line.momentum(external);
                term = term * function!(S.dot, &q, &q).pow(Atom::num(-v));
            }
        }
        sum += term;
    }
    sum
}

fn assert_exact(left: &Atom, right: &Atom, what: &str) {
    let difference = (left - right).expand();
    assert!(
        difference.is_zero() || difference.together().expand().is_zero(),
        "{what}: {left} != {right}"
    );
}

const BE_POWERS: [i64; 8] = [3, 0, 1, 1, 1, 1, 1, 1];

#[test]
fn a_polynomial_numerator_is_not_touched() {
    let external = parse("-p(1)");
    for numerator in [
        "1",
        "dot(k(1),k(2))^3*(1-ε)/(3-2*ε)+nf*dot(k(3),p(1))",
        "(dot(k(1),k(1))+dot(p(1),p(1)))^2*dot(p(1),p(1))^(-2)*(4-2*ε)^(-1)",
    ] {
        let numerator = parse(numerator);
        assert!(!has_reciprocal_loop_factor(numerator.as_view()));
        assert!(
            absorb(family("P3L_BE"), &BE_POWERS, numerator.as_view(), &external)
                .unwrap()
                .is_none()
        );
    }
    // The real five-loop corpus of the split tests: nothing is absorbed.
    let text = include_str!("../../tests/fixtures/p_split_requests.txt");
    let mut records = 0;
    for record in text.split("\n---\n").filter(|r| !r.trim().is_empty()) {
        let field = |key: &str| {
            record
                .lines()
                .find_map(|line| line.strip_prefix(key)?.strip_prefix(' '))
                .unwrap()
        };
        let powers = field("powers")
            .split(',')
            .map(|p| p.parse().unwrap())
            .collect::<Vec<i64>>();
        let numerator = parse(field("numerator"));
        let external = parse(field("external"));
        assert!(
            absorb(
                family(field("family")),
                &powers,
                numerator.as_view(),
                &external
            )
            .unwrap()
            .is_none()
        );
        records += 1;
    }
    assert!(records >= 5);
}

/// The reporters' focused case: one `1/dot(k(1),k(1))` on P3L_BE
/// `[3,0,1,1,1,1,1,1]`, external `-p(1)`, raises line 1 (momentum `k(1)`)
/// to 4 with no sign.
#[test]
fn one_reciprocal_raises_its_line() {
    let external = parse("-p(1)");
    let numerator = parse("x/dot(k(1),k(1))");
    let derived = absorb(family("P3L_BE"), &BE_POWERS, numerator.as_view(), &external)
        .unwrap()
        .unwrap();
    assert_eq!(derived.len(), 1);
    assert_eq!(derived[0].powers, vec![4, 0, 1, 1, 1, 1, 1, 1]);
    assert_eq!(derived[0].shift, vec![1, 0, 0, 0, 0, 0, 0, 0]);
    assert_eq!(derived[0].numerator, parse("x"));
}

/// Several terms with different shift vectors, nested in unexpanded sums and
/// products, with ε-dependent and symbolic spectators: one request per shift
/// vector, and the derived numerators recombine to the original exactly.
#[test]
fn terms_split_by_their_shift_vectors() {
    let external = parse("-p(1)");
    // Lines of P3L_BE in the user's head (canonical p(1) = -p(1)):
    // 1: k(1), 2: k(2), 4: k(1)-p(1), 5: k(1)-k(3).
    let numerator = parse(
        "(dot(k(2),k(3))*nf + dot(k(1),p(1))*(1-ε)/(3-2*ε)/dot(k(1),k(1)))\
         *(1 + x/dot(k(1)-p(1),k(1)-p(1))) \
         + 7/dot(k(1),k(1))^2 + y*ε^2/(dot(k(1),k(1))*dot(k(1)-k(3),k(1)-k(3))) \
         + z*dot(k(2),k(2))/dot(k(2),k(2))^3",
    );
    let derived = absorb(family("P3L_BE"), &BE_POWERS, numerator.as_view(), &external)
        .unwrap()
        .unwrap();
    let shifts = derived.iter().map(|d| d.shift.clone()).collect::<Vec<_>>();
    assert_eq!(
        shifts,
        vec![
            vec![0, 0, 0, 0, 0, 0, 0, 0],
            vec![0, 0, 0, 1, 0, 0, 0, 0],
            vec![0, 2, 0, 0, 0, 0, 0, 0],
            vec![1, 0, 0, 0, 0, 0, 0, 0],
            vec![1, 0, 0, 0, 1, 0, 0, 0],
            vec![1, 0, 0, 1, 0, 0, 0, 0],
            vec![2, 0, 0, 0, 0, 0, 0, 0],
        ]
    );
    for request in &derived {
        assert!(!has_reciprocal_loop_factor(request.numerator.as_view()));
        let expected = BE_POWERS
            .iter()
            .zip(&request.shift)
            .map(|(a, v)| a + v)
            .collect::<Vec<_>>();
        assert_eq!(request.powers, expected);
    }
    assert_exact(
        &recombined(family("P3L_BE"), &external, &derived),
        &numerator,
        "recombined",
    );
}

/// A line whose momentum is a sum, written as an expanded quadratic form, as
/// the dot of the sum, with the momentum's sign flipped, as the campaign's
/// unexpanded sums (`-dot(k(1),k(1))` and `dot(k(1),k(1))^2` after expansion)
/// and with a rational factor: each is the right line and power with `λ`.
#[test]
fn every_form_of_a_line_square_is_matched() {
    let external = parse("-p(1)");
    let cases = [
        // line 4 = k(1)+canonical p(1) = k(1)-p(1) in the user head
        (
            "1/(dot(k(1),k(1))-2*dot(k(1),p(1))+dot(p(1),p(1)))",
            3,
            1,
            "1",
        ),
        ("1/dot(k(1)-p(1),k(1)-p(1))", 3, 1, "1"),
        ("1/dot(p(1)-k(1),p(1)-k(1))", 3, 1, "1"),
        ("1/(2*dot(p(1)-k(1),p(1)-k(1)))", 3, 1, "1/2"),
        (
            "(-3*dot(k(1),k(1))+6*dot(k(1),p(1))-3*dot(p(1),p(1)))^(-2)",
            3,
            2,
            "1/9",
        ),
        // the campaign's forms
        (
            "((-1*dot(p(1),p(1))+dot(k(1),p(1)))*-2+(-2*dot(k(1),p(1))+dot(k(1),k(1))+dot(p(1),p(1)))*-1+-1*dot(p(1),p(1)))^(-1)",
            0,
            1,
            "-1",
        ),
        (
            "((-1*dot(p(1),p(1))+dot(k(1),p(1)))*(-2*dot(k(1),p(1))+dot(k(1),k(1))+dot(p(1),p(1)))*4+(-1*dot(p(1),p(1))+dot(k(1),p(1)))*4*dot(p(1),p(1))+(-1*dot(p(1),p(1))+dot(k(1),p(1)))^2*4+(-2*dot(k(1),p(1))+dot(k(1),k(1))+dot(p(1),p(1)))*2*dot(p(1),p(1))+(-2*dot(k(1),p(1))+dot(k(1),k(1))+dot(p(1),p(1)))^2+(dot(p(1),p(1)))^2)^(-1)",
            0,
            2,
            "1",
        ),
        // line 8 = k(1)-k(2)-k(3)+canonical p(1)
        ("1/dot(k(1)-k(2)-k(3)-p(1),k(1)-k(2)-k(3)-p(1))", 7, 1, "1"),
    ];
    for (text, line, shift, lambda) in cases {
        let numerator = parse(text);
        let derived = absorb(family("P3L_BE"), &BE_POWERS, numerator.as_view(), &external)
            .unwrap()
            .unwrap_or_else(|| panic!("{text}: nothing absorbed"));
        assert_eq!(derived.len(), 1, "{text}");
        let mut expected = vec![0; 8];
        expected[line] = shift;
        assert_eq!(derived[0].shift, expected, "{text}");
        assert_exact(&derived[0].numerator, &parse(lambda), text);
    }
    // With the head p(1) itself, `dot(k(1)+p(1),k(1)+p(1))` is line 4.
    let numerator = parse("1/dot(k(1)+p(1),k(1)+p(1))");
    let derived = absorb(
        family("P3L_BE"),
        &BE_POWERS,
        numerator.as_view(),
        &parse("p(1)"),
    )
    .unwrap()
    .unwrap();
    assert_eq!(derived[0].shift, vec![0, 0, 0, 1, 0, 0, 0, 0]);
    // ... and with the head -p(1) it is no line of the family.
    let error = absorb(family("P3L_BE"), &BE_POWERS, numerator.as_view(), &external).unwrap_err();
    assert!(
        error.to_string().contains("is not the reciprocal"),
        "{error}"
    );
}

/// A reciprocal that matches no line (an ISP square, a massive square, a
/// product of different momenta) or a non-integer power is refused, the
/// error naming the factor.
#[test]
fn an_unmatched_reciprocal_is_refused_by_name() {
    let external = parse("-p(1)");
    for (text, named) in [
        ("x/dot(k(2)+p(1),k(2)+p(1))", "k(2)"),
        ("x/(dot(k(1),k(1))-mUV^2)", "mUV"),
        ("x/dot(k(1),k(2))", "dot(k(1),k(2))"),
        ("x*dot(k(1),k(1))^(1/2)", "non-integer"),
        ("x*dot(k(1),k(1))^(-ε)", "non-integer"),
    ] {
        let numerator = parse(text);
        let error = absorb(family("P3L_BE"), &BE_POWERS, numerator.as_view(), &external)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("reciprocal numerator factor"),
            "{text}: {error}"
        );
        assert!(error.contains(named), "{text}: {error}");
    }
}

/// The degree of the expanded base fixes the one power `m` of a line square
/// that is tried: a five-loop refusal expands no square beyond that power
/// (it used to expand `dot(q,q)^m` for every `m <= 8` and every line, tens of
/// seconds per refusal), and a base of odd or no degree expands none.
#[test]
fn a_refusal_expands_only_the_squares_of_the_base_degree() {
    let five = P_FAMILIES
        .iter()
        .find(|family| family.loops == 5)
        .expect("a five-loop family");
    let external = parse("p(1)");
    // The base, and the powers `m` its terms allow (the first term decides).
    for (text, allowed) in [
        ("1/dot(k(1),p(1))", &[1][..]),
        ("x/(dot(k(1),k(2))+dot(k(3),k(3)))", &[1]),
        // A product base is matched factor by factor.
        ("x/(dot(k(1),k(2))*dot(k(3),k(3)))", &[1]),
        ("x/(dot(k(1),k(1))*dot(k(2),k(2))+dot(k(1),p(1)))", &[1, 2]),
        ("x/(dot(k(1),k(1))-mUV^2)", &[1]),
        ("x/(k(1,1)*dot(k(1),k(1)))", &[1]),
        ("x/(k(1,1)+dot(k(1),k(1)))", &[1]),
    ] {
        let started = std::time::Instant::now();
        let numerator = parse(text);
        let mut absorber = Absorber::for_family(five, &external).unwrap();
        let error = absorber
            .decompose(numerator.as_view())
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("reciprocal numerator factor"),
            "{text}: {error}"
        );
        assert!(error.contains(five.name), "{text}: {error}");
        let tried = absorber
            .powers
            .keys()
            .map(|(_, m)| *m)
            .collect::<std::collections::BTreeSet<_>>();
        assert!(
            tried.len() <= 1 && tried.iter().all(|m| allowed.contains(m)),
            "{text}: powers tried {tried:?}"
        );
        eprintln!(
            "{} {text}: refused in {:.3} s, powers tried {tried:?}",
            five.name,
            started.elapsed().as_secs_f64()
        );
    }
}

/// A reciprocal of a line at power zero raises it to one, and numerator
/// factors of the same square stay in the numerator of their term.
#[test]
fn zero_power_lines_and_cancelling_numerator_factors() {
    let external = parse("-p(1)");
    let numerator = parse("dot(k(2),k(2))^2*(x+y/dot(k(2),k(2)))");
    let derived = absorb(family("P3L_BE"), &BE_POWERS, numerator.as_view(), &external)
        .unwrap()
        .unwrap();
    assert_eq!(derived.len(), 2);
    assert_eq!(derived[0].powers, BE_POWERS.to_vec());
    assert_exact(&derived[0].numerator, &parse("x*dot(k(2),k(2))^2"), "v=0");
    assert_eq!(derived[1].powers, vec![3, 1, 1, 1, 1, 1, 1, 1]);
    assert_exact(&derived[1].numerator, &parse("y*dot(k(2),k(2))^2"), "v=1");
}

/// The Forcer backend absorbs the same way: a reciprocal request reduces to
/// the explicitly raised request's values, scale power by scale power,
/// exactly (live FORM 5 only: `VAKINT_TEST_FORM5`, else the default FORM
/// when it is version 5; skipped otherwise).
#[test]
fn forcer_reduces_a_reciprocal_as_the_raised_request() {
    let Some(form) = std::env::var("VAKINT_TEST_FORM5").ok().or_else(|| {
        let form = crate::default_form_exe_path();
        super::super::forcer::forcer_form_version(&form)
            .is_ok()
            .then_some(form)
    }) else {
        eprintln!("forcer_reduces_a_reciprocal_as_the_raised_request: no FORM 5, skipped");
        return;
    };
    let settings = crate::VakintSettings {
        form_exe_path: form,
        n_cores: 1,
        ..crate::p_integral::finalize::tests::settings(crate::LoopNormalizationFactor::pySecDec, 4)
    };
    // P2L lines: k(1), k(2), k(1)+k(2), k(1)+p(1), k(1)+k(2)+p(1).
    let cases = [
        (
            "P2L",
            vec![1, 1, 1, 1, 0],
            "x/dot(k(1)+k(2)+p(1),k(1)+k(2)+p(1)) + dot(k(1),p(1))/dot(k(1),k(1))",
            vec![
                (vec![1, 1, 1, 1, 1], "x"),
                (vec![2, 1, 1, 1, 0], "dot(k(1),p(1))"),
            ],
        ),
        (
            "P1L",
            vec![1, 0],
            "1/dot(k(1)-p(1),k(1)-p(1))",
            vec![(vec![1, 1], "1")],
        ),
    ];
    let by_scale = |values: Vec<crate::p_integral::ReducedPropagatorValue>| {
        let mut sums = std::collections::BTreeMap::<i64, Atom>::new();
        for value in values {
            *sums.entry(value.scale_power).or_default() += value.reduced;
        }
        sums
    };
    for (name, powers, numerator, explicit) in cases {
        let external = parse("p(1)");
        let numerator = parse(numerator);
        let reciprocal = by_scale(
            super::super::forcer::reduce_p(
                family(name),
                &powers,
                numerator.as_view(),
                &external,
                &settings,
            )
            .unwrap(),
        );
        let mut expected = Vec::new();
        for (powers, numerator) in explicit {
            expected.extend(
                super::super::forcer::reduce_p(
                    family(name),
                    &powers,
                    parse(numerator).as_view(),
                    &external,
                    &settings,
                )
                .unwrap(),
            );
        }
        let expected = by_scale(expected);
        assert!(!expected.is_empty(), "{name}");
        let scales = reciprocal
            .keys()
            .chain(expected.keys())
            .copied()
            .collect::<std::collections::BTreeSet<_>>();
        for scale in scales {
            let left = reciprocal.get(&scale).cloned().unwrap_or_default();
            let right = expected.get(&scale).cloned().unwrap_or_default();
            assert_exact(&left, &right, &format!("{name} scale {scale}"));
        }
    }
}

/// Review 2, finding 6: powers outside the representable range are typed
/// input errors of the absorption (never a panic): the negated minimum
/// exponent, the shift product `n·m`, the shifted power, the sum of shifts
/// in a product and a non-machine exponent.
#[test]
fn out_of_range_powers_are_refused_by_the_absorption() {
    let external = parse("p(1)");
    for (powers, text) in [
        (vec![1, 1], "dot(k(1),k(1))^(-9223372036854775807)"),
        (vec![1, 1], "dot(k(1),k(1))^(-9223372036854775808)"),
        (vec![i64::MAX, 1], "1/dot(k(1),k(1))"),
        (vec![1, 1], "(x*dot(k(1),k(1))^2)^(-4611686018427387904)"),
        (
            vec![1, 1],
            "dot(k(1),k(1))^(-9223372036854775807)/(2*dot(k(1),k(1)))",
        ),
        (vec![1, 1], "dot(k(1),k(1))^(-100000000000000000000)"),
        (vec![1, -9223372036854775807], "1/dot(k(1)-p(1),k(1)-p(1))"),
    ] {
        let numerator = parse(text);
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            absorb(family("P1L"), &powers, numerator.as_view(), &external)
        }));
        match outcome {
            Ok(Err(error)) => assert!(error.to_string().contains("range"), "{text}: {error}"),
            Ok(Ok(derived)) => panic!("{text} on {powers:?}: absorbed as {derived:?}"),
            Err(_) => panic!("{text} on {powers:?}: panicked"),
        }
    }
}

/// Review 2, finding 7: the match does not depend on how a line square is
/// written. Multiword rational factors are exact, factored or expanded; a
/// high power of a line square matches expanded as it does unexpanded; a
/// near miss of the expanded power is refused.
#[test]
fn line_square_matching_is_representation_independent() {
    let external = parse("p(1)");
    // P1L line 2 is k(1)-p(1) in the head p(1).
    let d = "(dot(k(1),k(1))-2*dot(k(1),p(1))+dot(p(1),p(1)))";
    let expanded_power = |m: i64| parse(&format!("{d}^{m}")).expand();
    let single = |numerator: Atom| {
        let derived = absorb(family("P1L"), &[1, 1], numerator.as_view(), &external)
            .unwrap_or_else(|error| panic!("{numerator}: {error}"))
            .unwrap();
        assert_eq!(derived.len(), 1, "{numerator}");
        derived.into_iter().next().unwrap()
    };
    for lambda in ["2^100", "2^100/3^50", "-7^40/5^30"] {
        let lambda = parse(lambda);
        for numerator in [
            parse("x") / (&lambda * parse("dot(k(1)-p(1),k(1)-p(1))")),
            parse("x") / (&lambda * parse(d)).expand(),
        ] {
            let derived = single(numerator.clone());
            assert_eq!(derived.shift, vec![0, 1], "{numerator}");
            assert_exact(
                &derived.numerator,
                &(parse("x") / &lambda),
                &numerator.to_string(),
            );
        }
    }
    for m in [8, 9, 12] {
        for numerator in [
            parse("x") / expanded_power(m),
            parse("x") * parse(d).pow(Atom::num(-m)),
            parse(&format!("x/(3/2*{d})^{m}")).expand(),
        ] {
            let derived = single(numerator.clone());
            assert_eq!(derived.shift, vec![0, m], "m = {m}: {numerator}");
        }
        // A near miss: one term too many.
        let near =
            parse("x") / (expanded_power(m) + parse("dot(k(1),p(1))^2").pow(Atom::num(m / 2)));
        let error = absorb(family("P1L"), &[1, 1], near.as_view(), &external).unwrap_err();
        assert!(
            error.to_string().contains("reciprocal numerator factor"),
            "{error}"
        );
    }
}
