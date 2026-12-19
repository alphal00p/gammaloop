//! The OS-branch fixed-frame algebra inputs, using Feynkit's typed entry points.
//! Scalar spectators deliberately remain factored in inputs and certificates.
use super::*;
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing::IntoAtom;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use symbolica::{function, symbol};

#[track_caller]
fn simplify(expression: &Atom, settings: GammaSimplifySettings) -> Atom {
    SymbolicTensor::infer(expression.clone())
        .unwrap()
        .simplify_algebra(&crate::tensor::AlgebraSettings {
            gamma: Some(settings),
            epsilon: settings.output == crate::dirac::GammaOutput::Reduced,
            ..Default::default()
        })
        .unwrap()
        .into_expression()
}

fn collect(expression: &Atom) -> Atom {
    SymbolicTensor::infer(expression.clone())
        .unwrap()
        .contract(crate::tensor::ContractSettings::default())
        .unwrap()
        .into_expression()
}

#[test]
fn uniformly_reversed_adjacent_gamma_pairs_preserve_metric_and_spin_dimension() {
    use spenso::{network::library::symbolic::ETS, structure::abstract_index::AIND_SYMBOLS};
    use symbolica::{function, symbol};

    test_initialize();
    let tags = &spenso::network::tags::SPENSO_TAG;
    let d = Atom::var(symbol!("reversed_pair::d"));
    let spin_d = Atom::var(symbol!("reversed_pair::spin_dimension"));
    let epsilon = symbol!("reversed_pair::epsilon");
    let retained_power =
        (Atom::var(symbol!("reversed_pair::x")) + Atom::var(symbol!("reversed_pair::y"))).pow(7);
    let spectator = function!(symbol!("reversed_pair::opaque"), &retained_power)
        / (Atom::var(symbol!("reversed_pair::u")) + Atom::var(symbol!("reversed_pair::v"))).pow(3);
    for dimension in [d.clone(), Atom::num(4)] {
        let rep = Minkowski {}.to_symbolic([&dimension]);
        let mu = Minkowski {}.to_symbolic([&dimension, &Atom::var(symbol!("reversed_pair::mu"))]);
        let compact = function!(tags.rank_one_tensor_symbol("reversed_pair::p"), &rep);
        let mut arguments = vec![
            (mu.clone(), dimension.clone()),
            (compact.clone(), function!(tags.dot, &compact, &compact)),
        ];
        for i in 0..4 {
            arguments.push((
                function!(ETS.delta, function!(AIND_SYMBOLS.cind, i), &rep),
                Atom::num(if i == 0 { 1 } else { -1 }),
            ));
        }
        for spin in [Atom::num(4), spin_d.clone()] {
            let start = Bispinor {}.to_symbolic([&spin, &Atom::var(symbol!("reversed_pair::a"))]);
            let end = Bispinor {}.to_symbolic([&spin, &Atom::var(symbol!("reversed_pair::b"))]);
            for settings in [
                GammaSimplifySettings::canonical(),
                GammaSimplifySettings::repeated_pairs(),
            ] {
                for (argument, metric) in &arguments {
                    let reversed = function!(AGS.gamma, tags.chain_out, tags.chain_in, argument);
                    let word = chain!(&start, &end, &reversed, &reversed);
                    let reduced = simplify(&(&spectator * word), settings);
                    let dotted = SymbolicTensor::infer(reduced.clone())
                        .unwrap()
                        .to_dots()
                        .unwrap()
                        .into_expression();
                    assert_eq!(dotted, &spectator * metric * g!(&start, &end));
                    assert!(reduced.contains(retained_power.as_view()));
                    assert_eq!(simplify(&reduced, settings), reduced);
                }
                let reversed = function!(AGS.gamma, tags.chain_out, tags.chain_in, &mu);
                let padded = chain!(&start, &end, gamma0!(), &reversed, &reversed, gamma0!());
                let expected =
                    &dimension * simplify(&chain!(&start, &end, gamma0!(), gamma0!()), settings);
                assert_eq!(simplify(&padded, settings), expected);
                if spin == spin_d {
                    assert!(expected.contains_symbol(AGS.gamma0));
                }
                let pair = chain!(&start, &end, &reversed, &reversed);
                let evanescent = (&dimension - Atom::num(4)) / Atom::var(epsilon) * pair;
                let finite = simplify(&evanescent, settings)
                    .replace(d.to_pattern())
                    .with(Atom::num(4) - Atom::num(2) * Atom::var(epsilon))
                    .series(epsilon, 0, 0)
                    .unwrap()
                    .to_atom();
                assert_eq!(
                    finite,
                    if dimension == d {
                        -Atom::num(8) * g!(&start, &end)
                    } else {
                        Atom::Zero
                    }
                );
                let closed = trace!(Bispinor {}.to_symbolic([&spin]), &reversed, &reversed);
                assert_eq!(simplify(&closed, settings), &spin * &dimension);
            }
        }
    }
}

#[test]
fn reversed_adjacent_gamma_pairs_keep_orientation_and_argument_guards() {
    use spenso::shadowing::IntoAtom;
    use symbolica::{function, symbol};

    let r = test_initialize();
    let tags = &spenso::network::tags::SPENSO_TAG;
    let d = Atom::var(symbol!("reversed_pair_guards::d"));
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    let mu_name = Atom::var(symbol!("reversed_pair_guards::mu"));
    for dimension in [d.clone(), Atom::num(4)] {
        let mu = Minkowski {}.to_symbolic([&dimension, &mu_name]);
        let nu =
            Minkowski {}.to_symbolic([&dimension, &Atom::var(symbol!("reversed_pair_guards::nu"))]);
        let reverse_mu = function!(AGS.gamma, tags.chain_out, tags.chain_in, &mu);
        let reverse_nu = function!(AGS.gamma, tags.chain_out, tags.chain_in, &nu);
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            for word in [
                chain!(&start, &end, &reverse_mu, gamma!(&mu)),
                chain!(&start, &end, gamma!(&mu), &reverse_mu),
                chain!(&start, &end, &reverse_mu, &reverse_nu),
            ] {
                assert_eq!(simplify(&word, settings), word);
            }
            let closed = trace!(r.bis4.to_symbolic([]), &reverse_mu, &reverse_mu);
            assert_eq!(
                simplify(
                    &closed,
                    GammaSimplifySettings {
                        evaluate_traces: false,
                        ..settings
                    }
                ),
                closed
            );
        }
    }
    let left = Minkowski {}.to_symbolic([&d, &mu_name]);
    let right = Minkowski {}.to_symbolic([&Atom::num(4), &mu_name]);
    let cross_space = chain!(
        &start,
        &end,
        function!(AGS.gamma, tags.chain_out, tags.chain_in, left),
        function!(AGS.gamma, tags.chain_out, tags.chain_in, right)
    );
    assert_eq!(
        simplify(&cross_space, GammaSimplifySettings::canonical()),
        cross_space
    );
}

#[test]
fn reversed_temporal_sandwich_retains_dimension_and_factored_coefficients() {
    use spenso::shadowing::IntoAtom;
    use symbolica::{function, symbol};

    let r = test_initialize();
    let tags = &spenso::network::tags::SPENSO_TAG;
    let d = Atom::var(symbol!("reversed_temporal::d"));
    let epsilon = symbol!("reversed_temporal::epsilon");
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    let x = Atom::var(symbol!("reversed_temporal::x"));
    let y = Atom::var(symbol!("reversed_temporal::y"));
    let power = (&x + &y).pow(7);
    let inverse = (&x - &y).pow(-3);
    let spectator = function!(symbol!("reversed_temporal::opaque"), &x + &y) * &power * &inverse;
    for dimension in [d.clone(), Atom::num(4)] {
        let mu =
            Minkowski {}.to_symbolic([&dimension, &Atom::var(symbol!("reversed_temporal::mu"))]);
        let reversed = function!(AGS.gamma, tags.chain_out, tags.chain_in, &mu);
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            // Transpose the complete Clifford identity. Physical gamma0 is
            // symmetric, so the reversed sandwich retains (2-D)*gamma0.
            let triple = chain!(&start, &end, &reversed, gamma0!(), &reversed);
            let actual = simplify(&(&spectator * &triple), settings);
            let expected =
                &spectator * (Atom::num(2) - &dimension) * chain!(&start, &end, gamma0!());
            assert_eq!(actual, expected);
            assert!(actual.contains(power.as_view()) && actual.contains(inverse.as_view()));
            assert_eq!(simplify(&actual, settings), actual);

            for padded in [
                chain!(&start, &end, gamma0!(), &reversed, gamma0!(), &reversed),
                chain!(&start, &end, &reversed, gamma0!(), &reversed, gamma0!()),
            ] {
                assert_eq!(
                    simplify(&padded, settings),
                    (Atom::num(2) - &dimension) * g!(&start, &end),
                );
                // The evanescent numerator must precede either Laurent pole.
                for pole in [1, 2] {
                    let input =
                        (&dimension - Atom::num(4)) * &padded / Atom::var(epsilon).pow(pole);
                    let finite = simplify(&input, settings)
                        .replace(d.to_pattern())
                        .with(Atom::num(4) - Atom::num(2) * Atom::var(epsilon))
                        .series(epsilon, 0, 0)
                        .unwrap()
                        .to_atom();
                    let metric = g!(&start, &end);
                    // Compare the independent Laurent coefficients in the
                    // same termwise form emitted by the scalar series owner.
                    let expected = if dimension != d {
                        Atom::Zero
                    } else if pole == 1 {
                        Atom::num(4) * &metric
                    } else {
                        Atom::num(4) * &metric / Atom::var(epsilon) - Atom::num(4) * &metric
                    };
                    assert_eq!(finite, expected);
                }
            }
            let closed = trace!(
                r.bis4.to_symbolic([]),
                gamma0!(),
                &reversed,
                gamma0!(),
                &reversed
            );
            assert_eq!(
                simplify(&closed, settings),
                Atom::num(4) * (Atom::num(2) - &dimension)
            );
            assert_eq!(
                simplify(
                    &closed,
                    GammaSimplifySettings {
                        evaluate_traces: false,
                        ..settings
                    }
                ),
                closed,
            );
        }
    }
}

#[test]
fn reversed_temporal_sandwich_keeps_unsupported_words_opaque() {
    use spenso::{
        network::library::symbolic::ETS, shadowing::IntoAtom,
        structure::abstract_index::AIND_SYMBOLS,
    };
    use symbolica::{function, symbol};

    let r = test_initialize();
    let tags = &spenso::network::tags::SPENSO_TAG;
    let d = Atom::var(symbol!("reversed_temporal_guards::d"));
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    for dimension in [d.clone(), Atom::num(4)] {
        let rep = Minkowski {}.to_symbolic([&dimension]);
        let mu = Minkowski {}.to_symbolic([
            &dimension,
            &Atom::var(symbol!("reversed_temporal_guards::mu")),
        ]);
        let nu = Minkowski {}.to_symbolic([
            &dimension,
            &Atom::var(symbol!("reversed_temporal_guards::nu")),
        ]);
        let reversed = function!(AGS.gamma, tags.chain_out, tags.chain_in, &mu);
        let reverse_nu = function!(AGS.gamma, tags.chain_out, tags.chain_in, &nu);
        let compact = function!(
            tags.rank_one_tensor_symbol("reversed_temporal_guards::p"),
            &rep
        );
        let reverse_compact = function!(AGS.gamma, tags.chain_out, tags.chain_in, &compact);
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            for word in [
                chain!(&start, &end, &reversed, gamma0!(), gamma!(&mu)),
                chain!(&start, &end, gamma!(&mu), gamma0!(), &reversed),
                chain!(&start, &end, &reversed, gamma0!(), &reverse_nu),
                chain!(&start, &end, &reverse_compact, gamma0!(), &reverse_compact),
                chain!(
                    slot!(r.bis_d, a),
                    slot!(r.bis_d, b),
                    &reversed,
                    gamma0!(),
                    &reversed
                ),
            ] {
                assert_eq!(simplify(&word, settings), word);
            }
            for component in 0..4 {
                let fixed = function!(ETS.delta, function!(AIND_SYMBOLS.cind, component), &rep);
                let reverse_fixed = function!(AGS.gamma, tags.chain_out, tags.chain_in, fixed);
                let word = chain!(&start, &end, &reverse_fixed, gamma0!(), &reverse_fixed);
                // Temporal-basis normalization was already supported. Spatial
                // fixed arguments must not acquire the summed (2-D) rule.
                let expected = if component == 0 {
                    chain!(&start, &end, gamma0!())
                } else {
                    word.clone()
                };
                assert_eq!(simplify(&word, settings), expected);
            }
        }
    }
    let mu = Atom::var(symbol!("reversed_temporal_guards::same_label"));
    let left = Minkowski {}.to_symbolic([&d, &mu]);
    let right = Minkowski {}.to_symbolic([&Atom::num(4), &mu]);
    let cross_space = chain!(
        &start,
        &end,
        function!(AGS.gamma, tags.chain_out, tags.chain_in, left),
        gamma0!(),
        function!(AGS.gamma, tags.chain_out, tags.chain_in, right),
    );
    for settings in [
        GammaSimplifySettings::canonical(),
        GammaSimplifySettings::repeated_pairs(),
    ] {
        assert_eq!(simplify(&cross_space, settings), cross_space);
    }
}

#[test]
fn captured_expanded_temporal_word_is_independent_of_internal_dummy_order() {
    use crate::tensor::{SymbolicNetExt, SymbolicNetParse};
    use spenso::{
        network::parsing::{ParseSettings, SchoonschipExpansionMode, ShorthandParsing},
        structure::{abstract_index::AbstractIndex, partial::PartialStructureExt},
    };
    use std::collections::BTreeMap;
    use symbolica::{function, id::Replacement, symbol};

    test_initialize();
    // Literal uncooked D11 chain from the rejected analytic numerator. Intern
    // its historical labels reversibly without changing the captured text.
    let raw = Atom::parse(
        include_str!("../../../tests/fixtures/d11_contracted_temporal_chain.sym"),
        "idenso",
        Default::default(),
    )
    .unwrap();
    let cooking = CookSettings::reversible().with_input_tags([SPENSO_TAG.index.clone()]);
    let chain = cooking.try_cook(raw.as_view()).unwrap();
    assert_eq!(cooking.uncook(chain.as_view()), raw);
    let captured = chain
        .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings {
            shorthand_parsing: ShorthandParsing::Expand {
                schoonschip: SchoonschipExpansionMode::full(),
                trace: false,
                chain: true,
            },
            ..Default::default()
        })
        .unwrap()
        .simple_execute::<()>()
        .unwrap();
    let AtomView::Mul(product) = captured.as_view() else {
        panic!("captured product");
    };
    assert_eq!(product.get_nargs(), 4);
    let mut counts = BTreeMap::<Atom, usize>::new();
    let mut gammas = Vec::new();
    for factor in product.iter() {
        let AtomView::Fun(matrix) = factor else {
            panic!("matrix factor");
        };
        assert!([AGS.gamma, AGS.gamma0].contains(&matrix.get_symbol()));
        for slot in matrix.iter().take(2) {
            *counts.entry(slot.to_owned()).or_default() += 1;
        }
        if matrix.get_symbol() == AGS.gamma {
            gammas.push(matrix);
        }
    }
    assert_eq!(gammas.len(), 2);
    let external = counts
        .iter()
        .filter_map(|(slot, count)| (*count == 1).then_some(slot.clone()))
        .collect::<Vec<_>>();
    assert_eq!(external.len(), 2);
    assert_eq!(counts.values().filter(|count| **count == 2).count(), 3);
    let first = gammas
        .iter()
        .find(|gamma| external.contains(&gamma.get(1).to_owned()))
        .unwrap();
    let r = first.get(1).to_owned();
    let a = first.get(0).to_owned();
    let other = gammas
        .iter()
        .find(|gamma| gamma.get(1) != r.as_view())
        .unwrap();
    let b = other.get(1).to_owned();
    let c = other.get(0).to_owned();
    let mu = first.get(2).to_owned();
    assert_eq!(other.get(2), mu.as_view());
    let s = external.iter().find(|slot| **slot != r).unwrap().clone();
    let AtomView::Fun(chain) = chain.as_view() else {
        panic!("captured chain");
    };
    assert_eq!(chain.get(0), r.as_view());
    assert_eq!(chain.get(1), s.as_view());
    assert_eq!(
        captured,
        function!(AGS.gamma, &a, &r, &mu)
            * function!(AGS.gamma, &c, &b, &mu)
            * function!(AGS.gamma0, &b, &a)
            * function!(AGS.gamma0, &c, &s)
    );
    let d = Atom::var(symbol!("gammalooprs::dim"));
    let reference = (Atom::num(2) - d) * g!(&s, &r);
    let fresh = ["a", "b", "c"].map(|name| {
        Bispinor {}.to_symbolic([
            Atom::num(4),
            Atom::var(symbol!(&format!("captured_reversed_temporal::{name}"))),
        ])
    });
    let power = (Atom::var(symbol!("captured_reversed_temporal::x"))
        + Atom::var(symbol!("captured_reversed_temporal::y")))
    .pow(7);
    let spectator = function!(symbol!("captured_reversed_temporal::opaque"), &power)
        / (Atom::var(symbol!("captured_reversed_temporal::u"))
            + Atom::var(symbol!("captured_reversed_temporal::v")))
        .pow(3);
    for permutation in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let forward = [&a, &b, &c]
            .into_iter()
            .zip(permutation)
            .map(|(old, new)| Replacement::new(old.to_pattern(), fresh[new].to_pattern()))
            .collect::<Vec<_>>();
        let backward = [&a, &b, &c]
            .into_iter()
            .zip(permutation)
            .map(|(old, new)| Replacement::new(fresh[new].to_pattern(), old.to_pattern()))
            .collect::<Vec<_>>();
        let word = captured.replace_multiple(&forward);
        assert_eq!(word.replace_multiple(&backward), captured);
        for factor in [Atom::one(), spectator.clone()] {
            let input = &word * &factor;
            let expected = &reference * &factor;
            assert_eq!(
                SymbolicTensor::infer(input.clone())
                    .unwrap()
                    .structure()
                    .slots()
                    .unwrap(),
                SymbolicTensor::infer(expected.clone())
                    .unwrap()
                    .structure()
                    .slots()
                    .unwrap()
            );
            for settings in [
                GammaSimplifySettings::canonical(),
                GammaSimplifySettings::repeated_pairs(),
            ] {
                let actual = simplify(&input, settings);
                assert_eq!(actual, expected, "dummy permutation {permutation:?}");
                assert_eq!(simplify(&actual, settings), actual);
                assert!(!actual.contains_symbol(AGS.gamma));
                if !factor.is_one() {
                    assert!(actual.contains(power.as_view()));
                }
            }
        }
    }
}

#[test]
fn captured_uniformly_reversed_gamma_pair_from_vacuum_projection_reduces_exactly() {
    use symbolica::{function, symbol};
    test_initialize();
    let tags = &spenso::network::tags::SPENSO_TAG;
    let d = Atom::var(symbol!("gammalooprs::dim"));
    let start = function!(
        symbol!("spenso::bis"),
        4,
        function!(symbol!("gammalooprs::hedge"), 0, 1)
    );
    let end = function!(
        symbol!("spenso::bis"),
        4,
        function!(symbol!("gammalooprs::hedge"), 1, 1)
    );
    let mu = function!(
        symbol!("spenso::mink"),
        &d,
        function!(symbol!("gammalooprs::dummy"), 1000013)
    );
    let reversed = function!(AGS.gamma, tags.chain_out, tags.chain_in, mu);
    let captured = chain!(&start, &end, gamma0!(), &reversed, &reversed, gamma0!());
    let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
    let cooked = cooking.try_cook(captured.as_view()).unwrap();
    assert_eq!(cooking.uncook(cooked.as_view()), captured);
    let reduced = cooking.uncook(simplify(&cooked, GammaSimplifySettings::canonical()).as_view());
    assert_eq!(reduced, d * g!(&start, &end));
}

#[test]
fn mixed_temporal_traces_reduce_without_fixing_formal_dimensions() {
    use spenso::{
        network::library::symbolic::ETS, shadowing::IntoAtom,
        structure::abstract_index::AIND_SYMBOLS,
    };
    use symbolica::function;

    let r = test_initialize();
    let mu = slot!(r.mink4, mu).into_atom();
    let nu = slot!(r.mink4, nu).into_atom();
    let time_mu = function!(ETS.delta, function!(AIND_SYMBOLS.cind, 0), mu.clone());
    let time_nu = function!(ETS.delta, function!(AIND_SYMBOLS.cind, 0), nu.clone());
    let expression = trace!(
        r.bis4.to_symbolic([]),
        gamma0!(),
        gamma!(mu.clone()),
        gamma0!(),
        gamma!(nu.clone()),
    );
    let expected = Atom::num(8) * time_mu * time_nu - Atom::num(4) * g!(mu, nu);
    let reduced = simplify(&expression, GammaSimplifySettings::default());
    assert!(!reduced.contains_symbol(spenso::network::tags::SPENSO_TAG.trace));
    assert_eq!(reduced, expected);
    assert_eq!(
        simplify(&reduced, GammaSimplifySettings::default()),
        reduced
    );

    let odd = trace!(
        r.bis4.to_symbolic([]),
        gamma0!(),
        gamma!(slot!(r.mink4, mu)),
        gamma!(slot!(r.mink4, nu)),
    );
    assert!(simplify(&odd, GammaSimplifySettings::default()).is_zero());

    // A formal trace normalization keeps the trace.
    let formal_spin = trace!(
        r.bis_d.to_symbolic([]),
        gamma0!(),
        gamma!(slot!(r.mink4, mu)),
        gamma0!(),
        gamma!(slot!(r.mink4, nu)),
    );
    assert!(
        simplify(&formal_spin, GammaSimplifySettings::default())
            .contains_symbol(spenso::network::tags::SPENSO_TAG.trace)
    );

    // Outside BMHV every Lorentz space contains e0, as for gamma0 crossing a
    // summed gamma of an open chain. A trace of formal-dimensional gammas uses
    // the time component of their own space and keeps their dimension.
    let formal_mu = slot!(r.mink_d, mu).into_atom();
    let formal_nu = slot!(r.mink_d, nu).into_atom();
    let formal_rho = slot!(r.mink_d, rho).into_atom();
    let time = |slot: &Atom| function!(ETS.delta, function!(AIND_SYMBOLS.cind, 0), slot.clone());
    let dimension = Atom::var(s!(d));
    let formal = trace!(
        r.bis4.to_symbolic([]),
        gamma0!(),
        gamma!(formal_mu.clone()),
        gamma0!(),
        gamma!(formal_nu.clone()),
    );
    let formal_expected = Atom::num(8) * time(&formal_mu) * time(&formal_nu)
        - Atom::num(4) * g!(formal_mu.clone(), formal_nu.clone());
    // The contracted pair of the N3LO on-shell counterterms, with an open
    // index: Tr(gamma(rho) gamma(mu) gamma(rho) gamma0) = 4 (2 - d) e0(mu).
    let sandwich = trace!(
        r.bis4.to_symbolic([]),
        gamma!(formal_rho.clone()),
        gamma!(formal_mu.clone()),
        gamma!(formal_rho.clone()),
        gamma0!(),
    );
    let sandwich_expected = Atom::num(4) * (Atom::num(2) - &dimension) * time(&formal_mu);
    for settings in [
        GammaSimplifySettings::default(),
        GammaSimplifySettings::canonical().with_scheme(GammaScheme::Ndr),
    ] {
        for (input, expected) in [(&formal, &formal_expected), (&sandwich, &sandwich_expected)] {
            let reduced = simplify(input, settings);
            assert!(
                !reduced.contains_symbol(spenso::network::tags::SPENSO_TAG.trace),
                "{reduced}"
            );
            assert_eq!(reduced.expand(), expected.expand());
            assert_eq!(simplify(&reduced, settings), reduced);
        }
    }
}

#[test]
fn contracted_temporal_sandwich_preserves_formal_dimension_and_scalar_factors() {
    use spenso::shadowing::IntoAtom;
    use symbolica::{function, symbol};

    let r = test_initialize();
    let d = Atom::var(symbol!("contracted_temporal::d"));
    let epsilon = symbol!("contracted_temporal::epsilon");
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    let x = Atom::var(symbol!("contracted_temporal::x"));
    let y = Atom::var(symbol!("contracted_temporal::y"));
    let retained_power = (&x + &y).pow(7);
    let spectator =
        function!(symbol!("contracted_temporal::opaque"), &x + &y) * &retained_power / (&x - &y);
    for dimension in [d.clone(), Atom::num(4)] {
        let mu =
            Minkowski {}.to_symbolic([&dimension, &Atom::var(symbol!("contracted_temporal::mu"))]);
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            let sandwich = chain!(&start, &end, gamma!(&mu), gamma0!(), gamma!(&mu));
            let reduced = simplify(&(&spectator * &sandwich), settings);
            let expected =
                &spectator * (Atom::num(2) - &dimension) * chain!(&start, &end, gamma0!());
            assert_eq!(reduced, expected);
            assert!(reduced.contains(retained_power.as_view()));
            assert_eq!(simplify(&reduced, settings), reduced);
            let closed_pair = chain!(&start, &end, gamma0!(), gamma!(&mu), gamma0!(), gamma!(&mu));
            assert_eq!(
                simplify(&closed_pair, settings),
                (Atom::num(2) - &dimension) * g!(&start, &end)
            );
            let trace = trace!(
                r.bis4.to_symbolic([]),
                gamma0!(),
                gamma!(&mu),
                gamma0!(),
                gamma!(&mu)
            );
            assert_eq!(
                simplify(&trace, settings),
                Atom::num(4) * (Atom::num(2) - &dimension)
            );
            let evanescent = (&dimension - Atom::num(4)) / Atom::var(epsilon) * &closed_pair;
            let finite = simplify(&evanescent, settings)
                .replace(d.to_pattern())
                .with(Atom::num(4) - Atom::num(2) * Atom::var(epsilon))
                .series(epsilon, 0, 0)
                .unwrap()
                .to_atom();
            assert_eq!(
                finite,
                if dimension == d {
                    Atom::num(4) * g!(&start, &end)
                } else {
                    Atom::Zero
                }
            );
        }
    }
}

#[test]
fn contracted_temporal_sandwich_keeps_fixed_components_and_other_spaces_distinct() {
    use spenso::{
        network::library::symbolic::ETS, shadowing::IntoAtom,
        structure::abstract_index::AIND_SYMBOLS,
    };
    use symbolica::{function, symbol};

    let r = test_initialize();
    let d = Atom::var(symbol!("contracted_temporal_controls::d"));
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    for dimension in [d.clone(), Atom::num(4)] {
        let rep = Minkowski {}.to_symbolic([&dimension]);
        let mu = Minkowski {}.to_symbolic([
            &dimension,
            &Atom::var(symbol!("contracted_temporal_controls::mu")),
        ]);
        let nu = Minkowski {}.to_symbolic([
            &dimension,
            &Atom::var(symbol!("contracted_temporal_controls::nu")),
        ]);
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            for i in 0..4 {
                let fixed = function!(ETS.delta, function!(AIND_SYMBOLS.cind, i), &rep);
                let word = chain!(&start, &end, gamma!(&fixed), gamma0!(), gamma!(&fixed));
                assert_eq!(simplify(&word, settings), chain!(&start, &end, gamma0!()));
                // A raw concrete structural port is not a native gamma input;
                // the admitted component spelling above is its basis vector.
                let fixed_slot =
                    Minkowski {}.to_symbolic([&dimension, &function!(AIND_SYMBOLS.cind, i)]);
                let raw_gamma = function!(AGS.gamma, &start, &end, fixed_slot);
                assert!(SymbolicTensor::infer(raw_gamma).is_err());
            }
            let distinct = chain!(&start, &end, gamma!(&mu), gamma0!(), gamma!(&nu));
            assert_eq!(simplify(&distinct, settings), distinct);
            let generic_spin = chain!(
                slot!(r.bis_d, a),
                slot!(r.bis_d, b),
                gamma!(&mu),
                gamma0!(),
                gamma!(&mu)
            );
            assert_eq!(simplify(&generic_spin, settings), generic_spin);
            let compact = function!(
                spenso::network::tags::SPENSO_TAG
                    .rank_one_tensor_symbol("contracted_temporal_controls::p"),
                &rep
            );
            let compact_word = chain!(&start, &end, gamma!(&compact), gamma0!(), gamma!(&compact));
            assert_eq!(simplify(&compact_word, settings), compact_word);
            let contracted_trace = trace!(
                r.bis4.to_symbolic([]),
                gamma0!(),
                gamma!(&mu),
                gamma0!(),
                gamma!(&mu)
            );
            assert_eq!(
                simplify(
                    &contracted_trace,
                    GammaSimplifySettings {
                        evaluate_traces: false,
                        ..settings
                    }
                ),
                contracted_trace
            );
        }
    }
    let left = Minkowski {}.to_symbolic([
        &d,
        &Atom::var(symbol!("contracted_temporal_controls::same_label")),
    ]);
    let right = Minkowski {}.to_symbolic([
        &Atom::num(4),
        &Atom::var(symbol!("contracted_temporal_controls::same_label")),
    ]);
    let cross_space = chain!(&start, &end, gamma!(left), gamma0!(), gamma!(right));
    assert_eq!(
        simplify(&cross_space, GammaSimplifySettings::canonical()),
        cross_space
    );
}

#[test]
fn captured_temporal_sandwich_from_vacuum_projection_reduces_exactly() {
    use symbolica::{function, symbol};
    test_initialize();
    let d = Atom::var(symbol!("gammalooprs::dim"));
    let start = function!(
        symbol!("spenso::bis"),
        4,
        function!(symbol!("gammalooprs::hedge"), 1, 1)
    );
    let end = function!(
        symbol!("spenso::bis"),
        4,
        function!(symbol!("gammalooprs::hedge"), 0, 1)
    );
    let mu = function!(
        symbol!("spenso::mink"),
        &d,
        function!(symbol!("gammalooprs::dummy"), 1000013)
    );
    // Exact ordered word retained after native two-loop vacuum tensor projection.
    let captured = chain!(&start, &end, gamma0!(), gamma!(&mu), gamma0!(), gamma!(&mu));
    let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
    let cooked = cooking.try_cook(captured.as_view()).unwrap();
    assert_eq!(cooking.uncook(cooked.as_view()), captured);
    let reduced = cooking.uncook(simplify(&cooked, GammaSimplifySettings::canonical()).as_view());
    assert_eq!(reduced, (Atom::num(2) - d) * g!(&start, &end));
}

#[test]
fn fixed_temporal_slash_uses_gamma_zero_without_fixing_lorentz_dimension() {
    use spenso::{
        network::library::symbolic::ETS, shadowing::IntoAtom,
        structure::abstract_index::AIND_SYMBOLS,
    };
    use symbolica::{function, symbol};

    let r = test_initialize();
    let dimension = Atom::var(symbol!("temporal_slash_dimension"));
    let vector_slot = Minkowski {}.to_symbolic([&dimension]);
    let temporal = function!(ETS.delta, function!(AIND_SYMBOLS.cind, 0), &vector_slot);
    let slash = gamma!(temporal);
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    let middle = slot!(r.bis4, c).into_atom();
    let evanescent = &dimension - Atom::num(4);
    for settings in [
        GammaSimplifySettings::canonical(),
        GammaSimplifySettings::repeated_pairs(),
    ] {
        for factors in [
            vec![gamma0!(), slash.clone()],
            vec![slash.clone(), gamma0!()],
            vec![slash.clone(), slash.clone()],
        ] {
            let expression = &evanescent * chain!(&start, &end; factors);
            assert_eq!(
                simplify(&expression, settings),
                &evanescent * g!(&start, &end),
            );
        }
        let projected =
            &evanescent * chain!(&middle, &start, gamma0!()) * chain!(&middle, &end, slash.clone());
        assert_eq!(
            simplify(&projected, settings),
            &evanescent * g!(&start, &end),
        );
    }
    let spatial = gamma!(function!(
        ETS.delta,
        function!(AIND_SYMBOLS.cind, 1),
        &vector_slot
    ));
    assert!(
        simplify(
            &chain!(&start, &end, spatial),
            GammaSimplifySettings::default()
        )
        .contains_symbol(AGS.gamma)
    );
}

#[test]
fn fixed_vector_sums_remain_admissible_after_formal_dirac_reduction() {
    use crate::tensor::{SymbolicNetExt, SymbolicNetParse};
    use spenso::{
        network::{
            library::symbolic::ETS,
            parsing::{ParseSettings, SchoonschipExpansionMode, ShorthandParsing},
            tags::SPENSO_TAG,
        },
        structure::abstract_index::{AIND_SYMBOLS, AbstractIndex},
    };
    use symbolica::function;

    let r = test_initialize();
    let a = r.bis4.to_symbolic([Atom::num(98201)]);
    let b = r.bis4.to_symbolic([Atom::num(98202)]);
    let c = r.bis4.to_symbolic([Atom::num(98203)]);
    let e = r.bis4.to_symbolic([Atom::num(98204)]);
    let q = SPENSO_TAG.rank_one_tensor_symbol("fixed_vector_sum::q");
    let mass = Atom::var(symbol!("fixed_vector_sum::M"));
    let spectator = function!(
        symbol!("fixed_vector_sum::opaque"; Scalar),
        (Atom::var(symbol!("fixed_vector_sum::x")) + Atom::var(symbol!("fixed_vector_sum::y")))
            .pow(11)
    );
    let settings = crate::tensor::AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical()),
        ..Default::default()
    };
    let expose = |value: &Atom| {
        value
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings {
                shorthand_parsing: ShorthandParsing::Expand {
                    schoonschip: SchoonschipExpansionMode {
                        inner_products: true,
                        expand_inside_chains: true,
                        expand_schoonship: true,
                    },
                    trace: false,
                    chain: false,
                },
                ..Default::default()
            })
            .unwrap()
            .simple_execute::<()>()
            .unwrap()
    };
    for dimension in [Atom::var(symbol!("fixed_vector_sum::D")), Atom::num(4)] {
        let compact = Minkowski {}.to_symbolic([&dimension]);
        let mu = Minkowski {}.to_symbolic([&dimension, &Atom::num(98205)]);
        let nu = Minkowski {}.to_symbolic([&dimension, &Atom::num(98206)]);
        let fixed = |i, port: &Atom| function!(ETS.delta, function!(AIND_SYMBOLS.cind, i), port);
        let momentum = function!(q, &compact);
        let spatial = (1..4).map(|i| fixed(i, &nu)).sum::<Atom>();
        let velocity = (0..4).map(|i| fixed(i, &compact)).sum::<Atom>();
        for component in 0..4 {
            let selected = function!(
                ETS.delta,
                function!(AIND_SYMBOLS.cind, component),
                &mass * &velocity
            );
            let selected = SymbolicTensor::infer(selected).unwrap().to_dots().unwrap();
            let sign = Atom::num(if component == 0 { 1 } else { -1 });
            assert_eq!(expose(selected.expression()), &sign * &mass);
            let weighted = function!(
                ETS.delta,
                function!(AIND_SYMBOLS.cind, component),
                &spectator * &mass * &velocity
            );
            let weighted = SymbolicTensor::infer(weighted).unwrap().to_dots().unwrap();
            assert!(weighted.expression().contains(spectator.as_view()));
            assert_eq!(expose(weighted.expression()), &sign * &mass * &spectator);
        }
        let prefix = spatial * gamma!(&a, &c, &nu) + function!(AGS.gamma0, &c, &a);
        let word = chain!(
            &c,
            &e,
            gamma!(&momentum),
            gamma!(&mu),
            gamma!(&momentum),
            gamma!(&(&mass * &velocity))
        );
        let source =
            SymbolicTensor::infer(&spectator * prefix * gamma!(&e, &b, &mu) * word).unwrap();
        assert_eq!(source.rank(), 2);
        let result = source.simplify_algebra(&settings).unwrap();
        assert_eq!(result.structure(), source.structure());
        assert!(result.expression().contains(spectator.as_view()));
        assert_eq!(
            SymbolicTensor::infer(result.expression().clone())
                .unwrap()
                .structure(),
            source.structure()
        );

        assert_eq!(result.simplify_algebra(&settings).unwrap(), result);
        if dimension != Atom::num(4) {
            let evanescent = (&dimension - Atom::num(4)) * g!(&a, &b);
            assert_eq!(
                SymbolicTensor::infer(evanescent.clone())
                    .unwrap()
                    .simplify_algebra(&settings)
                    .unwrap()
                    .expression(),
                &evanescent
            );
        }
        let other = Minkowski {}.to_symbolic([Atom::num(7)]);
        let mismatched = function!(
            ETS.delta,
            function!(AIND_SYMBOLS.cind, 0),
            fixed(0, &compact) + fixed(0, &other)
        );
        assert!(SymbolicTensor::infer(mismatched).is_err());
        let invalid = function!(ETS.delta, function!(AIND_SYMBOLS.cind, 0), g!(&mu, &nu));
        assert!(
            SymbolicTensor::infer(invalid).is_err(),
            "a rank-two operand is not a compact vector"
        );
    }
}

#[test]
fn fixed_spatial_slashes_anticommute_with_gamma_zero_in_symbolic_dimension() {
    use spenso::{
        network::library::symbolic::ETS, shadowing::IntoAtom,
        structure::abstract_index::AIND_SYMBOLS,
    };
    use symbolica::{function, symbol};
    let r = test_initialize();
    let dimension = Atom::var(symbol!("fixed_spatial_slash::d"));
    let vector_slot = Minkowski {}.to_symbolic([&dimension]);
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    let spectator = (&dimension - Atom::num(2))
        * (Atom::var(symbol!("fixed_spatial_slash::x"))
            + Atom::var(symbol!("fixed_spatial_slash::y")))
        .pow(7);
    for settings in [
        GammaSimplifySettings::canonical(),
        GammaSimplifySettings::repeated_pairs(),
    ] {
        for component in 1..4 {
            let spatial = gamma!(function!(
                ETS.delta,
                function!(AIND_SYMBOLS.cind, component),
                &vector_slot
            ));
            let temporal_first = chain!(&start, &end, gamma0!(), spatial.clone());
            let temporal_last = chain!(&start, &end, spatial.clone(), gamma0!());
            let canonical = simplify(&(&spectator * &temporal_first), settings);
            assert_eq!(
                canonical,
                -simplify(&(&spectator * &temporal_last), settings)
            );
            assert_eq!(simplify(&canonical, settings), canonical);
            assert!(simplify(&(temporal_first + temporal_last), settings).is_zero());
            assert_eq!(
                simplify(
                    &(&spectator * chain!(&start, &end, spatial.clone(), spatial.clone())),
                    settings
                ),
                -&spectator * g!(&start, &end)
            );
            let conjugated = simplify(
                &(&spectator * chain!(&start, &end, gamma0!(), spatial.clone(), gamma0!())),
                settings,
            );
            assert_eq!(
                conjugated,
                simplify(&(-&spectator * chain!(&start, &end, spatial)), settings)
            );
        }
        let momentum = function!(
            spenso::network::tags::SPENSO_TAG.rank_one_tensor_symbol("fixed_spatial_slash::p"),
            &vector_slot
        );
        let generic = chain!(&start, &end, gamma0!(), gamma!(momentum.clone()))
            + chain!(&start, &end, gamma!(momentum), gamma0!());
        assert!(
            !simplify(&generic, settings).is_zero(),
            "a general momentum slash has a nonzero temporal anticommutator"
        );
        let mu =
            Minkowski {}.to_symbolic([&dimension, &Atom::var(symbol!("fixed_spatial_slash::mu"))]);
        let unrestricted_trace = trace!(r.bis4.to_symbolic([]), gamma!(mu.clone()), gamma!(mu));
        assert_eq!(
            simplify(&unrestricted_trace, settings),
            Atom::num(4) * &dimension
        );
    }
}

#[test]
fn gamma_zero_chain_composition_preserves_order_for_small_and_large_dummy_labels() {
    use spenso::shadowing::IntoAtom;
    use symbolica::{function, symbol};
    let r = test_initialize();
    let mu = slot!(r.mink_d, mu).into_atom();
    let nu = slot!(r.mink_d, nu).into_atom();
    let tags = &*spenso::network::tags::SPENSO_TAG;
    let transposed_mu = function!(AGS.gamma, tags.chain_out, tags.chain_in, &mu);
    let transposed_nu = function!(AGS.gamma, tags.chain_out, tags.chain_in, &nu);
    let spectator = (Atom::var(symbol!("gamma_zero_chain_composition::x"))
        + Atom::var(symbol!("gamma_zero_chain_composition::y")))
    .pow(11);
    for dummy_label in [0, 1000000] {
        // Typed inference admits atomic/scoped indices, not the old arbitrary
        // index(label) metadata. Keep the same label ordering with typed indices.
        let [left, right, middle] = [1, 2, dummy_label].map(|label| {
            r.bis4
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(label))
                .into_atom()
        });
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            for (source, expected, reversed) in [
                (
                    gamma0!(&left, &middle) * gamma!(&middle, &right, &mu),
                    chain!(&left, &right, gamma0!(), gamma!(&mu)),
                    chain!(&right, &left, &transposed_mu, gamma0!()),
                ),
                (
                    gamma!(&left, &middle, &mu) * gamma0!(&middle, &right),
                    chain!(&left, &right, gamma!(&mu), gamma0!()),
                    chain!(&right, &left, gamma0!(), &transposed_mu),
                ),
            ] {
                let actual = simplify(&(&spectator * source), settings);
                // The self-dual collector may choose either traversal. These
                // are exactly equivalent by (AB)^T = B^T A^T and gamma0^T = gamma0,
                // with the external endpoints exchanged in the reversed form.
                assert!(
                    actual == simplify(&(&spectator * expected), settings)
                        || actual == simplify(&(&spectator * reversed), settings),
                    "unexpected chain orientation: {actual}"
                );
                assert_eq!(simplify(&actual, settings), actual);
                let collected = collect(&actual);
                assert_eq!(collect(&collected), collected);
            }
            let arbitrary_same_input = gamma!(&middle, &left, &mu) * gamma!(&middle, &right, &nu);
            let actual = simplify(&arbitrary_same_input, settings);
            for ordinary_product in [
                chain!(&left, &right, gamma!(&mu), gamma!(&nu)),
                chain!(&right, &left, &transposed_nu, &transposed_mu),
            ] {
                assert_ne!(
                    actual,
                    simplify(&ordinary_product, settings),
                    "ordinary gamma matrices must not acquire a transpose symmetry"
                );
            }
            // Distinct chain lengths keep this closed contraction explicit,
            // rather than encoding a tensor square as an opaque scalar power.
            let closed = chain!(&left, &middle, gamma0!())
                * chain!(&left, &middle, gamma0!(), gamma0!(), gamma0!());
            assert_eq!(simplify(&closed, settings), Atom::num(4));
        }
    }
}

#[test]
fn gamma_zero_symbolic_spin_does_not_use_four_dimensional_identity() {
    use spenso::shadowing::IntoAtom;
    let r = test_initialize();
    let mu = slot!(r.mink_d, mu).into_atom();
    // The special symmetry join is confined to the existing four-dimensional
    // spinor convention, even when the Lorentz dimension remains symbolic.
    let a = slot!(r.bis_d, a).into_atom();
    let b = slot!(r.bis_d, b).into_atom();
    let c = slot!(r.bis_d, c).into_atom();
    let generic_spin = chain!(&a, &b, gamma0!()) * chain!(&a, &c, gamma!(&mu));
    // The new collector represents common-end joins by an explicit transpose.
    // Keep that normal-form change, but require the symbolic-spin word to stay
    // unreduced: the four-dimensional gamma0 symmetry cannot be used here.
    let collected = collect(&generic_spin);
    assert_eq!(
        simplify(&generic_spin, GammaSimplifySettings::canonical()),
        collected
    );
}

#[test]
fn gamma_zero_common_end_joins_preserve_physical_transpose_symmetry() {
    use spenso::shadowing::IntoAtom;
    let r = test_initialize();
    let left = slot!(r.bis4, gamma_zero_common_left).into_atom();
    let right = slot!(r.bis4, gamma_zero_common_right).into_atom();
    let middle = slot!(r.bis4, gamma_zero_common_middle).into_atom();
    let mu = slot!(r.mink_d, gamma_zero_common_mu).into_atom();
    let tags = &*spenso::network::tags::SPENSO_TAG;
    let transposed_mu = symbolica::function!(AGS.gamma, tags.chain_out, tags.chain_in, &mu);
    for settings in [
        GammaSimplifySettings::canonical(),
        GammaSimplifySettings::repeated_pairs(),
    ] {
        for (source, expected, reversed) in [
            (
                gamma0!(&middle, &left) * gamma!(&middle, &right, &mu),
                chain!(&left, &right, gamma0!(), gamma!(&mu)),
                chain!(&right, &left, &transposed_mu, gamma0!()),
            ),
            (
                gamma!(&left, &middle, &mu) * gamma0!(&right, &middle),
                chain!(&left, &right, gamma!(&mu), gamma0!()),
                chain!(&right, &left, gamma0!(), &transposed_mu),
            ),
        ] {
            let actual = simplify(&source, settings);
            assert!(
                actual == simplify(&expected, settings) || actual == simplify(&reversed, settings),
                "unexpected chain orientation: {actual}"
            );
        }
    }
}

#[test]
fn fixed_minkowski_basis_products_contract_through_typed_pipeline() {
    use spenso::{dot, network::library::symbolic::ETS, structure::abstract_index::AIND_SYMBOLS};
    use symbolica::{function, symbol};
    test_initialize();
    let dimension = Atom::var(symbol!("fixed_basis_pipeline::d"));
    let vector_slot = Minkowski {}.to_symbolic([&dimension]);
    let basis = |component| {
        function!(
            ETS.delta,
            function!(AIND_SYMBOLS.cind, component),
            &vector_slot
        )
    };
    let spectator = (&dimension - Atom::num(2))
        * (Atom::var(symbol!("fixed_basis_pipeline::x"))
            + Atom::var(symbol!("fixed_basis_pipeline::y")))
        .pow(9);
    for left in 0..4 {
        for right in 0..4 {
            let sign = if left != right {
                0
            } else if left == 0 {
                1
            } else {
                -1
            };
            for product in [
                g!(basis(left), basis(right)),
                dot!(basis(left), basis(right)),
            ] {
                let input = &spectator * product;
                let actual = collect(&input);
                assert_eq!(actual, Atom::num(sign) * &spectator);
                assert_eq!(collect(&actual), actual);
            }
        }
    }
}

/// Gamma0 is the slash of the time basis vector, so the free Clifford algebra
/// map `gamma0 -> gamma(nu)`, `e0(x) -> g(nu, x)` preserves every relation of a
/// word with one gamma0. The pure-gamma image then has a canonical normal form,
/// expanded so that equal scalar coefficients compare equal.
fn temporal_image(expression: &Atom, nu: &Atom) -> Atom {
    let [row, column, slot] = ["row_", "column_", "slot_"].map(|name| Atom::var(symbol!(name)));
    let image = expression
        .replace(function!(AGS.gamma0, &row, &column).to_pattern())
        .with(function!(AGS.gamma, &row, &column, nu).to_pattern())
        .replace(function!(ETS.delta, function!(AIND_SYMBOLS.cind, 0), &slot).to_pattern())
        .with(ETS.metric(nu, &slot).to_pattern());
    simplify(&image, GammaSimplifySettings::canonical()).expand()
}

/// The metric term `g(gamma0, a)` of the two-slash sandwich: the time component
/// of `a` times the identity chain.
fn temporal_image_metric(slash: &Atom) -> Atom {
    let AtomView::Fun(gamma) = slash.as_view() else {
        unreachable!("the interior slash is a gamma factor")
    };
    let r = test_initialize();
    function!(ETS.delta, function!(AIND_SYMBOLS.cind, 0), gamma.get(2))
        * g!(slot!(r.bis4, a), slot!(r.bis4, b))
}

#[test]
fn summed_gamma_pairs_contract_across_gamma_zero_in_symbolic_dimension() {
    let r = test_initialize();
    let d = Atom::var(symbol!("temporal_bubble::d"));
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    let spectator = (Atom::var(symbol!("temporal_bubble::x"))
        + Atom::var(symbol!("temporal_bubble::y")))
    .pow(7);
    for dimension in [d.clone(), Atom::num(4)] {
        let mink = |name: &str| Minkowski {}.to_symbolic([&dimension, &Atom::var(symbol!(name))]);
        let mu = mink("temporal_bubble::mu");
        let nu = mink("temporal_bubble::nu");
        let [a, b, c] = ["alpha", "beta", "gamma"]
            .map(|name| gamma!(mink(&format!("temporal_bubble::{name}"))));
        let around = |middle: &[Atom]| {
            let mut factors = vec![gamma!(&mu)];
            factors.extend_from_slice(middle);
            factors.push(gamma!(&mu));
            chain!(&start, &end; factors)
        };
        let word = |middle: &[Atom]| chain!(&start, &end; middle);
        let t = gamma0!();
        // Textbook d-dimensional sandwiches, with gamma0 as one interior slash.
        let identities = [
            (
                around(&[t.clone(), a.clone()]),
                (&dimension - Atom::num(4)) * word(&[t.clone(), a.clone()])
                    + Atom::num(4) * temporal_image_metric(&a),
            ),
            (
                around(&[a.clone(), t.clone()]),
                (&dimension - Atom::num(4)) * word(&[a.clone(), t.clone()])
                    + Atom::num(4) * temporal_image_metric(&a),
            ),
            (
                around(&[a.clone(), t.clone(), b.clone()]),
                Atom::num(-2) * word(&[b.clone(), t.clone(), a.clone()])
                    + (Atom::num(4) - &dimension) * word(&[a.clone(), t.clone(), b.clone()]),
            ),
            (
                around(&[a.clone(), t.clone(), b.clone(), c.clone()]),
                Atom::num(2) * word(&[c.clone(), a.clone(), t.clone(), b.clone()])
                    + Atom::num(2) * word(&[b.clone(), t.clone(), a.clone(), c.clone()])
                    + (&dimension - Atom::num(4))
                        * word(&[a.clone(), t.clone(), b.clone(), c.clone()]),
            ),
        ];
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            for (input, expected) in &identities {
                let reduced = simplify(&(&spectator * input), settings);
                assert!(
                    !reduced.contains(mu.as_view()),
                    "{input} kept its summed index: {reduced}"
                );
                assert!(reduced.contains(spectator.as_view()));
                assert_eq!(simplify(&reduced, settings), reduced);
                let image = temporal_image(&reduced, &nu);
                assert_eq!(image, temporal_image(&(&spectator * input), &nu));
                assert_eq!(image, temporal_image(&(&spectator * expected), &nu));
            }
        }
    }
}

#[test]
fn uniformly_reversed_temporal_chains_transpose_to_contract_summed_pairs() {
    let r = test_initialize();
    let tags = &*SPENSO_TAG;
    let d = Atom::var(symbol!("reversed_temporal_bubble::d"));
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    for dimension in [d.clone(), Atom::num(4)] {
        let mink = |name: &str| {
            Minkowski {}.to_symbolic([
                &dimension,
                &Atom::var(symbol!(format!("reversed_temporal_bubble::{name}"))),
            ])
        };
        let [mu, nu, alpha, beta] = ["mu", "nu", "alpha", "beta"].map(mink);
        let reversed = |index: &Atom| function!(AGS.gamma, tags.chain_out, tags.chain_in, index);
        let reversed_gamma0 = function!(AGS.gamma0, tags.chain_out, tags.chain_in);
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            for temporal in [gamma0!(), reversed_gamma0.clone()] {
                // chain(a, b, F1^T ... Fk^T) = chain(b, a, Fk ... F1), with the
                // physical gamma0 symmetric.
                for (transposed, forward) in [
                    (
                        chain!(
                            &start,
                            &end,
                            reversed(&mu),
                            &temporal,
                            reversed(&alpha),
                            reversed(&mu)
                        ),
                        chain!(
                            &end,
                            &start,
                            gamma!(&mu),
                            gamma!(&alpha),
                            gamma0!(),
                            gamma!(&mu)
                        ),
                    ),
                    (
                        chain!(
                            &start,
                            &end,
                            reversed(&mu),
                            reversed(&beta),
                            &temporal,
                            reversed(&alpha),
                            reversed(&mu)
                        ),
                        chain!(
                            &end,
                            &start,
                            gamma!(&mu),
                            gamma!(&alpha),
                            gamma0!(),
                            gamma!(&beta),
                            gamma!(&mu)
                        ),
                    ),
                ] {
                    let reduced = simplify(&transposed, settings);
                    assert!(!reduced.contains(mu.as_view()), "{reduced}");
                    assert_eq!(reduced, simplify(&forward, settings));
                    assert_eq!(temporal_image(&reduced, &nu), temporal_image(&forward, &nu));
                }
            }
            // Mixed orientations, distinct arguments and formal spin keep the
            // exact reversed word.
            for word in [
                chain!(
                    &start,
                    &end,
                    reversed(&mu),
                    gamma0!(),
                    reversed(&alpha),
                    gamma!(&mu)
                ),
                chain!(
                    &start,
                    &end,
                    reversed(&mu),
                    gamma0!(),
                    reversed(&alpha),
                    reversed(&beta)
                ),
                chain!(
                    slot!(r.bis_d, a),
                    slot!(r.bis_d, b),
                    reversed(&mu),
                    gamma0!(),
                    reversed(&alpha),
                    reversed(&mu)
                ),
            ] {
                assert_eq!(simplify(&word, settings), word);
            }
        }
    }
}

#[test]
fn blocked_pairs_around_gamma_zero_do_not_undo_canonical_order() {
    let r = test_initialize();
    let d = Atom::var(symbol!("blocked_temporal_pair::d"));
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    let slot = |dimension: &Atom, name: &str| {
        Minkowski {}.to_symbolic([
            dimension,
            &Atom::var(symbol!(format!("blocked_temporal_pair::{name}"))),
        ])
    };
    let [mu, nu] = ["mu", "nu"].map(|name| slot(&d, name));
    let [alpha, beta] = ["alpha", "beta"].map(|name| gamma!(slot(&Atom::num(4), name)));
    for barrier in [[alpha, gamma0!(), beta], [gamma5!(), gamma0!(), gamma5!()]] {
        let word = |prefix: &[&Atom], suffix: &Atom| {
            let factors = prefix
                .iter()
                .map(|index| gamma!(*index))
                .chain(barrier.iter().cloned())
                .chain([gamma!(suffix)])
                .collect::<Vec<_>>();
            chain!(&start, &end; factors)
        };
        let mut reordered = 0;
        for (free, summed) in [(&nu, &mu), (&mu, &nu)] {
            let input = word(&[free, summed], summed);
            // The summed gamma cannot cross the barrier, so only the leading
            // pair is sorted: {gamma(free), gamma(summed)} = 2 g(free, summed).
            let swapped = Atom::num(2) * word(&[], free) - word(&[summed, free], summed);
            let canonical = simplify(&input, GammaSimplifySettings::canonical());
            if canonical == swapped {
                reordered += 1;
            } else {
                assert_eq!(canonical, input);
            }
            assert_eq!(
                simplify(&canonical, GammaSimplifySettings::canonical()),
                canonical
            );
            assert_eq!(
                simplify(&input, GammaSimplifySettings::repeated_pairs()),
                input
            );
        }
        assert_eq!(reordered, 1, "exactly one index order is canonical");
    }
}

#[test]
fn summed_pair_contracts_around_blocked_momentum_pair() {
    let r = test_initialize();
    let d = Atom::var(symbol!("nested_temporal_pair::d"));
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    for dimension in [d, Atom::num(4)] {
        let [mu, nu, alpha, beta] = ["mu", "nu", "alpha", "beta"].map(|name| {
            Minkowski {}.to_symbolic([
                &dimension,
                &Atom::var(symbol!(format!("nested_temporal_pair::{name}"))),
            ])
        });
        let slash = gamma!(function!(
            SPENSO_TAG.rank_one_tensor_symbol("nested_temporal_pair::p"),
            Minkowski {}.to_symbolic([&dimension])
        ));
        // The inner momentum pair is shorter but cannot cross gamma0. It must
        // not pull its gamma back over the summed one.
        let word = chain!(
            &start,
            &end,
            gamma!(&mu),
            gamma!(&alpha),
            gamma!(&beta),
            &slash,
            gamma0!(),
            &slash,
            gamma!(&mu)
        );
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            let reduced = simplify(&word, settings);
            assert!(!reduced.contains(mu.as_view()), "{reduced}");
            assert_eq!(simplify(&reduced, settings), reduced);
            assert_eq!(temporal_image(&reduced, &nu), temporal_image(&word, &nu));
        }
    }
}

#[test]
fn summed_pairs_contract_around_momentum_slashes_and_two_gamma_zeros() {
    let r = test_initialize();
    let d = Atom::var(symbol!("temporal_interiors::d"));
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    let t = gamma0!();
    for dimension in [d, Atom::num(4)] {
        let [mu, alpha, beta] = ["mu", "alpha", "beta"].map(|name| {
            gamma!(Minkowski {}.to_symbolic([
                &dimension,
                &Atom::var(symbol!(format!("temporal_interiors::{name}"))),
            ]))
        });
        let compact = Minkowski {}.to_symbolic([&dimension]);
        let momentum = function!(
            SPENSO_TAG.rank_one_tensor_symbol("temporal_interiors::p"),
            &compact
        );
        let slash = gamma!(&momentum);
        let energy = ETS.metric_literal(
            function!(ETS.delta, function!(AIND_SYMBOLS.cind, 0), &compact),
            &momentum,
        );
        let evanescent = &dimension - Atom::num(4);
        let identities = [
            // gamma^mu t pslash gamma_mu = 4 t.p + (d-4) t pslash.
            (
                chain!(&start, &end, &mu, &t, &slash, &mu),
                Atom::num(4) * energy * g!(&start, &end)
                    + &evanescent * chain!(&start, &end, &t, &slash),
            ),
            // gamma^mu a b a gamma_mu = (2-d) a b a.
            (
                chain!(&start, &end, &mu, &t, &alpha, &t, &mu),
                (Atom::num(2) - &dimension) * chain!(&start, &end, &t, &alpha, &t),
            ),
            // gamma^mu a b a c gamma_mu = 2 c a b a + (d-2) a b a c.
            (
                chain!(&start, &end, &mu, &t, &alpha, &t, &beta, &mu),
                Atom::num(2) * chain!(&start, &end, &beta, &t, &alpha, &t)
                    + (&dimension - Atom::num(2)) * chain!(&start, &end, &t, &alpha, &t, &beta),
            ),
        ];
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            for (input, expected) in &identities {
                let reduced = simplify(input, settings);
                assert_eq!(reduced.expand(), expected.expand());
                assert_eq!(simplify(&reduced, settings), reduced);
            }
        }
    }
}

#[test]
fn bmhv_hatted_gammas_cross_gamma_zero_without_time_component() {
    let r = test_initialize();
    let spaces = BmhvSpaces::new(
        symbol!("bmhv_temporal_pair::d"),
        symbol!("bmhv_temporal_pair::dh"),
    )
    .unwrap();
    let dh = Atom::var(spaces.hat());
    let start = slot!(r.bis4, a).into_atom();
    let end = slot!(r.bis4, b).into_atom();
    let gamma = |dimension: &Atom, name: &str| {
        gamma!(Minkowski {}.to_symbolic([
            dimension,
            &Atom::var(symbol!(format!("bmhv_temporal_pair::{name}"))),
        ]))
    };
    let hat = gamma(&dh, "mu");
    let other = gamma(&dh, "nu");
    let bar = gamma(&Atom::num(4), "mu");
    let full = gamma(&Atom::var(spaces.full()), "mu");
    let t = gamma0!();
    let [chain_in, chain_out] = [SPENSO_TAG.chain_in, SPENSO_TAG.chain_out];
    let reversed_slot =
        Minkowski {}.to_symbolic([&dh, &Atom::var(symbol!("bmhv_temporal_pair::reversed"))]);
    // Neither factor has a canonical BMHV letter, so the word reaches the
    // generic Clifford rules unsplit.
    for opaque in [
        function!(AGS.charge_conjugation, chain_in, chain_out),
        function!(AGS.gamma, chain_out, chain_in, reversed_slot),
    ] {
        let word =
            |factors: &[&Atom]| chain!(&start, &end; factors.iter().copied().chain([&opaque]));
        let identities = [
            (word(&[&hat, &t, &hat]), -&dh * word(&[&t])),
            (
                word(&[&hat, &t, &other, &hat]),
                Atom::num(2) * word(&[&other, &t]) + &dh * word(&[&t, &other]),
            ),
            (
                word(&[&hat, &other, &t, &hat]),
                (&dh - Atom::num(2)) * word(&[&other, &t]),
            ),
            // The barred pair keeps the four-dimensional sandwich, and an
            // unsplit full pair stays in place.
            (word(&[&bar, &t, &bar]), Atom::num(-2) * word(&[&t])),
            (word(&[&full, &t, &full]), word(&[&full, &t, &full])),
        ];
        for settings in [
            GammaSimplifySettings::canonical(),
            GammaSimplifySettings::repeated_pairs(),
        ] {
            let settings = settings.with_scheme(GammaScheme::Bmhv(spaces));
            for (input, expected) in &identities {
                let reduced = simplify(input, settings);
                assert!(
                    !reduced.contains_symbol(ETS.delta),
                    "hatted slots have no time component: {reduced}"
                );
                assert_eq!(reduced.expand(), expected.expand());
                assert_eq!(simplify(&reduced, settings), reduced);
            }
        }
    }
}

/// The temporal trace reduction of formal-dimension gammas under each gamma
/// scheme. Outside BMHV, odd traces vanish and the gamma5 schemes reduce
/// gamma5-free traces as NDR does, while a gamma5 pair keeps the conditions of
/// its own scheme: only the anticommuting schemes cancel it across formal
/// gammas. BMHV keeps every trace of a formal dimension other than its own
/// spaces compact, since only its split slots decide whether gamma0 belongs to
/// their space.
#[test]
fn formal_temporal_traces_follow_the_gamma_scheme() {
    let r = test_initialize();
    let [mu, nu, rho] = [
        slot!(r.mink_d, mu),
        slot!(r.mink_d, nu),
        slot!(r.mink_d, rho),
    ]
    .map(IntoAtom::into_atom);
    let time = |slot: &Atom| function!(ETS.delta, function!(AIND_SYMBOLS.cind, 0), slot.clone());
    let dimension = Atom::var(s!(d));
    let is_compact = |atom: &Atom| atom.contains_symbol(SPENSO_TAG.trace);
    let even = trace!(
        r.bis4.to_symbolic([]),
        gamma0!(),
        gamma!(mu.clone()),
        gamma0!(),
        gamma!(nu.clone()),
    );
    let even_expected =
        Atom::num(8) * time(&mu) * time(&nu) - Atom::num(4) * g!(mu.clone(), nu.clone());
    let sandwich = trace!(
        r.bis4.to_symbolic([]),
        gamma!(rho.clone()),
        gamma!(mu.clone()),
        gamma!(rho.clone()),
        gamma0!(),
    );
    let sandwich_expected = Atom::num(4) * (Atom::num(2) - &dimension) * time(&mu);
    let odd = trace!(
        r.bis4.to_symbolic([]),
        gamma!(mu.clone()),
        gamma!(nu.clone()),
        gamma0!(),
    );
    let pair = trace!(
        r.bis4.to_symbolic([]),
        gamma5!(),
        gamma!(mu.clone()),
        gamma5!(),
        gamma0!(),
        gamma!(nu.clone()),
        gamma0!(),
    );

    for scheme in [
        GammaScheme::FourDimensional,
        GammaScheme::Ndr,
        GammaScheme::AnticommutingGamma5Pairs,
        GammaScheme::Larin,
    ] {
        let settings = GammaSimplifySettings::canonical().with_scheme(scheme);
        assert!(simplify(&odd, settings).is_zero(), "{scheme:?}");
        for (input, expected) in [(&even, &even_expected), (&sandwich, &sandwich_expected)] {
            let reduced = simplify(input, settings);
            assert!(!is_compact(&reduced), "{scheme:?}: {reduced}");
            assert_eq!(reduced.expand(), expected.expand(), "{scheme:?}");
            assert_eq!(simplify(&reduced, settings), reduced, "{scheme:?}");
        }
        // Only the anticommuting schemes cancel a pair across formal gammas.
        let reduced = simplify(&pair, settings);
        match scheme {
            GammaScheme::Ndr | GammaScheme::AnticommutingGamma5Pairs => {
                assert_eq!(reduced.expand(), (-&even_expected).expand(), "{scheme:?}");
            }
            _ => assert!(is_compact(&reduced), "{scheme:?}: {reduced}"),
        }
        assert_eq!(simplify(&reduced, settings), reduced, "{scheme:?}");
    }

    let spaces = BmhvSpaces::new(
        symbol!("formal_temporal_trace::d"),
        symbol!("formal_temporal_trace::dh"),
    )
    .unwrap();
    let bmhv = GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces));
    for input in [&even, &sandwich, &odd] {
        let reduced = simplify(input, bmhv);
        assert!(is_compact(&reduced), "{reduced}");
        assert_eq!(simplify(&reduced, bmhv), reduced);
    }
}
