mod powers;

use super::*;
use crate::dirac::{GammaScheme, GammaSimplifySettings};
use crate::epsilon;
use crate::representations::Bispinor;
use crate::tensor::AlgebraSettings;
use crate::test_support;
use crate::{bis, gamma, gamma5};
use spenso::network::tags::SPENSO_TAG;
use spenso::{chain, trace};
use std::collections::HashMap;
use std::iter;
use symbolica::atom::{AtomCore, FunctionBuilder, Symbol};
use symbolica::symbol;

fn name(label: &str) -> Symbol {
    symbol!(&format!("larin_test::{label}"))
}

fn slot(label: &str) -> Atom {
    Minkowski {}
        .new_rep(name("D"))
        .to_symbolic([Atom::var(name(label))])
}

fn indexed(tensor: SymbolicTensor<PartialStructure>, labels: &[&str]) -> Atom {
    let mapping: HashMap<_, _> = labels
        .iter()
        .enumerate()
        .map(|(position, label)| (position, AbstractIndex::from(name(label))))
        .collect();
    assert_eq!(tensor.rank(), labels.len());
    tensor.materialize_interface_ports(&mapping).unwrap()
}

fn reduce(expr: Atom) -> Atom {
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
        epsilon: true,
        ..Default::default()
    };
    SymbolicTensor::infer(expr)
        .unwrap()
        .simplify_algebra(&settings)
        .unwrap()
        .into_expression()
}

#[test]
fn raw_pseudoscalar_trace_has_the_idenso_epsilon_sign() {
    test_support::test_initialize();
    let slots = ["a", "b", "c", "e"].map(slot);
    let word = trace!(bis!(4); [gamma5!()].into_iter().chain(slots.iter().map(|s| gamma!(s))));
    let expected = Atom::num(4) * epsilon::epsilon(slots.iter());
    assert_eq!(reduce(word).expand(), expected);
}

#[test]
fn axial_current_is_the_three_form_with_the_current_index_first() {
    test_support::test_initialize();
    let dim = name("D").into();
    let current = indexed(Larin::axial_current(dim).unwrap(), &["i", "j", "mu"]);
    let slots = ["nu", "rho", "sigma"].map(slot);
    let rest = chain!(bis!(4, name("j")), bis!(4, name("i")); slots.iter().map(|s| gamma!(s)));
    let expected = Atom::num(-4) * epsilon::epsilon(["mu", "nu", "rho", "sigma"].map(slot));
    assert_eq!(reduce(current * rest).expand(), expected);
}

#[test]
fn axial_current_norm_retains_evanescent_terms() {
    test_support::test_initialize();
    let dim = name("D").into();
    let left = indexed(Larin::axial_current(dim).unwrap(), &["i", "j", "mu"]);
    let right = indexed(Larin::axial_current(dim).unwrap(), &["j", "i", "mu"]);
    let d = Atom::var(name("D"));
    let falling_factorial = &d * (&d - 1) * (&d - 2) * (&d - 3);
    assert_eq!(
        (reduce(left * right) + falling_factorial * 2 / 3).expand(),
        Atom::Zero
    );
}

#[test]
fn pseudoscalar_norm_uses_the_four_form() {
    test_support::test_initialize();
    let dim = name("D").into();
    let left = indexed(Larin::pseudoscalar(dim).unwrap(), &["i", "j"]);
    let right = indexed(Larin::pseudoscalar(dim).unwrap(), &["j", "i"]);
    let d = Atom::var(name("D"));
    let falling_factorial = &d * (&d - 1) * (&d - 2) * (&d - 3);
    assert_eq!(
        (reduce(left * right) - falling_factorial / 6).expand(),
        Atom::Zero
    );
}

#[test]
fn words_without_a_lorentz_dimension_do_not_assume_four() {
    test_support::test_initialize();
    let raw = trace!(bis!(4); [gamma5!(), gamma5!()]);
    assert_eq!(reduce(raw.clone()), raw);
}

#[test]
fn gamma_sandwich_reads_the_grade_four_eigenvalue() {
    test_support::test_initialize();
    let dim = name("D").into();
    let pseudoscalar = indexed(Larin::pseudoscalar(dim).unwrap(), &["i", "j"]);
    let chain = chain!(bis!(4, name("i")), bis!(4, name("j")); [gamma!(slot("a")), gamma5!(), gamma!(slot("a"))]);
    let canonical = |expression: Atom| {
        SymbolicTensor::infer(expression.expand())
            .unwrap()
            .canonize()
            .unwrap()
            .into_expression()
    };
    let d = Atom::var(name("D"));
    assert_eq!(
        canonical(reduce(chain)),
        canonical((d - 8) * reduce(pseudoscalar))
    );
}

#[test]
fn two_raw_pseudoscalars_separated_by_gammas_do_not_anticommute_in_d() {
    test_support::test_initialize();
    let trace = trace!(bis!(4); [gamma5!(), gamma!(slot("a")), gamma5!(), gamma!(slot("a"))]);
    let d = Atom::var(name("D"));
    let expected = (&d - 8) * &d * (&d - 1) * (&d - 2) * (&d - 3) / 6;
    assert_eq!((reduce(trace) - expected).expand(), Atom::Zero);
}

#[test]
fn summed_slashes_in_an_axial_trace_distribute_through_the_word() {
    test_support::test_initialize();
    let vector = |label| {
        let head = SPENSO_TAG.rank_one_tensor_symbol(label);
        FunctionBuilder::new(head)
            .add_arg(Minkowski {}.new_rep(name("D")).to_symbolic([]))
            .finish()
    };
    let p = vector("larin_test::p");
    let q = vector("larin_test::q");
    let trace = |first| trace!(bis!(4); [gamma5!(), first, gamma!(slot("a")), gamma!(slot("b")), gamma!(slot("c"))]);
    let expected =
        |v: &Atom| Atom::num(4) * epsilon::epsilon([v, &slot("a"), &slot("b"), &slot("c")]);
    let actual = reduce(trace(gamma!(&p) + Atom::num(2) * gamma!(&q)));
    assert_eq!(
        actual.expand(),
        (expected(&p) + Atom::num(2) * expected(&q)).expand()
    );
}

#[test]
fn repeated_copies_of_the_same_current_expand_with_independent_dummies() {
    test_support::test_initialize();
    let dim = name("D").into();
    let d = Atom::var(name("D"));
    let norm = &d * (&d - 1) * (&d - 2) * (&d - 3);
    let pseudoscalar = Larin::pseudoscalar(dim).unwrap();
    let current = Larin::axial_current(dim)
        .unwrap()
        .reindex_interface_ports(&HashMap::from([(2, AbstractIndex::from(name("mu")))]))
        .unwrap();
    let spin = Bispinor {}.new_rep(4).to_lib();
    for (matrix, expected) in [(pseudoscalar, &norm / 6), (current, -&norm * 2 / 3)] {
        let trace = SymbolicTensor::trace(spin, &[matrix.clone(), matrix]).unwrap();
        assert_eq!(
            (reduce(trace.into_expression()) - expected).expand(),
            Atom::Zero
        );
    }
}

#[test]
fn vector_minus_axial_trace_keeps_the_sign_of_the_marked_current() {
    test_support::test_initialize();
    let current = FunctionBuilder::new(LARIN.axial)
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .add_arg(slot("mu"))
        .finish();
    let trace = |first| trace!(bis!(4); [first, gamma!(slot("nu")), gamma!(slot("rho")), gamma!(slot("sigma"))]);
    let vector = gamma!(slot("mu"));
    let expected = reduce(trace(vector.clone()))
        + Atom::num(4) * epsilon::epsilon(["mu", "nu", "rho", "sigma"].map(slot));
    assert_eq!(
        (reduce(trace(vector - current)) - expected).expand(),
        Atom::Zero
    );
}

#[test]
fn a_weighted_pseudoscalar_in_an_open_word_lowers_with_its_coefficient() {
    test_support::test_initialize();
    let current = FunctionBuilder::new(LARIN.pseudo)
        .add_arg(Atom::var(name("D")))
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .finish();
    let chain = |factor| chain!(bis!(4,name("i")),bis!(4,name("j")); [factor, gamma!(slot("mu"))]);
    let canon = |a| {
        SymbolicTensor::infer(a)
            .unwrap()
            .canonize()
            .unwrap()
            .into_expression()
    };
    let weight = Atom::var(name("v"));
    assert_eq!(
        canon(reduce(chain(&weight * &current))),
        canon(weight * reduce(chain(current)))
    );
}

/// The direct antisymmetrized trace of an axial current agrees with its
/// explicit lowering `epsilon(mu, a, b, c) Tr(a b c X) / 6` in `D` dimensions,
/// for words of three, five and seven gammas with free indices, repeated
/// internal indices, repeated momenta and the current's own index, with the
/// current first or after one or two gammas.
#[test]
fn direct_axial_current_traces_match_the_explicit_lowering() {
    test_support::test_initialize();
    let vector = |label| {
        FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(label))
            .add_arg(Minkowski {}.new_rep(name("D")).to_symbolic([]))
            .finish()
    };
    let [p, q] = ["larin_test::p", "larin_test::q"].map(vector);
    let [mu, nu, rho, sigma, kappa, lambda, tau] =
        ["mu", "nu", "rho", "sigma", "kappa", "lambda", "tau"].map(slot);
    let current = FunctionBuilder::new(LARIN.axial)
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .add_arg(&mu)
        .finish();
    let words: [Vec<&Atom>; 9] = [
        vec![&nu, &rho, &sigma],
        vec![&p, &rho, &q],
        vec![&nu, &rho, &sigma, &kappa, &lambda],
        vec![&rho, &nu, &rho, &sigma, &kappa],
        vec![&p, &nu, &p, &q, &sigma],
        vec![&mu, &nu, &rho, &sigma, &kappa],
        vec![&nu, &rho, &sigma, &kappa, &lambda, &tau, &p],
        vec![&rho, &p, &sigma, &q, &rho, &sigma, &nu],
        vec![&kappa, &p, &q, &kappa, &p, &q, &mu],
    ];
    let dummies = ["a", "b", "c"].map(slot);
    let canonical = |expression: Atom| {
        SymbolicTensor::infer(expression.expand())
            .unwrap()
            .canonize()
            .unwrap()
            .into_expression()
            .expand()
    };
    // A current after an odd or even number of gammas closes the trace
    // cyclically: Tr(B J A) = Tr(J A B).
    for word in words {
        for rotation in [0, 1, 2] {
            let (before, after) = word.split_at(rotation);
            let direct = trace!(bis!(4); before
                .iter()
                .map(|&index| gamma!(index))
                .chain(iter::once(current.clone()))
                .chain(after.iter().map(|&index| gamma!(index))));
            let lowered = epsilon::epsilon(iter::once(&mu).chain(&dummies))
                * trace!(bis!(4); dummies
                    .iter()
                    .chain(after.iter().copied())
                    .chain(before.iter().copied())
                    .map(|index| gamma!(index)))
                / 6;
            let direct = canonical(reduce(direct));
            assert_eq!(
                canonical(direct.clone() - reduce(lowered)),
                Atom::Zero,
                "Tr({before:?} J {after:?}): {direct}"
            );
        }
    }
}
