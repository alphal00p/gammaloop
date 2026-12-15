use crate::dirac::{AGS, GammaScheme, GammaSimplifySettings};
use crate::tensor::{AlgebraSettings, SymbolicTensor};
use crate::test_support;
use crate::{epsilon, gamma, gamma5};
use spenso::network::tags::SPENSO_TAG;
use spenso::{chain, p, q, slot, trace};
use symbolica::atom::{Atom, AtomCore};
use symbolica::function;

fn reduce(word: Atom, scheme: GammaScheme) -> Atom {
    SymbolicTensor::infer(word)
        .unwrap()
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default().with_scheme(scheme)),
            ..Default::default()
        })
        .unwrap()
        .into_expression()
}

#[test]
fn open_chains_anticommute_in_d_and_exchange_projectors() {
    let reps = test_support::test_initialize();
    let left = slot!(reps.bis4, i);
    let right = slot!(reps.bis4, j);
    let gamma = gamma!(slot!(reps.mink_d, a));
    let axial = chain!(left, right, gamma5!());
    let plus = function!(AGS.projp, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    let minus = function!(AGS.projm, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);

    let generic_sandwich = chain!(left, right, &gamma, gamma5!(), &gamma);
    let expected = -reps.mink_d.dim.to_symbolic() * axial;
    let mu = gamma!(slot!(reps.mink_d, mu));
    let axial_current = chain!(left, right, &mu, gamma5!());
    let current_sandwich = chain!(left, right, &gamma, &mu, gamma5!(), &gamma);
    let expected_current = (reps.mink_d.dim.to_symbolic() - Atom::num(2)) * axial_current;
    let slash = gamma!(p!(reps.mink_d.to_symbolic([])))
        + Atom::num(3) * gamma!(q!(reps.mink_d.to_symbolic([])));
    for scheme in [GammaScheme::Ndr, GammaScheme::Kks] {
        assert_eq!(reduce(generic_sandwich.clone(), scheme), expected);
        assert_eq!(
            (reduce(current_sandwich.clone(), scheme) - &expected_current).expand(),
            Atom::Zero
        );
        assert_eq!(
            reduce(chain!(left, right, &plus, &gamma), scheme),
            chain!(left, right, &gamma, &minus)
        );
        assert_eq!(
            reduce(chain!(left, right, gamma5!(), &minus), scheme),
            -chain!(left, right, &minus)
        );
        assert_eq!(
            reduce(chain!(left, right, &plus, &slash, &plus), scheme),
            Atom::Zero
        );
    }
}

#[test]
fn traces_reduce_pairs_and_odd_vector_parity_but_preserve_ambiguous_axials() {
    let reps = test_support::test_initialize();
    let spin = reps.bis4.to_symbolic([]);
    let a = gamma!(slot!(reps.mink_d, a));
    let b = gamma!(slot!(reps.mink_d, b));
    let c = gamma!(slot!(reps.mink_d, c));
    let e = gamma!(slot!(reps.mink_d, e));
    let even = trace!(&spin, gamma5!(), &a, gamma5!(), &a);
    let odd = trace!(&spin, &a, gamma5!(), &b, &c);
    let ambiguous = trace!(&spin, &a, gamma5!(), &b, &c, &e);
    let plus = function!(AGS.projp, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    for scheme in [GammaScheme::Ndr, GammaScheme::Kks] {
        assert_eq!(
            reduce(even.clone(), scheme),
            -Atom::num(4) * reps.mink_d.dim.to_symbolic()
        );
        assert_eq!(reduce(odd.clone(), scheme), Atom::Zero);
        assert_eq!(reduce(ambiguous.clone(), scheme), ambiguous);
    }
    assert_eq!(
        reduce(trace!(&spin, &plus, &a, &plus, &a), GammaScheme::Ndr),
        Atom::Zero
    );
}

#[test]
fn odd_cyclic_words_distinguish_pair_reduction_from_reading_point_evaluation() {
    let reps = test_support::test_initialize();
    let spin = reps.bis4.to_symbolic([]);
    let a = gamma!(slot!(reps.mink_d, a));
    let b = gamma!(slot!(reps.mink_d, b));
    let c = gamma!(slot!(reps.mink_d, c));
    let e = gamma!(slot!(reps.mink_d, e));
    let three = trace!(&spin, gamma5!(), gamma5!(), gamma5!(), &a, &b, &c, &e);
    let one = trace!(&spin, gamma5!(), &a, &b, &c, &e);
    let weight = reps.mink_d.dim.to_symbolic();
    let plus = function!(AGS.projp, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    let minus = function!(AGS.projm, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    let mixed_projectors = trace!(&spin, &plus, &a, &b, &minus, &a, &b);
    assert_eq!(
        reduce(&weight * &mixed_projectors, GammaScheme::Kks),
        &weight * mixed_projectors
    );
    assert_eq!(
        reduce(trace!(&spin, &plus, &a, &b, &minus, &c), GammaScheme::Kks),
        Atom::Zero
    );
    let single_projector = trace!(&spin, &plus, &a, &b, &c, &e);
    let ordinary = reduce(trace!(&spin, &a, &b, &c, &e), GammaScheme::Kks);
    assert_eq!(
        (Atom::num(2) * reduce(single_projector, GammaScheme::Kks) - ordinary - &one).expand(),
        Atom::Zero
    );
    assert_eq!(reduce(&weight * &three, GammaScheme::Ndr), &weight * one);
    assert_eq!(reduce(&weight * &three, GammaScheme::Kks), weight * three);
}

#[test]
fn visibly_four_dimensional_axial_traces_keep_the_epsilon_convention() {
    let reps = test_support::test_initialize();
    let a = slot!(reps.mink4, a);
    let b = slot!(reps.mink4, b);
    let c = slot!(reps.mink4, c);
    let e = slot!(reps.mink4, e);
    let axial = trace!(
        reps.bis4.to_symbolic([]),
        gamma5!(),
        gamma!(a),
        gamma!(b),
        gamma!(c),
        gamma!(e)
    );
    let expected = Atom::num(4) * epsilon!(a, b, c, e);
    for scheme in [GammaScheme::Ndr, GammaScheme::Kks] {
        assert_eq!(reduce(axial.clone(), scheme), expected);
    }
}
