//! Dirac algebra on slices of the Lorentz space.

use super::*;
use crate::bis;
use crate::epsilon;
use crate::gamma0;
use crate::tensor::AlgebraSettings;
use crate::test_support::SlicedReps;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::dimension::DIMENSION_SYMBOLS;
use spenso::structure::representation::Representation;
use std::array;
use symbolica::symbol;

fn slots<const N: usize>(space: Representation<Minkowski>) -> [Atom; N] {
    array::from_fn(|i| space.to_symbolic([Atom::var(symbol!(&format!("sliced_trace::i{i}")))]))
}

fn reduce_with(expression: &Atom, gamma: GammaSimplifySettings) -> Atom {
    SymbolicTensor::infer(expression.clone())
        .unwrap()
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(gamma),
            epsilon: true,
            ..Default::default()
        })
        .unwrap()
        .into_expression()
        .expand()
}

fn reduce(expression: &Atom) -> Atom {
    reduce_with(expression, GammaSimplifySettings::default())
}

fn trace_of<'a>(arguments: impl IntoIterator<Item = &'a Atom>) -> Atom {
    trace!(bis!(4); arguments.into_iter().map(|argument| gamma!(argument)))
}

/// Rewrite every `mink(4)` port as a port of `space`.
fn relabelled(expression: &Atom, space: Representation<Minkowski>) -> Atom {
    expression
        .replace(function!(*MINKOWSKI_SYMBOL, 4, W_.x___).to_pattern())
        .with(function!(*MINKOWSKI_SYMBOL, space.dim.to_symbolic(), W_.x___).to_pattern())
}

#[test]
fn traces_count_the_coordinates_of_a_slice() {
    let r = SlicedReps::new();
    for (space, size) in [
        (r.physical, Atom::num(4)),
        (r.extra, r.dh.clone()),
        (r.extra4, Atom::num(4)),
    ] {
        let [a, b, c, d] = &slots(space);
        assert_eq!(reduce(&trace_of([a, b])), 4 * g!(a, b));
        for (word, expected) in [
            (trace_of([a, a]), 4 * &size),
            (trace_of([a, b, b, a]), 4 * size.pow(2)),
            (
                trace_of([a, b, a, b]),
                Atom::num(4) * &size * (Atom::num(2) - &size),
            ),
            (trace_of([a, b, c, a, b, c]), {
                let d = &size;
                let four = Atom::num(4);
                // gamma_a (gamma_b gamma_c) gamma^a = 4 g_bc + (d-4) gamma_b gamma_c
                &four * (&four * d + (d - &four) * d * (Atom::num(2) - d))
            }),
        ] {
            let result = reduce(&word);
            assert_eq!(result, expected.expand(), "{word}");
            assert!(!result.contains_symbol(DIMENSION_SYMBOLS.slice));
        }
        assert_eq!(
            reduce(&trace_of([a, b, a, c])),
            (Atom::num(4) * (Atom::num(2) - &size) * g!(b, c)).expand()
        );
        assert_eq!(
            reduce(&trace_of([a, b, c, d])),
            (Atom::num(4) * (g!(a, b) * g!(c, d) - g!(a, c) * g!(b, d) + g!(a, d) * g!(b, c)))
                .expand()
        );
    }
}

#[test]
fn the_physical_slice_has_the_algebra_of_four_dimensions() {
    let r = SlicedReps::new();
    let four = test_initialize().mink4;
    let words = |space: Representation<Minkowski>| {
        let [a, b, c, d, e, f] = &slots(space);
        let [p, q, ..] = &momenta(&space.to_symbolic([]));
        let g5 = gamma5!();
        let spin = [bis!(4, 71), bis!(4, 72)];
        let chain = |factors: Vec<Atom>| chain!(spin[0].clone(), spin[1].clone(); factors);
        vec![
            trace!(bis!(4); [g5.clone(), gamma!(a), gamma!(b), gamma!(c), gamma!(d)]),
            trace!(bis!(4); [g5.clone(), gamma!(a), gamma!(p), gamma!(b), gamma!(q), gamma!(c), gamma!(d)]),
            trace!(bis!(4); [gamma!(a), g5.clone(), gamma!(b), g5.clone()]),
            trace!(bis!(4); [endpoint_factor(AGS.projp), gamma!(a), gamma!(p), gamma!(b), gamma!(q)]),
            trace!(bis!(4); [gamma0!(), gamma!(a), gamma0!(), gamma!(b)]),
            trace_of([a, b, c, d, e, a, f, b, c, d, e, f]),
            chain(vec![g5.clone(), gamma!(a), gamma!(b)]),
            chain(vec![gamma!(a), gamma!(b), gamma!(p), gamma!(c), gamma!(a)]),
            chain(vec![gamma!(a), gamma!(b), gamma!(p), gamma!(a)]),
            chain(vec![gamma!(a), gamma0!(), gamma!(a)]),
        ]
    };
    for (word, sliced) in words(four).iter().zip(words(r.physical)) {
        let expected = reduce(word);
        assert_ne!(&expected, word);
        let result = reduce(&sliced);
        assert_eq!(result, relabelled(&expected, r.physical).expand(), "{word}");
        // The dimension appears only inside representations.
        let sizes = result
            .replace(function!(*MINKOWSKI_SYMBOL, W_.x___).to_pattern())
            .with(Atom::one().to_pattern());
        assert!(!sizes.contains_symbol(DIMENSION_SYMBOLS.slice), "{result}");
    }
    let [a, b, c, d] = &slots(r.physical);
    assert_eq!(
        reduce(&trace!(bis!(4); [gamma5!(), gamma!(a), gamma!(b), gamma!(c), gamma!(d)])),
        4 * epsilon::epsilon4(a, b, c, d)
    );
}

#[test]
fn three_gamma_expansion_sums_over_the_space_of_its_gammas() {
    let r = SlicedReps::new();
    let [a, b, c, _] = &slots(r.physical);
    let word = chain!(bis!(4, 71), bis!(4, 72); [gamma!(a), gamma!(b), gamma!(c)]);
    let AtomView::Fun(chain) = word.as_view() else {
        unreachable!()
    };
    let arguments = chain.iter().collect::<Vec<_>>();
    let factors = arguments[2..]
        .iter()
        .map(|factor| DiracFactor::parse(*factor))
        .collect::<Vec<_>>();
    let settings = GammaSimplifySettings::default();
    let expansion = DiracSimplifier {
        settings: &settings,
        epsilon_convention: EpsilonConvention::default(),
        output: trace_kernel::TraceOutput::Expanded,
        chain_schedule: ChainSchedule::Stepwise,
    }
    .four_dim_three_gamma_epsilon_expansion(
        DiracWord::Chain(arguments[0], arguments[1]),
        &factors,
        &ParseState::default(),
    )
    .expect("a physical triple expands");
    let interface = |value: &Atom| {
        SymbolicTensor::<PartialStructure>::infer(value.clone())
            .unwrap()
            .structure
            .logical_slots()
            .len()
    };
    assert_eq!(interface(&expansion), interface(&word));
    expansion.visitor(&mut |node| {
        if let Some(dimension) = minkowski_dimension(node) {
            assert_eq!(dimension, r.physical.dim.to_symbolic().as_view());
        }
        true
    });
}

#[test]
fn special_matrices_do_not_act_physically_on_spacelike_slices() {
    let r = SlicedReps::new();
    let [a, b, c, d] = &slots(r.extra4);
    // In four dimensions each of these has a shorter form that assumes
    // gamma5 or gamma0 is built from the gammas of the same space.
    for word in [
        trace!(bis!(4); [gamma5!(), gamma!(a), gamma!(b), gamma!(c), gamma!(d)]),
        chain!(bis!(4, 71), bis!(4, 72); [gamma5!(), gamma!(a)]),
        chain!(bis!(4, 71), bis!(4, 72); [gamma!(a), gamma0!(), gamma!(a)]),
    ] {
        assert_eq!(reduce(&word), word);
    }
    // Its first coordinate is not the time direction.
    let basis = |space: Representation<Minkowski>| {
        let component = function!(AIND_SYMBOLS.cind, 0);
        gamma!(function!(ETS.delta, component, space.to_symbolic([])))
    };
    let component = |word: &Atom| {
        let AtomView::Fun(gamma) = word.as_view() else {
            unreachable!()
        };
        DiracFactor::fixed_minkowski_basis_component(gamma.get(2))
    };
    assert_eq!(component(&basis(r.physical)), Some(0));
    assert_eq!(component(&basis(r.full.slice(1, 3).unwrap())), Some(1));
    assert_eq!(component(&basis(r.extra4)), None);
}

#[test]
fn chisholm_contraction_needs_its_interior_in_the_contracted_space() {
    let r = SlicedReps::new();
    let [a, b, ..] = &slots::<4>(r.physical);
    let four = test_initialize().mink4.to_symbolic([]);
    let [p, ..] = &momenta(&four);
    let [first, second] = [bis!(4, 71), bis!(4, 72)];
    let word = chain!(&first, &second; [gamma!(a), gamma!(p), gamma!(a)]);
    assert_eq!(reduce(&word), word);
    let word = chain!(&first, &second; [gamma!(a), gamma!(b), gamma!(a)]);
    assert_eq!(reduce(&word), -2 * chain!(&first, &second; [gamma!(b)]));
}

#[test]
fn a_sliced_spin_space_contributes_its_size_to_the_trace_unit() {
    test_initialize();
    let spin = Bispinor {}.new_rep(8).slice(0, 4).unwrap().to_symbolic([]);
    assert_eq!(
        DiracSimplifier::simplify_trace_terminal(trace!(&spin).as_view()),
        Some(Atom::num(4))
    );
}
