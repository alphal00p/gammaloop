use super::*;
use crate::dirac::AGS;
use crate::epsilon;
use crate::tensor::{AlgebraSettings, SymbolicTensor};
use crate::test_support;
use crate::{bis, gamma, gamma0, gamma5};
use spenso::structure::representation::Representation;
use symbolica::atom::AtomCore;
use symbolica::symbol;

fn evaluate(word: &[Atom], point: usize) -> Atom {
    KksTrace::evaluate(bis!(4).as_view(), word, point).unwrap()
}

#[test]
fn kks_reading_point_changes_a_contracted_axial_loop_by_an_evanescent_term() {
    test_support::test_initialize();
    let d = symbol!("kks_tests::d");
    let slot = Minkowski {}
        .new_rep(d)
        .to_symbolic([Atom::var(symbol!("kks_tests::a"))]);
    let gamma = gamma!(&slot);
    let mut word = vec![gamma5!(), gamma.clone(), gamma];
    for axis in 0..4 {
        word.push(gamma!(PhysicalAxes::basis(Atom::num(4).as_view(), axis)));
    }
    // Appendix A, eq. (18). ε(e0,e1,e2,e3)=+i in Idenso units.
    let first = evaluate(&word, 0);
    let second = evaluate(&word, 2);
    assert_eq!(
        (&first - Atom::num(4) * Atom::var(d) * Atom::i()).expand(),
        Atom::Zero
    );
    assert_eq!(
        (&second - Atom::num(4) * (Atom::num(8) - Atom::var(d)) * Atom::i()).expand(),
        Atom::Zero
    );
}

#[test]
fn kks_physical_trace_agrees_with_idenso_epsilon_at_every_reading() {
    test_support::test_initialize();
    let slots = ["a", "b", "c", "d"].map(|label| {
        Minkowski {}
            .new_rep(4)
            .to_symbolic([Atom::var(symbol!(&format!("kks_tests::{label}")))])
    });
    let [a, b, c, d] = &slots;
    let expected = Atom::num(4) * epsilon::epsilon4(a, b, c, d);
    let mut word = slots.iter().map(|slot| gamma!(slot)).collect::<Vec<_>>();
    word.push(gamma5!());
    for reading in 0..word.len() {
        assert_eq!(evaluate(&word, reading), expected);
    }
}

#[test]
fn kks_four_dimensional_gamma_zero_evaluates_with_fixed_or_free_spatial_arguments() {
    test_support::test_initialize();
    let four = Atom::num(4);
    let basis = |i| gamma!(PhysicalAxes::basis(four.as_view(), i));
    let slots = ["x", "y", "z"].map(|label| {
        Minkowski {}
            .new_rep(4)
            .to_symbolic([Atom::var(symbol!(&format!("kks_time::{label}")))])
    });
    let mut word = [gamma5!(), gamma0!(), basis(1), basis(2), basis(3)];
    assert_eq!(evaluate(&word, 0), 4 * Atom::i());
    word[1] = basis(0);
    assert_eq!(evaluate(&word, 0), 4 * Atom::i());
    for (gamma, slot) in word[2..].iter_mut().zip(&slots) {
        *gamma = gamma!(slot);
    }
    let with_basis = evaluate(&word, 0);
    word[1] = gamma0!();
    let with_gamma_zero = evaluate(&word, 0);
    assert!(!with_gamma_zero.is_zero());
    assert!(!with_gamma_zero.contains_symbol(SPENSO_TAG.trace));
    assert_eq!(with_gamma_zero, with_basis);
}

#[test]
fn kks_even_pairs_and_projectors_keep_their_open_order_before_closure() {
    test_support::test_initialize();
    let d = symbol!("kks_tests::d");
    let argument = Minkowski {}
        .new_rep(d)
        .to_symbolic([Atom::var(symbol!("kks_tests::a"))]);
    let gamma = gamma!(&argument);
    let word = [gamma5!(), gamma.clone(), gamma5!(), gamma.clone()];
    for point in 0..word.len() {
        assert_eq!(evaluate(&word, point), Atom::num(-4) * Atom::var(d));
    }
    let projector = simplify::endpoint_factor(AGS.projp);
    assert_eq!(
        evaluate(&[projector.clone(), gamma.clone(), projector, gamma], 0),
        Atom::Zero
    );
    assert_eq!(evaluate(&[], 0), Atom::num(4));
    assert!(matches!(
        KksTrace::evaluate(bis!(4).as_view(), &word, 4),
        Err(KksTraceError::ReadingPoint { .. })
    ));
    assert!(matches!(
        KksTrace::evaluate(bis!(4).as_view(), &[Atom::one()], 0),
        Err(KksTraceError::Matrix(0))
    ));
}

#[test]
fn kks_four_form_has_only_four_physical_axes_in_a_symbolic_dimension() {
    test_support::test_initialize();
    let rep = Minkowski {}.new_rep(symbol!("kks_tests::Dphysical"));
    let slots = ["mu", "nu", "rho", "sigma"]
        .map(|label| rep.to_symbolic([Atom::var(symbol!(&format!("kks_tests::{label}")))]));
    let mut word = slots.iter().map(|index| gamma!(index)).collect::<Vec<_>>();
    word.push(gamma5!());
    let expression = evaluate(&word, 0);
    let contracted = SymbolicTensor::infer(expression.pow(2).expand())
        .unwrap()
        .simplify_algebra(&AlgebraSettings::default())
        .unwrap();
    assert_eq!(contracted.into_expression().expand(), Atom::num(384));
}

#[test]
fn kks_rejects_invalid_fixed_basis_and_multislot_slashes() {
    test_support::test_initialize();
    let four = Atom::num(4);
    let invalid_basis = gamma!(PhysicalAxes::basis(four.as_view(), 4));
    let compact = Minkowski {}.to_symbolic([&four]);
    let two_ports = gamma!(
        FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol("kks_tests::malformed"))
            .add_arg(&compact)
            .add_arg(&compact)
            .finish()
    );
    for invalid in [invalid_basis, two_ports] {
        assert!(matches!(
            KksTrace::evaluate(bis!(4).as_view(), &[invalid], 0),
            Err(KksTraceError::Matrix(0))
        ));
    }
}

#[test]
fn kks_accepts_a_physical_slice_inside_its_own_space() {
    let r = test_support::SlicedReps::new();
    let slots = |space: Representation<Minkowski>| -> [Atom; 4] {
        array::from_fn(|i| {
            space.to_symbolic([Atom::var(symbol!(&format!("kks_tests::sliced{i}")))])
        })
    };
    let [a, b, c, d] = &slots(r.physical);
    let mut word = [a, b, c, d].map(|slot| gamma!(slot)).to_vec();
    word.push(gamma5!());
    for reading in 0..word.len() {
        assert_eq!(
            evaluate(&word, reading),
            Atom::num(4) * epsilon::epsilon4(a, b, c, d)
        );
    }
    let [mu, ..] = &slots(r.full);
    // A full index between two physical ones contracts to (2-d) g(a,b).
    let d = Atom::var(test_support::TS.d);
    let word = [a, mu, b, mu].map(|slot| gamma!(slot));
    let expected: Atom = Atom::num(4) * (Atom::num(2) - d) * ETS.metric(a, b);
    assert_eq!((evaluate(&word, 0) - expected).expand(), Atom::Zero);

    let other = Minkowski {}.new_rep(symbol!("kks_tests::unrelated"));
    let spacelike = [r.physical, r.extra4];
    for spaces in [
        [r.physical, other],
        spacelike,
        [r.physical, Minkowski {}.new_rep(4)],
    ] {
        let word = spaces.map(|space| gamma!(&slots(space)[0]));
        assert!(matches!(
            KksTrace::evaluate(bis!(4).as_view(), &word, 0),
            Err(KksTraceError::Dimension)
        ));
    }
}

#[test]
fn ordered_trace_simplifies_through_algebra_preserving_reading_point() {
    use crate::dirac::{GammaScheme, GammaSimplifySettings};
    use crate::representations::Bispinor;
    use crate::tensor::{AlgebraSettings, SymbolicTensor};
    use spenso::shadowing;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
    use spenso::structure::representation::LibraryRep;

    test_support::test_initialize();
    let d = test_support::TS.d;
    let mink_d = Minkowski {}.new_rep(d);
    let bis_rep = LibraryRep::from(Bispinor {}).new_rep(4);
    let mink_lib = LibraryRep::from(Minkowski {}).new_rep(d);

    let gamma_tensor = |label: &str| {
        let sym = symbol!(&format!("kks_ordered_tests::{label}"));
        let aind = AbstractIndex::Symbol(sym.into());
        let slot = mink_d.to_symbolic([Atom::var(sym)]);
        let atom = gamma!(bis_rep.to_symbolic([]), bis_rep.to_symbolic([]), &slot);
        SymbolicTensor::new(
            atom,
            PartialStructure::from_logical_slots([
                bis_rep.slot(PartialIndex::open(0)),
                bis_rep.slot(PartialIndex::open(1)),
                mink_lib.slot(PartialIndex::Explicit(aind)),
            ]),
        )
        .unwrap()
    };
    let g5 = SymbolicTensor::new(
        gamma5!(bis_rep.to_symbolic([]), bis_rep.to_symbolic([])),
        PartialStructure::from_logical_slots([
            bis_rep.slot(PartialIndex::open(0)),
            bis_rep.slot(PartialIndex::open(1)),
        ]),
    )
    .unwrap();

    let axial_factors = [
        g5.clone(),
        gamma_tensor("p"),
        gamma_tensor("q"),
        gamma_tensor("r"),
        gamma_tensor("s"),
    ];
    let word_factors = [
        g5.clone(),
        gamma_tensor("a"),
        gamma_tensor("a"),
        gamma_tensor("p"),
        gamma_tensor("q"),
        gamma_tensor("r"),
        gamma_tensor("s"),
    ];

    let kks_settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Kks)),
        color: None,
        ..Default::default()
    };

    let ordered_axial = SymbolicTensor::trace_ordered(bis_rep, &axial_factors, 0).unwrap();
    assert!(matches!(
        ordered_axial.expression().as_view(),
        AtomView::Fun(fun) if shadowing::is_ordered_trace(fun)
    ));
    let reference = ordered_axial
        .simplify_algebra(&kks_settings)
        .unwrap()
        .expression()
        .expand();
    assert!(!reference.is_zero());

    let at_zero = SymbolicTensor::trace_ordered(bis_rep, &word_factors, 0).unwrap();
    let at_two = SymbolicTensor::trace_ordered(bis_rep, &word_factors, 2).unwrap();
    assert_ne!(at_zero.expression(), at_two.expression());

    // Canonicalizing dummy indices must preserve the ordered trace and keep reading points distinct.
    let canon_zero = at_zero.canonize().unwrap();
    let canon_two = at_two.canonize().unwrap();
    assert!(matches!(
        canon_zero.expression().as_view(),
        AtomView::Fun(fun) if shadowing::is_ordered_trace(fun)
    ));
    assert_ne!(canon_zero.expression(), canon_two.expression());
    assert_eq!(canon_zero.canonize().unwrap(), canon_zero);
    let word_factors_b = [
        g5.clone(),
        gamma_tensor("b"),
        gamma_tensor("b"),
        gamma_tensor("p"),
        gamma_tensor("q"),
        gamma_tensor("r"),
        gamma_tensor("s"),
    ];
    let at_zero_b = SymbolicTensor::trace_ordered(bis_rep, &word_factors_b, 0).unwrap();
    assert_eq!(at_zero_b.canonize().unwrap(), canon_zero);

    // Building an open matrix chain and closing with trace_unique_ordered matches trace_ordered.
    let line = word_factors
        .iter()
        .skip(1)
        .try_fold(word_factors[0].clone(), |acc, factor| acc.multiply(factor))
        .unwrap();
    assert_eq!(line.trace_unique_ordered(2).unwrap(), at_two);

    let val_zero = at_zero
        .simplify_algebra(&kks_settings)
        .unwrap()
        .expression()
        .expand();
    let val_canon_zero = canon_zero
        .simplify_algebra(&kks_settings)
        .unwrap()
        .expression()
        .expand();
    let val_two = at_two
        .simplify_algebra(&kks_settings)
        .unwrap()
        .expression()
        .expand();
    assert_eq!((&val_zero - Atom::var(d) * &reference).expand(), Atom::Zero);
    assert_eq!((&val_canon_zero - &val_zero).expand(), Atom::Zero);
    assert_eq!(
        (&val_two - (Atom::num(8) - Atom::var(d)) * &reference).expand(),
        Atom::Zero
    );

    // Composing two ordered traces into a single symbolic average evaluates both cuts.
    let average = (at_zero.try_add(&at_two).unwrap())
        .simplify_algebra(&kks_settings)
        .unwrap()
        .expression()
        .expand();
    assert_eq!((average - Atom::num(8) * &reference).expand(), Atom::Zero);

    // Out-of-bounds reading point is rejected.
    assert!(SymbolicTensor::trace_ordered(bis_rep, &word_factors, word_factors.len()).is_err());
}
