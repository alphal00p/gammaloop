mod powers;

use super::*;
use crate::dirac::{GammaScheme, GammaSimplifySettings};
use crate::epsilon;
use crate::representations::{Bispinor, ColorFundamental};
use crate::tensor::AlgebraSettings;
use crate::tensor::composition::MatrixChannel;
use crate::test_support;
use crate::test_support::SlicedReps;
use crate::{bis, gamma, gamma0, gamma5};
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing::{FactorProjector, ORDERED};
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::partial::PartialStructureExt;
use spenso::structure::representation::{LibraryRep, Representation};
use spenso::structure::slot::IsAbstractSlot;
use spenso::{chain, trace, vector_symbol};
use std::collections::HashMap;
use symbolica::atom::{AtomCore, FunctionBuilder, Symbol};
use symbolica::{function, symbol};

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

#[test]
fn insertions_need_a_space_with_the_physical_coordinates() {
    let r = SlicedReps::new();
    let slots = |space: Representation<Minkowski>| {
        ["a", "b", "c", "e"].map(|label| space.to_symbolic([Atom::var(name(label))]))
    };
    let word = |slots: &[Atom; 4]| trace!(bis!(4); [gamma5!()].into_iter().chain(slots.iter().map(|s| gamma!(s))));
    let physical = slots(r.physical);
    assert_eq!(
        reduce(word(&physical)).expand(),
        Atom::num(4) * epsilon::epsilon(physical.iter())
    );
    let spacelike = word(&slots(r.extra4));
    assert_eq!(reduce(spacelike.clone()), spacelike);
}

/// `gamma0` belongs to the physical four-space of the other matrices.
#[test]
fn gamma0_takes_the_physical_space_of_its_word() {
    let r = SlicedReps::new();
    let slots = |space: Representation<Minkowski>| {
        ["a", "b", "c"].map(|label| space.to_symbolic([Atom::var(name(label))]))
    };
    let word = |slots: &[Atom]| trace!(bis!(4); [gamma5!(), gamma0!()].into_iter().chain(slots.iter().map(|s| gamma!(s))));
    let native = test_support::test_initialize().mink4;
    let reduced = |space: Representation<Minkowski>| reduce(word(&slots(space))).expand();
    let expected = |space: Representation<Minkowski>| {
        let time = function!(
            ETS.delta,
            function!(AIND_SYMBOLS.cind, 0),
            space.to_symbolic([])
        );
        Atom::num(4) * epsilon::epsilon([time].iter().chain(&slots(space)))
    };
    for space in [native, r.physical] {
        assert_eq!(reduced(space), expected(space));
    }
    // A four-space without the time direction, a larger space, and a word that
    // mixes two physical spaces have no common insertion.
    for space in [r.extra4, r.full] {
        let word = word(&slots(space));
        assert_eq!(reduce(word.clone()), word);
    }
    let [a, b, ..] = slots(r.physical);
    let [.., c] = slots(native);
    let mixed = word(&[a, b, c]);
    assert_eq!(reduce(mixed.clone()), mixed);
}

fn larin_settings(epsilon: bool) -> AlgebraSettings {
    AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
        epsilon,
        ..Default::default()
    }
}

/// Composition writes each insertion's spinor ports as chain placeholders.
/// Lowering one insertion rebuilds the word around its untouched partner,
/// whose boundary must survive from the composed tensor itself.
#[test]
fn composed_insertions_keep_their_boundaries_through_partial_lowering() {
    test_support::test_initialize();
    let dim = name("D").into();
    let d = Atom::var(name("D"));
    let norm = &d * (&d - 1) * (&d - 2) * (&d - 3);
    let spin = Bispinor {}.new_rep(4).to_lib();
    let pseudoscalar = Larin::pseudoscalar(dim).unwrap();
    let current = Larin::axial_current(dim)
        .unwrap()
        .reindex_interface_ports(&HashMap::from([(2, AbstractIndex::from(name("mu")))]))
        .unwrap();
    let gamma = |label: &str| {
        SymbolicTensor::from_signature(&dirac::gamma_matrix_structure(AGS.gamma, dim))
            .unwrap()
            .reindex_interface_ports(&HashMap::from([(2, AbstractIndex::from(name(label)))]))
            .unwrap()
    };
    let cases = [
        (vec![pseudoscalar.clone(), pseudoscalar.clone()], &norm / 6),
        (vec![current.clone(), current], -&norm * 2 / 3),
        (
            vec![pseudoscalar.clone(), gamma("a"), pseudoscalar, gamma("a")],
            (&d - 8) * &norm / 6,
        ),
    ];
    for (factors, expected) in cases {
        let trace = SymbolicTensor::trace(spin, &factors).unwrap();
        let reduced = trace.simplify_algebra(&larin_settings(true)).unwrap();
        assert_eq!((reduced.into_expression() - expected).expand(), Atom::Zero);
    }
}

/// tr(γ5 γμ γ5 γν) = gμν (d - 8)(d - 1)(d - 2)(d - 3) / 6. Without epsilon
/// contraction the two four-forms stay whole tensors rather than becoming
/// Lorentz matrices, and contracting them afterwards gives the same value.
#[test]
fn free_index_axial_trace_agrees_with_and_without_epsilon_contraction() {
    test_support::test_initialize();
    let trace = trace!(bis!(4); [gamma5!(), gamma!(slot("mu")), gamma5!(), gamma!(slot("nu"))]);
    let source = SymbolicTensor::infer(trace).unwrap();
    let d = Atom::var(name("D"));
    let expected =
        function!(ETS.metric, slot("mu"), slot("nu")) * (&d - 8) * (&d - 1) * (&d - 2) * (&d - 3)
            / 6;
    let contracted = source.simplify_algebra(&larin_settings(true)).unwrap();
    assert_eq!((contracted.expression() - &expected).expand(), Atom::Zero);
    let open = source.simplify_algebra(&larin_settings(false)).unwrap();
    assert!(open.expression().contains_symbol(*epsilon::EPSILON_SYMBOL));
    assert!(!open.expression().contains_symbol(SPENSO_TAG.trace));
    let closed = open.simplify_algebra(&larin_settings(true)).unwrap();
    assert_eq!((closed.into_expression() - expected).expand(), Atom::Zero);
}

/// The normalisation `D (D - 1) (D - 2) (D - 3)` of Larin traces.
fn larin_norm() -> Atom {
    let d = Atom::var(name("D"));
    &d * (&d - 1) * (&d - 2) * (&d - 3)
}

/// Close the two unresolved Lorentz spectators of `value` into one contraction.
fn close_lorentz_spectators(
    value: &SymbolicTensor<PartialStructure>,
) -> SymbolicTensor<PartialStructure> {
    let lorentz = Minkowski {}.new_rep(name("D")).to_lib();
    let positions = value
        .structure()
        .logical_slots()
        .into_iter()
        .enumerate()
        .filter(|(_, slot)| slot.rep() == lorentz)
        .map(|(position, _)| position)
        .collect::<Vec<_>>();
    let [input, output] = positions[..] else {
        panic!("two Lorentz spectators: {positions:?}");
    };
    value.trace_ports(MatrixChannel { input, output }).unwrap()
}

/// A projected group of a composed Larin word keeps the raw ports that
/// composition took from its leaves, so lowering one insertion still finds
/// the boundary of its untouched partner.
#[test]
fn projected_insertions_keep_their_boundaries_through_partial_lowering() {
    test_support::test_initialize();
    let dim = name("D").into();
    let pseudoscalar = Larin::pseudoscalar(dim).unwrap();
    let current = Larin::axial_current(dim)
        .unwrap()
        .reindex_interface_ports(&HashMap::from([(2, AbstractIndex::from(name("mu")))]))
        .unwrap();
    let cases = [
        (vec![pseudoscalar.clone(), pseudoscalar], larin_norm() / 6),
        (vec![current.clone(), current], -larin_norm() * 2 / 3),
    ];
    for (factors, expected) in cases {
        let (group, channel) =
            SymbolicTensor::project_factors(&factors, FactorProjector::Symmetric).unwrap();
        let trace = group
            .trace_ports(channel)
            .unwrap()
            .expand_projectors()
            .unwrap();
        let reduced = trace.simplify_algebra(&larin_settings(true)).unwrap();
        assert_eq!((reduced.into_expression() - expected).expand(), Atom::Zero);
    }
}

/// Closing the unresolved Lorentz spectators of composed axial currents
/// rewrites their leaves in place. The closed word, as a trace or as an open
/// chain traced afterwards, still lowers to `tr(J^x J_x)`.
#[test]
fn closed_axial_spectators_lower_like_named_currents() {
    test_support::test_initialize();
    let spin = Bispinor {}.new_rep(4).to_lib();
    let current = Larin::axial_current(name("D").into()).unwrap();
    let channel = current.matrix_channel().unwrap();
    let chain = current.compose(&current, channel, channel).unwrap();
    let chain = close_lorentz_spectators(&chain).trace_unique().unwrap();
    let trace = SymbolicTensor::trace(spin, &[current.clone(), current]).unwrap();
    let trace = close_lorentz_spectators(&trace);
    let expected = -larin_norm() * 2 / 3;
    for closed in [chain, trace] {
        let reduced = closed.simplify_algebra(&larin_settings(true)).unwrap();
        assert_eq!((reduced.into_expression() - &expected).expand(), Atom::Zero);
    }
}

/// Concrete dimensions smaller than four cannot continue the physical
/// four-dimensional Levi-Civita tensor and are declined by Larin lowering.
#[test]
fn concrete_dimensions_below_four_are_declined() {
    test_support::test_initialize();
    for size in [2usize, 3] {
        let low_rep = Minkowski {}.new_rep(size);
        let a = low_rep.to_symbolic([Atom::var(name("a"))]);
        let b = low_rep.to_symbolic([Atom::var(name("b"))]);
        let word = trace!(bis!(4), gamma5!(), gamma!(&a), gamma!(&b));
        assert_eq!(reduce(word.clone()), word);

        let leaf = indexed(Larin::pseudoscalar(size.into()).unwrap(), &["i", "j"]);
        let reduced_leaf = reduce(leaf);
        assert!(reduced_leaf.contains_symbol(Larin::matrix_heads()[1]));
        assert!(!reduced_leaf.contains_symbol(*epsilon::EPSILON_SYMBOL));
    }
}

/// Spectator gamma sums remain factored during Larin lowering instead of
/// multiplying out into 2^k traces.
#[test]
fn spectator_sums_stay_factored_during_lowering() {
    let reps = test_support::test_initialize();
    let p_vec = vector_symbol!("larin_spectator_sum::p");
    let q_vec = vector_symbol!("larin_spectator_sum::q");
    let p_slash = gamma!(function!(p_vec, reps.mink_d.to_symbolic([])));
    let q_slash = gamma!(function!(q_vec, reps.mink_d.to_symbolic([])));
    let sum_slot = &p_slash + &q_slash;
    let trace = trace!(
        bis!(4),
        gamma5!(),
        &sum_slot,
        &sum_slot,
        &sum_slot,
        &sum_slot
    );
    let one_step = SymbolicTensor::infer(trace)
        .unwrap()
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
            max_passes: Some(1),
            ..Default::default()
        })
        .unwrap()
        .into_expression();
    // Single lowered trace (not an Add of 2^4 = 16 expanded traces).
    assert!(
        !matches!(one_step.as_view(), AtomView::Add(_)),
        "expected a single lowered trace, got {one_step}"
    );
}

/// Ordered traces keep their non-cyclic container when partially lowered under Larin.
#[test]
fn ordered_trace_stays_ordered_during_partial_larin_lowering() {
    test_support::test_initialize();
    let dim: Dimension = name("D").into();
    let spin = Bispinor {}.new_rep(4).to_lib();
    let pseudo = Larin::pseudoscalar(dim).unwrap();
    let ordered = SymbolicTensor::trace_ordered(spin, &[pseudo.clone(), pseudo], 0).unwrap();
    let partial = ordered
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
            max_passes: Some(1),
            ..Default::default()
        })
        .unwrap();
    assert!(
        partial.expression().contains_symbol(*ORDERED),
        "expected ordered trace after partial Larin lowering, got {}",
        partial.expression()
    );
}

/// Raw Larin markers validate their arity, continuation dimension, and port
/// representations at admission just like built-in gamma and gamma5 heads.
#[test]
fn raw_larin_markers_validate_builtin_signatures() {
    test_support::test_initialize();
    let axial = Larin::axial_symbol();
    let pseudo = Larin::pseudoscalar_symbol();
    let d = Atom::var(name("D"));
    let mu = slot("mu");

    // Valid raw markers (explicit slots and placeholders).
    let valid_axial = function!(axial, bis!(4, name("i")), bis!(4, name("j")), &mu);
    let valid_pseudo = function!(pseudo, &d, bis!(4, name("i")), bis!(4, name("j")));
    assert_eq!(SymbolicTensor::infer(valid_axial).unwrap().rank(), 3);
    assert_eq!(SymbolicTensor::infer(valid_pseudo).unwrap().rank(), 2);

    // Malformed markers must be rejected at admission.
    let invalid = [
        // Wrong arity.
        function!(axial, bis!(4, name("i")), bis!(4, name("j"))),
        function!(pseudo, bis!(4, name("i")), bis!(4, name("j"))),
        // Non-4D bispinors.
        function!(axial, bis!(2, name("i")), bis!(2, name("j")), &mu),
        function!(pseudo, &d, bis!(2, name("i")), bis!(2, name("j"))),
        // Non-Minkowski Lorentz port on axial current.
        function!(
            axial,
            bis!(4, name("i")),
            bis!(4, name("j")),
            bis!(4, name("k"))
        ),
        // Chain placeholder or slot in the pseudoscalar dimension position.
        function!(
            pseudo,
            SPENSO_TAG.chain_in,
            SPENSO_TAG.chain_out,
            bis!(4, name("i"))
        ),
        function!(pseudo, &mu, bis!(4, name("i")), bis!(4, name("j"))),
    ];
    for atom in invalid {
        assert!(
            SymbolicTensor::infer(atom.clone()).is_err(),
            "expected admission error for malformed Larin marker {atom}"
        );
    }
}

/// Uniformly transposed traces with Larin markers reverse cleanly before Larin
/// lowering, while mixed orientations remain opaque.
#[test]
fn uniformly_transposed_larin_traces_normalize_and_mixed_stay_opaque() {
    test_support::test_initialize();
    let axial = Larin::axial_symbol();
    let pseudo = Larin::pseudoscalar_symbol();
    let d = Atom::var(name("D"));
    let reversed_axial = trace!(
        bis!(4);
        [
            function!(axial, SPENSO_TAG.chain_out, SPENSO_TAG.chain_in, slot("mu")),
            function!(AGS.gamma, SPENSO_TAG.chain_out, SPENSO_TAG.chain_in, slot("nu")),
            function!(AGS.gamma, SPENSO_TAG.chain_out, SPENSO_TAG.chain_in, slot("rho")),
            function!(AGS.gamma, SPENSO_TAG.chain_out, SPENSO_TAG.chain_in, slot("sigma"))
        ]
    );
    let forward_reversed_axial = trace!(
        bis!(4);
        [
            gamma!(slot("sigma")),
            gamma!(slot("rho")),
            gamma!(slot("nu")),
            function!(axial, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, slot("mu"))
        ]
    );
    assert_eq!(
        SymbolicTensor::infer(reversed_axial)
            .unwrap()
            .simplify_algebra(&larin_settings(false))
            .unwrap()
            .into_expression(),
        SymbolicTensor::infer(forward_reversed_axial)
            .unwrap()
            .simplify_algebra(&larin_settings(false))
            .unwrap()
            .into_expression()
    );

    let reversed_pseudo = trace!(
        bis!(4);
        [
            function!(pseudo, &d, SPENSO_TAG.chain_out, SPENSO_TAG.chain_in),
            function!(pseudo, &d, SPENSO_TAG.chain_out, SPENSO_TAG.chain_in)
        ]
    );
    let reduced_pseudo = SymbolicTensor::infer(reversed_pseudo)
        .unwrap()
        .simplify_algebra(&larin_settings(true))
        .unwrap()
        .into_expression();
    assert_eq!((reduced_pseudo - larin_norm() / 6).expand(), Atom::Zero);

    // Mixed orientation stays unlowered.
    let mixed = trace!(
        bis!(4);
        [
            function!(pseudo, &d, SPENSO_TAG.chain_out, SPENSO_TAG.chain_in),
            function!(pseudo, &d, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out)
        ]
    );
    let kept = SymbolicTensor::infer(mixed)
        .unwrap()
        .simplify_algebra(&larin_settings(true))
        .unwrap()
        .into_expression();
    assert!(
        kept.contains_symbol(pseudo),
        "mixed trace must stay opaque: {kept}"
    );
}

/// Non-Larin schemes preserve explicitly Larin-marked insertions rather than
/// silently rewriting them under another prescription.
#[test]
fn non_larin_schemes_preserve_explicit_larin_markers() {
    test_support::test_initialize();
    let dim: Dimension = name("D").into();
    let spin = Bispinor {}.new_rep(4).to_lib();
    let pseudo = Larin::pseudoscalar(dim).unwrap();
    let trace = SymbolicTensor::trace(spin, &[pseudo.clone(), pseudo]).unwrap();
    for scheme in [
        GammaScheme::FourDimensional,
        GammaScheme::Ndr,
        GammaScheme::Kks,
    ] {
        let reduced = trace
            .simplify_algebra(&AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default().with_scheme(scheme)),
                ..Default::default()
            })
            .unwrap()
            .into_expression();
        assert!(
            reduced.contains_symbol(Larin::pseudoscalar_symbol()),
            "scheme {scheme:?} must preserve explicit Larin marker: {reduced}"
        );
    }
}

/// Dimension remapping preserves valid Larin pseudoscalars through asymmetric
/// dual-split reconstruction and rejects remapping four-dimensional spinors on
/// Larin markers to another dimension.
#[test]
fn dimension_remapping_preserves_larin_pseudoscalar_and_enforces_four_dim_spinors() {
    test_support::test_initialize();
    let dim: Dimension = name("D").into();
    let pseudo = Larin::pseudoscalar(dim).unwrap();
    let axial = Larin::axial_current(dim).unwrap();
    let bispinor = LibraryRep::from(Bispinor {});

    // P2: mapping bis(4) -> bis(2) on standalone Larin markers must be rejected.
    for marker in [&pseudo, &axial] {
        let mapped = marker.map_representation_dimensions(|rep, current| {
            if rep == bispinor {
                Atom::num(2)
            } else {
                current.to_owned()
            }
        });
        assert!(
            mapped.is_err(),
            "mapping bis(4) to bis(2) on {} must fail",
            marker.expression()
        );
    }

    // P1: an asymmetric dual split forces interface reconstruction; both a
    // standalone pseudoscalar and one inside a trace must keep their scalar
    // dimension prefix valid.
    let color = ColorFundamental {}.new_rep(3);
    let color_dual = color.dual();
    let color_pair = function!(
        tensor_symbol!("larin_test::dual_spectator"),
        color.to_symbolic([Atom::var(name("c1"))]),
        color_dual.to_symbolic([Atom::var(name("c2"))])
    );
    let color_base = LibraryRep::from(ColorFundamental {});
    let spin = Bispinor {}.new_rep(4).to_lib();
    let traced = SymbolicTensor::trace(spin, &[pseudo.clone(), pseudo.clone()]).unwrap();
    for expr in [
        &color_pair * indexed(pseudo, &["i", "j"]),
        &color_pair * traced.into_expression(),
    ] {
        let admitted = SymbolicTensor::infer(expr).unwrap();
        let remapped = admitted.map_representation_dimensions(|rep, current| {
            if rep == color_base {
                Atom::num(4)
            } else {
                current.to_owned()
            }
        });
        assert!(
            remapped.is_ok(),
            "asymmetric dual split with Larin pseudoscalar must succeed: {remapped:?}"
        );
    }
}
