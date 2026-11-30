use super::*;
use crate::dirac::GammaOutput;
use crate::tensor::ReductionStatus;

fn axial_traces() -> [Atom; 2] {
    let [a, b, c, e] = ["a", "b", "c", "e"].map(slot);
    let pseudo = trace!(bis!(4); [gamma5!(), gamma!(&a), gamma!(&b), gamma!(&c), gamma!(&e)]);
    let current = FunctionBuilder::new(Larin::matrix_heads()[0])
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .add_arg(a)
        .finish();
    let axial = trace!(bis!(4); [current, gamma!(b), gamma!(c), gamma!(e)]);
    [pseudo, axial]
}

#[test]
fn squared_axial_traces_keep_independent_internal_indices() {
    test_support::test_initialize();
    let d = Atom::var(name("D"));
    let norm = Atom::num(16) * &d * (&d - 1) * (&d - 2) * (&d - 3);
    for trace in axial_traces() {
        assert_eq!((reduce(trace.pow(2)) - &norm).expand(), Atom::Zero);
    }
}

#[test]
fn powered_axial_trace_respects_inert_and_chain_outputs() {
    test_support::test_initialize();
    let gamma = GammaSimplifySettings::default().with_scheme(GammaScheme::Larin);
    for gamma in [
        gamma.without_trace_evaluation(),
        GammaSimplifySettings {
            output: GammaOutput::Chains,
            ..gamma
        },
    ] {
        let settings = AlgebraSettings {
            gamma: Some(gamma),
            epsilon: true,
            ..Default::default()
        };
        for trace in axial_traces() {
            let squared = SymbolicTensor::infer(trace.pow(2)).unwrap();
            assert_eq!(
                squared.simplify_algebra(&settings).unwrap().expression(),
                squared.expression()
            );
        }
    }
}

#[test]
fn power_of_a_closed_axial_trace_has_the_single_trace_as_its_scalar_base() {
    test_support::test_initialize();
    let vector = |label| {
        FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(label))
            .add_arg(Minkowski {}.new_rep(name("D")).to_symbolic([]))
            .finish()
    };
    let vectors = [
        "larin_test::k1",
        "larin_test::k2",
        "larin_test::k3",
        "larin_test::k4",
    ]
    .map(vector);
    let trace = trace!(bis!(4); [gamma5!()].into_iter().chain(vectors.iter().map(|v| gamma!(v))));
    let value = Atom::num(4) * epsilon::epsilon(vectors.iter());
    let exponent = Atom::var(name("n"));
    assert_eq!(reduce(trace.pow(&exponent)), value.pow(&exponent));
}

fn six_dimensional_inverse_square() -> Atom {
    let rep = Minkowski {}.new_rep(6);
    let slots = ["a", "b", "c", "e"].map(|label| rep.to_symbolic([Atom::var(name(label))]));
    let trace = trace!(bis!(4); [gamma5!()].into_iter().chain(slots.iter().map(|s| gamma!(s))));
    trace.pow(-2)
}

#[test]
fn inverse_axial_trace_square_is_the_reciprocal_of_the_contraction() {
    test_support::test_initialize();
    let norm = Atom::num(16 * 6 * 5 * 4 * 3);
    assert_eq!(reduce(six_dimensional_inverse_square()), norm.pow(-1));
}

#[test]
fn partially_reduced_inverse_resumes_under_the_same_scheme() {
    test_support::test_initialize();
    let scale = Atom::var(name("scale"));
    let norm = Atom::num(16 * 6 * 5 * 4 * 3);
    let source = SymbolicTensor::infer(&scale * six_dimensional_inverse_square()).unwrap();
    let mut settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
        epsilon: true,
        max_passes: Some(0),
        ..Default::default()
    };
    let untouched = source.simplify_algebra(&settings).unwrap();
    assert_eq!(untouched.expression(), source.expression());
    settings.max_passes = Some(1);
    let partial = untouched.simplify_algebra(&settings).unwrap();
    settings.max_passes = None;
    assert_eq!(
        partial
            .simplify_algebra(&settings)
            .unwrap()
            .into_expression(),
        scale / norm
    );
}

#[test]
fn inverse_axial_trace_honors_the_epsilon_and_trace_policies() {
    test_support::test_initialize();
    let source = SymbolicTensor::infer(six_dimensional_inverse_square()).unwrap();
    let gamma = GammaSimplifySettings::default().with_scheme(GammaScheme::Larin);
    let settings = AlgebraSettings {
        gamma: Some(gamma),
        epsilon: false,
        ..Default::default()
    };
    let reduced = source.simplify_algebra(&settings).unwrap();
    assert!(
        reduced
            .expression()
            .contains_symbol(*epsilon::EPSILON_SYMBOL)
    );
    for gamma in [
        gamma.without_trace_evaluation(),
        GammaSimplifySettings {
            output: GammaOutput::Chains,
            ..gamma
        },
    ] {
        let settings = AlgebraSettings {
            gamma: Some(gamma),
            epsilon: true,
            ..Default::default()
        };
        assert_eq!(
            source.simplify_algebra(&settings).unwrap().expression(),
            source.expression()
        );
    }
}

#[test]
fn a_typed_reciprocal_of_an_insertion_trace_reduces_from_its_admitted_facts() {
    test_support::test_initialize();
    let spin = Bispinor {}.new_rep(4).to_lib();
    let pseudoscalar = Larin::pseudoscalar(name("D").into()).unwrap();
    let trace = SymbolicTensor::trace(spin, &[pseudoscalar.clone(), pseudoscalar]).unwrap();
    let reciprocal = trace
        .pow(&SymbolicTensor::infer(Atom::num(-1)).unwrap())
        .unwrap();
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
        epsilon: true,
        ..Default::default()
    };
    let reduced = reciprocal.simplify_algebra(&settings).unwrap();
    assert_eq!(reduced.reduction_status(), ReductionStatus::Complete);
    // The trace is D (D - 1) (D - 2) (D - 3) / 6, so 140 at D = 7.
    let value = reduced
        .into_expression()
        .replace(Atom::var(name("D")).to_pattern())
        .with(Atom::num(7))
        .expand();
    assert_eq!(value, Atom::num(1) / Atom::num(140));
}
