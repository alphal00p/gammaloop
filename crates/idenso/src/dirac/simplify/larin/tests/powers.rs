use super::*;
use crate::dirac::GammaOutput;
use spenso::structure::slot::Slot;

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

/// The payload of a typed scalar power is an intermediate result of the outer
/// reduction, which alone collects factors: collecting the reduced sum
/// `(x T + y T)^2` inside the power would leave a different form than
/// collecting the finished result. Each bounded step makes the same progress
/// with and without collection.
#[test]
fn scalar_power_payload_is_collected_only_by_the_outer_reduction() {
    test_support::test_initialize();
    let rep = Minkowski {}.new_rep(6);
    let slots = ["a", "b", "c", "e"].map(|label| rep.to_symbolic([Atom::var(name(label))]));
    let trace = trace!(bis!(4); [gamma5!()].into_iter().chain(slots.iter().map(|s| gamma!(s))));
    let (scale, x, y) = (
        Atom::var(name("scale")),
        Atom::var(name("x")),
        Atom::var(name("y")),
    );
    let source = SymbolicTensor::infer(&scale * (&x * &trace + &y * &trace).pow(-2)).unwrap();
    for max_passes in [Some(0), Some(1), Some(2), Some(3), None] {
        let uncollected_settings = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
            epsilon: true,
            max_passes,
            ..Default::default()
        };
        let settings = AlgebraSettings {
            collect_factors: true,
            ..uncollected_settings.clone()
        };
        let uncollected = source.simplify_algebra(&uncollected_settings).unwrap();
        let collected = source.simplify_algebra(&settings).unwrap();
        assert_eq!(
            relabelled_dummies(collected.expression()),
            relabelled_dummies(uncollected.with_collected_factors().unwrap().expression()),
            "max_passes={max_passes:?}"
        );
        assert_eq!(collected.reduction_status(), uncollected.reduction_status());
    }
    let norm = Atom::num(16 * 6 * 5 * 4 * 3);
    let complete = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Larin)),
        epsilon: true,
        collect_factors: true,
        ..Default::default()
    };
    let reduced = source.simplify_algebra(&complete).unwrap();
    assert_eq!(
        (reduced.expression() - &scale / (norm * (&x + &y).pow(2)))
            .together()
            .expand(),
        Atom::Zero
    );
}

/// `value` with its dummy indices numbered by first use, so that results of
/// separate reductions, which allocate different dummies, compare equal.
fn relabelled_dummies(value: &Atom) -> Atom {
    let mut dummies = HashMap::new();
    value.replace_map(|node, _, out| {
        if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(node)
            && let AbstractIndex::Dummy(_) = slot.aind()
        {
            let next = dummies.len();
            let index = *dummies
                .entry(slot.aind())
                .or_insert(AbstractIndex::Dummy(next));
            **out = slot.rep().slot::<AbstractIndex, _>(index).to_atom();
        }
    })
}
