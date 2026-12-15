use super::Spec::Slash;
use super::*;
use crate::tensor::ReductionStatus;
use crate::test_support;

#[test]
fn disabled_epsilon_identity_preserves_a_hatted_epsilon() {
    test_support::test_initialize();
    let epsilon = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_args(["p", "q", "r", "s"].map(|name| vector(name, Hat)))
        .finish();
    let settings = AlgebraSettings {
        epsilon: false,
        ..bmhv_settings()
    };
    assert_eq!(simplify_with(&epsilon, &settings), epsilon);
    assert_eq!(simplify(&epsilon), Atom::Zero);
}

#[test]
fn compact_full_trace_respects_zero_and_one_pass_budgets() {
    test_support::test_initialize();
    let trace = trace_of(&[Slash(Full, 0), Slash(Full, 1)]);
    let tensor = SymbolicTensor::infer(trace.clone()).unwrap();
    let unchanged = tensor
        .simplify_algebra(&AlgebraSettings {
            max_passes: Some(0),
            ..bmhv_settings()
        })
        .unwrap();
    assert_eq!(unchanged.reduction_status(), ReductionStatus::Capped);
    assert_eq!(unchanged.expression(), &trace);

    let first_pass = unchanged
        .simplify_algebra(&AlgebraSettings {
            max_passes: Some(1),
            ..bmhv_settings()
        })
        .unwrap();
    let complete = tensor.simplify_algebra(&bmhv_settings()).unwrap();
    assert_ne!(first_pass.expression(), &trace);
    assert_eq!(first_pass.expression(), complete.expression());
    assert_eq!(first_pass.reduction_status(), ReductionStatus::Complete);
}

#[test]
fn one_pass_completes_the_barred_trace_with_a_contracted_pair() {
    test_support::test_initialize();
    let gamma = gamma!(slot(Bar, "mu"));
    let trace = SymbolicTensor::infer(closed(vec![gamma.clone(), gamma])).unwrap();
    let reduced = trace
        .simplify_algebra(&AlgebraSettings {
            max_passes: Some(1),
            ..bmhv_settings()
        })
        .unwrap();
    assert_eq!(reduced.expression(), &Atom::num(16));
    assert_eq!(reduced.reduction_status(), ReductionStatus::Complete);
}

#[test]
fn embedding_reductions_share_the_planner_budget_on_both_interfaces() {
    test_support::test_initialize();
    let input = embedding(Bar, "a", "x")
        * embedding(Bar, "a", "y")
        * embedding(Hat, "b", "u")
        * embedding(Hat, "b", "v");
    let tensor = SymbolicTensor::infer(input.clone()).unwrap();
    let settings = AlgebraSettings {
        max_passes: Some(1),
        ..bmhv_settings()
    };
    let partial = tensor.simplify_algebra(&settings).unwrap();
    let indexed = tensor
        .try_into_indexed()
        .unwrap()
        .simplify_algebra(&settings)
        .unwrap();
    let expected = metric(Bar, "x", "y") * metric(Hat, "u", "v");
    assert_eq!(partial.reduction_status(), ReductionStatus::Capped);
    assert_eq!(indexed.reduction_status(), ReductionStatus::Capped);
    assert_eq!(indexed.expression(), partial.expression());
    assert_ne!(partial.expression(), &input);
    assert_ne!(partial.expression(), &expected);

    let complete = partial.simplify_algebra(&bmhv_settings()).unwrap();
    assert_eq!(complete.expression(), &expected);
    let again = complete.simplify_algebra(&bmhv_settings()).unwrap();
    assert_eq!(again.reduction_status(), ReductionStatus::Complete);
    assert_eq!(again, complete);
}
