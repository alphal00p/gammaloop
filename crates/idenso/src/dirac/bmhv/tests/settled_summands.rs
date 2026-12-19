use super::*;
use crate::tensor::ReductionStatus;
use crate::tensor::composition::DUMMY_RESERVATION_WALKS;
use crate::test_support;

fn reset_summand_counters() {
    BMHV_SUMMAND_EVALUATIONS.with(|count| count.set(0));
    BMHV_SUMMAND_CACHE_HITS.with(|count| count.set(0));
}

fn summand_counters() -> (usize, usize) {
    (
        BMHV_SUMMAND_EVALUATIONS.with(Cell::get),
        BMHV_SUMMAND_CACHE_HITS.with(Cell::get),
    )
}

fn scalar_var(prefix: &str, index: usize) -> Atom {
    Atom::var(symbol!(&format!("bmhv_settled_test::{prefix}_{index}")))
}

#[test]
fn settled_summands_are_skipped_across_planner_rounds() {
    test_support::test_initialize();
    let settled_count = 24usize;
    let settled_terms: Vec<Atom> = (0..settled_count)
        .map(|i| scalar_var("c", i) * ETS.metric_literal(vector("p", Bar), vector("q", Bar)))
        .collect();
    // Three independent embedding pairs require three separate BMHV passes
    // plus a confirming no-op pass in `plan_reduction`.
    let active = embedding(Bar, "a", "x")
        * embedding(Bar, "a", "y")
        * embedding(Hat, "b", "u")
        * embedding(Hat, "b", "v")
        * embedding(Bar, "c", "r")
        * embedding(Bar, "c", "s")
        * metric(Bar, "x", "y")
        * metric(Hat, "u", "v")
        * metric(Bar, "r", "s");
    let input = Atom::sum(&settled_terms) + active;
    let tensor = SymbolicTensor::infer(input).unwrap();

    reset_summand_counters();
    let reduced = tensor.simplify_algebra(&bmhv_settings()).unwrap();
    let (evaluations, cache_hits) = summand_counters();

    assert_eq!(reduced.reduction_status(), ReductionStatus::Complete);
    let expected =
        Atom::sum(&settled_terms) + Atom::num(4) * Atom::var(spaces().hat()) * Atom::num(4);
    assert_same(reduced.expression(), &expected);
    assert!(
        cache_hits >= settled_count * 3,
        "expected each of {settled_count} settled summands to hit cache across >=3 subsequent passes, got {cache_hits} hits ({evaluations} evaluations)"
    );
    assert!(
        evaluations <= settled_count + 16,
        "expected settled summands to be evaluated only once, got {evaluations} evaluations ({cache_hits} hits)"
    );
}

#[test]
fn settled_summands_are_skipped_across_physical_projection_passes() {
    test_support::test_initialize();
    let settled_count = 20usize;
    let settled_terms: Vec<Atom> = (0..settled_count)
        .map(|i| scalar_var("proj_c", i) * ETS.metric_literal(vector("p", Bar), vector("q", Bar)))
        .collect();
    // Three full-index absorptions in one product take three passes in
    // `apply_tensor_rules` before the confirming fixed-point pass.
    let active = embedding(Bar, "a", "x")
        * embedding(Bar, "a", "y")
        * embedding(Bar, "b", "u")
        * embedding(Bar, "b", "v")
        * embedding(Bar, "c", "r")
        * embedding(Bar, "c", "s")
        * metric(Bar, "x", "y")
        * metric(Bar, "u", "v")
        * metric(Bar, "r", "s");
    let input = Atom::sum(&settled_terms) + active;
    let tensor = SymbolicTensor::infer(input).unwrap();

    reset_summand_counters();
    let projected = spaces().physical_projection(&tensor).unwrap();
    let (evaluations, cache_hits) = summand_counters();

    let expected = native(&(Atom::sum(&settled_terms) + Atom::num(64)));
    assert_same(projected.expression(), &expected);
    assert!(
        cache_hits >= settled_count * 3,
        "expected each of {settled_count} settled summands to hit cache across >=3 projection passes, got {cache_hits} hits ({evaluations} evaluations)"
    );
    assert!(
        evaluations <= settled_count + 6,
        "expected settled summands to be evaluated once in apply_tensor_rules, got {evaluations} evaluations ({cache_hits} hits)"
    );
}

#[test]
fn cached_apply_matches_uncached_tensor_rule_pass_with_shared_free_labels() {
    test_support::test_initialize();
    let sp = spaces();
    // Mix already-settled terms, shared free full slots (`mu`, `nu`), full
    // traces, full epsilons, and a nested sum meeting an embedding across
    // factors.
    let settled_1 = scalar_var("mix", 1) * metric(Full, "mu", "nu");
    let settled_2 = scalar_var("mix", 2) * metric(Full, "mu", "nu");
    let full_trace = closed(vec![gamma!(slot(Full, "mu")), gamma!(slot(Full, "nu"))]);
    let nested_sum = embedding(Bar, "a", "x")
        * (embedding(Bar, "a", "y") + embedding(Bar, "a", "z") * metric(Bar, "y", "z"))
        * metric(Bar, "x", "y")
        * metric(Full, "mu", "nu");
    let epsilon_term = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_arg(slot(Full, "mu"))
        .add_arg(slot(Full, "nu"))
        .add_arg(vector("p", Full))
        .add_arg(vector("q", Full))
        .finish();
    let input = settled_1 + settled_2 + full_trace + nested_sum + epsilon_term;
    let tensor = SymbolicTensor::infer(input).unwrap();

    let rules = TensorRules {
        reduce_gammas: true,
        evaluate_traces: true,
        epsilon_project: true,
        epsilon_norm: Some(EpsilonConvention::default()),
    };

    // Independent uncached fixed-point reference.
    let ref_dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([&tensor]);
    let ref_free = sp.free_full_slots(&tensor);
    let ref_labels = SplitLabels::new(&ref_dummies, &ref_free);
    let mut reference = tensor.expression.clone();
    loop {
        let next = sp.tensor_rule_pass(reference.as_view(), &ref_labels, rules, None);
        if next == reference {
            break;
        }
        ref_dummies.reserve_indices(next.as_view());
        reference = next;
    }

    let cached = sp.apply_tensor_rules(&tensor, rules).unwrap();
    assert_eq!(
        canonical(cached.expression()),
        canonical(&reference),
        "cached apply_tensor_rules diverged from uncached tensor_rule_pass loop"
    );
}

#[test]
fn single_term_expression_uses_settled_cache_after_sum_collapses() {
    test_support::test_initialize();
    let survivor = scalar_var("surv", 0) * ETS.metric_literal(vector("p", Bar), vector("q", Bar));
    // Orthogonal embeddings contract to 0 in one BMHV pass, collapsing the
    // two-term sum into the single already-settled summand `survivor`.
    let vanishing = embedding(Bar, "a", "x")
        * embedding(Hat, "a", "u")
        * ETS.metric_literal(slot(Bar, "x"), vector("p", Bar))
        * ETS.metric_literal(slot(Hat, "u"), vector("q", Hat));
    let tensor = SymbolicTensor::infer(survivor.clone() + vanishing).unwrap();

    reset_summand_counters();
    let reduced = tensor.simplify_algebra(&bmhv_settings()).unwrap();
    let (evaluations, cache_hits) = summand_counters();

    assert_eq!(reduced.reduction_status(), ReductionStatus::Complete);
    assert_same(reduced.expression(), &survivor);
    assert!(
        cache_hits >= 1,
        "expected collapsed single-term confirming pass to hit settled cache, got {cache_hits} hits ({evaluations} evaluations)"
    );
}

#[test]
fn unchanged_power_that_touches_split_labels_is_not_cached() {
    test_support::test_initialize();
    let sp = spaces();
    let settled_term =
        scalar_var("pow_s", 0) * ETS.metric_literal(vector("p", Bar), vector("q", Bar));
    // Exponent 3 on an open-index full epsilon fails `rewritten_power` and
    // falls back to the original `Pow` node, even though rewriting the base
    // touched `SplitLabels` inside `labels.scoped()`.
    let opaque_power = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_arg(slot(Full, "mu"))
        .add_arg(slot(Full, "nu"))
        .add_arg(vector("p", Full))
        .add_arg(vector("q", Full))
        .finish()
        .pow(3);
    let expression = settled_term.clone() + opaque_power.clone();

    let dummies = ParseState::<AbstractIndex>::default();
    dummies.reserve_indices(expression.as_view());
    let label_touches = Cell::new(0);
    let labels = SplitLabels::with_touch_counter(&dummies, &[], &label_touches);
    let rules = TensorRules {
        reduce_gammas: true,
        evaluate_traces: true,
        epsilon_project: true,
        epsilon_norm: Some(EpsilonConvention::default()),
    };
    let mut settled = SettledSummands::default();

    reset_summand_counters();
    let pass1 =
        sp.tensor_rule_pass_cached(expression.as_view(), || &labels, rules, None, &mut settled);
    let (eval1, hits1) = summand_counters();
    assert_eq!(pass1, expression);
    assert_eq!((eval1, hits1), (2, 0));
    assert!(
        label_touches.get() > 0,
        "expected opaque_power base rewrite to touch SplitLabels"
    );
    assert!(settled.contains(&settled_term));
    assert!(
        !settled.contains(&opaque_power),
        "term that touched SplitLabels must not be cached in SettledSummands"
    );

    reset_summand_counters();
    let pass2 =
        sp.tensor_rule_pass_cached(expression.as_view(), || &labels, rules, None, &mut settled);
    let (eval2, hits2) = summand_counters();
    assert_eq!(pass2, expression);
    assert_eq!(
        (eval2, hits2),
        (1, 1),
        "expected settled_term to hit cache and opaque_power to re-evaluate"
    );
}

#[test]
fn settled_tensor_step_skips_dummy_reservation_and_reevaluation() {
    test_support::test_initialize();
    let sp = spaces();
    let settings = bmhv_settings();
    let settled_count = 16usize;
    let input = Atom::sum(
        (0..settled_count)
            .map(|i| scalar_var("lazy", i) * ETS.metric_literal(vector("p", Bar), vector("q", Bar)))
            .collect::<Vec<_>>(),
    );
    let tensor = SymbolicTensor::infer(input).unwrap();
    let mut settled = SettledSummands::default();

    // First step populates `settled`.
    let first = sp
        .tensor_step(&tensor, &settings, None, &mut settled)
        .unwrap();
    assert_eq!(first, tensor);

    // Second step should hit cache for every summand without walking the AST
    // for dummy reservation.
    reset_summand_counters();
    DUMMY_RESERVATION_WALKS.with(|count| count.set(0));
    let second = sp
        .tensor_step(&tensor, &settings, None, &mut settled)
        .unwrap();
    let (evaluations, cache_hits) = summand_counters();
    let dummy_walks = DUMMY_RESERVATION_WALKS.with(Cell::get);

    assert_eq!(second, tensor);
    assert_eq!(evaluations, 0);
    assert_eq!(cache_hits, settled_count);
    assert_eq!(dummy_walks, 0);
}

#[test]
fn budget_boundary_confirms_settled_sum_without_false_cap() {
    test_support::test_initialize();
    let settled_count = 12usize;
    let settled_terms: Vec<Atom> = (0..settled_count)
        .map(|i| scalar_var("cap", i) * ETS.metric_literal(vector("p", Bar), vector("q", Bar)))
        .collect();
    // One embedding contraction takes one BMHV pass plus one structural
    // metric contraction; `max_passes: Some(1)` stops after the BMHV pass as
    // Capped, while `max_passes: Some(2)` finishes as Complete after the
    // exhausted confirming BMHV check hits `SettledSummands`.
    let active = embedding(Bar, "a", "x") * embedding(Bar, "a", "y") * metric(Bar, "x", "y");
    let tensor = SymbolicTensor::infer(Atom::sum(&settled_terms) + active).unwrap();

    let capped = tensor
        .simplify_algebra(&AlgebraSettings {
            max_passes: Some(1),
            ..bmhv_settings()
        })
        .unwrap();
    assert_eq!(capped.reduction_status(), ReductionStatus::Capped);

    reset_summand_counters();
    let complete = tensor
        .simplify_algebra(&AlgebraSettings {
            max_passes: Some(2),
            ..bmhv_settings()
        })
        .unwrap();
    let (_, cache_hits) = summand_counters();
    assert_eq!(complete.reduction_status(), ReductionStatus::Complete);
    assert_same(
        complete.expression(),
        &(Atom::sum(&settled_terms) + Atom::num(4)),
    );
    assert!(
        cache_hits >= settled_count,
        "expected budget-boundary confirming BMHV check to reuse settled summands, got {cache_hits} hits"
    );
}
