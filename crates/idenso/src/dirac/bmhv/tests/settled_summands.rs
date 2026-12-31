use super::*;
use crate::dirac::simplify::{WordMemo, word_memo_test_switch};
use crate::tensor::ReductionStatus;
use crate::tensor::composition::DUMMY_RESERVATION_WALKS;
use crate::test_support;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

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

    let rules = reduce_rules();
    let reference = uncached_fixed_point(&tensor, rules);
    let cached = sp.apply_tensor_rules(&tensor, rules).unwrap();
    assert_eq!(
        canonical(cached.expression()),
        canonical(reference.expression()),
        "cached apply_tensor_rules diverged from uncached tensor_rule_pass loop"
    );
    // `apply_tensor_rules` decides from its input alone whether to cache.
    assert!(tensor.normalization_is_intrinsic());
    assert!(cached.normalization_is_intrinsic());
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
    let pass1 = sp.tensor_rule_pass_cached(
        expression.as_view(),
        || &labels,
        &RefCell::new(SeparatedDummies::default()),
        rules,
        None,
        Some(&mut settled),
    );
    let (eval1, hits1) = summand_counters();
    assert_eq!(pass1, expression);
    assert_eq!((eval1, hits1), (2, 0));
    assert!(
        label_touches.get() > 0,
        "expected opaque_power base rewrite to touch SplitLabels"
    );
    assert!(settled.contains(settled_term.as_view()));
    assert!(
        !settled.contains(opaque_power.as_view()),
        "term that touched SplitLabels must not be cached in SettledSummands"
    );

    reset_summand_counters();
    let pass2 = sp.tensor_rule_pass_cached(
        expression.as_view(),
        || &labels,
        &RefCell::new(SeparatedDummies::default()),
        rules,
        None,
        Some(&mut settled),
    );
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

fn reduce_rules() -> TensorRules {
    TensorRules {
        reduce_gammas: true,
        evaluate_traces: true,
        epsilon_project: true,
        epsilon_norm: Some(EpsilonConvention::default()),
    }
}

/// Repeated [`BmhvSpaces::tensor_rule_pass`] over the whole expression up to
/// its fixed point, without any cache.
fn uncached_fixed_point(
    tensor: &SymbolicTensor<PartialStructure>,
    rules: TensorRules,
) -> SymbolicTensor<PartialStructure> {
    let sp = spaces();
    let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([tensor]);
    let free = sp.free_full_slots(tensor);
    let labels = SplitLabels::new(&dummies, &free);
    let separated = RefCell::new(SeparatedDummies::of(tensor));
    let mut expression = tensor.expression.clone();
    loop {
        let next = sp.tensor_rule_pass(expression.as_view(), &labels, &separated, rules, None);
        if next == expression {
            return separated
                .into_inner()
                .identity_result(tensor, expression, None)
                .unwrap();
        }
        dummies.reserve_indices(next.as_view());
        expression = next;
    }
}

fn settled_sum(prefix: &str, count: usize) -> Vec<Atom> {
    (0..count)
        .map(|i| scalar_var(prefix, i) * ETS.metric_literal(vector("p", Bar), vector("q", Bar)))
        .collect()
}

/// A separate Dirac matrix `gamma(start, end, momentum)` with explicit spinor
/// slots.
fn separate_slash(start: &str, end: &str, momentum: &str, space: LorentzSpace) -> Atom {
    let spinor = |name: &str| bis!(4, symbol!(&format!("bmhv_settled_test::{name}")));
    FunctionBuilder::new(AGS.gamma)
        .add_arg(spinor(start))
        .add_arg(spinor(end))
        .add_arg(vector(momentum, space))
        .finish()
}

/// The closed word `tr(p̸ q̸)` of separate matrices, with spinor labels from
/// `copy`.
fn separate_trace(copy: usize, space: LorentzSpace) -> Atom {
    let (start, end) = (format!("w{copy}_a"), format!("w{copy}_b"));
    separate_slash(&start, &end, "p", space) * separate_slash(&end, &start, "q", space)
}

/// Repeated BMHV tensor passes, as the planner schedules them, up to their
/// fixed point.
fn tensor_steps(
    tensor: &SymbolicTensor<PartialStructure>,
    settings: &AlgebraSettings,
    memo: Option<&WordMemo<'_>>,
    settled: &mut SettledSummands,
) -> SymbolicTensor<PartialStructure> {
    let mut current = tensor.clone();
    loop {
        let next = spaces()
            .tensor_step(&current, settings, memo, settled)
            .unwrap();
        if next == current {
            return current;
        }
        current = next;
    }
}

#[test]
fn word_memo_and_settled_summands_agree_with_uncached_reduction() {
    test_support::test_initialize();
    let settings = bmhv_settings();
    let settled_count = 16usize;
    let settled_terms = settled_sum("memo", settled_count);
    // Three BMHV passes for the embeddings, and one Dirac word repeated within
    // a summand and across summands for the word memo.
    let active = embedding(Bar, "a", "x")
        * embedding(Bar, "a", "y")
        * embedding(Hat, "b", "u")
        * embedding(Hat, "b", "v")
        * embedding(Bar, "c", "r")
        * embedding(Bar, "c", "s")
        * metric(Bar, "x", "y")
        * metric(Hat, "u", "v")
        * metric(Bar, "r", "s");
    let words = scalar_var("memo_w", 0) * separate_trace(0, Bar) * separate_trace(1, Bar)
        + scalar_var("memo_w", 1) * separate_trace(2, Bar);
    let input = Atom::sum(&settled_terms) + active + words;
    let tensor = SymbolicTensor::infer(input).unwrap();

    // The BMHV passes alone: the settled cache must not change a single byte.
    let memo = WordMemo::new(&settings);
    let mut settled = SettledSummands::default();
    reset_summand_counters();
    let cached = tensor_steps(&tensor, &settings, Some(&memo), &mut settled);
    let (evaluations, cache_hits) = summand_counters();
    assert_eq!(memo.len(), 1, "every copy of tr(p q) shares one memo entry");
    assert!(
        cache_hits >= settled_count * 3,
        "expected settled summands to hit the cache in later passes, got {cache_hits} hits ({evaluations} evaluations)"
    );
    let uncached_memo = WordMemo::new(&settings);
    let mut uncached = SettledSummands::with_byte_limit(0);
    let reference = tensor_steps(&tensor, &settings, Some(&uncached_memo), &mut uncached);
    assert!(uncached.terms.is_empty());
    assert_eq!(cached, reference);

    // The planner, with the word memo and without it.
    reset_summand_counters();
    let with_memo = tensor.simplify_algebra(&settings).unwrap();
    let (_, planner_hits) = summand_counters();
    assert_eq!(with_memo.reduction_status(), ReductionStatus::Complete);
    assert!(
        planner_hits >= settled_count,
        "expected planner rounds to reuse settled summands, got {planner_hits} hits"
    );
    let without_memo = {
        let _guard = word_memo_test_switch::disable_word_memo();
        tensor.simplify_algebra(&settings).unwrap()
    };
    assert_eq!(
        canonical(with_memo.expression()),
        canonical(without_memo.expression())
    );
}

#[test]
fn settled_summands_are_discarded_when_the_pass_context_changes() {
    test_support::test_initialize();
    let sp = spaces();
    let survivor = scalar_var("ctx", 0) * ETS.metric_literal(vector("p", Bar), vector("q", Bar));

    // Each case is a summand that is a fixed point of the first pass but not
    // of the second, both run with one `SettledSummands`.
    let epsilon = FunctionBuilder::new(*EPSILON_SYMBOL)
        .add_arg(vector("p", Full))
        .add_arg(vector("q", Full))
        .add_arg(vector("k", Full))
        .add_arg(vector("l", Full))
        .finish();
    let without_epsilon = TensorRules {
        epsilon_project: false,
        epsilon_norm: None,
        ..reduce_rules()
    };
    let other = BmhvSpaces::new(
        symbol!("bmhv_settled_test::d2"),
        symbol!("bmhv_settled_test::dh2"),
    )
    .unwrap();
    let embedded = embedding(Bar, "a", "x") * embedding(Bar, "a", "y") * metric(Bar, "x", "y");
    let word = separate_trace(0, Bar);
    // `p̸ p̸ = p²` on a line between two spinors: only a full word memo
    // evaluates it.
    let spinor = |head: &str, index: &str| {
        FunctionBuilder::new(vector_symbol(head))
            .add_arg(bis!(4, symbol!(&format!("bmhv_settled_test::{index}"))))
            .finish()
    };
    let chain = spinor("u", "c_a")
        * separate_slash("c_a", "c_b", "p", Bar)
        * separate_slash("c_b", "c_c", "p", Bar)
        * spinor("v", "c_c");
    let cases = [
        (
            "TensorRules",
            epsilon,
            (sp, without_epsilon, WordMemoMode::None),
            (sp, reduce_rules(), WordMemoMode::None),
        ),
        (
            "BmhvSpaces",
            embedded,
            (other, reduce_rules(), WordMemoMode::None),
            (sp, reduce_rules(), WordMemoMode::None),
        ),
        (
            "word memo",
            word,
            (sp, reduce_rules(), WordMemoMode::None),
            (sp, reduce_rules(), WordMemoMode::Full),
        ),
        (
            "closed-only word memo",
            chain,
            (sp, reduce_rules(), WordMemoMode::ClosedOnly),
            (sp, reduce_rules(), WordMemoMode::Full),
        ),
    ];
    let settings = bmhv_settings();
    for (changed, summand, first, second) in cases {
        let expression = &survivor + &summand;
        let dummies = ParseState::<AbstractIndex>::default();
        dummies.reserve_indices(expression.as_view());
        let touches = Cell::new(0);
        let labels = SplitLabels::with_touch_counter(&dummies, &[], &touches);
        let pass = |(spaces, rules, word_memo): (BmhvSpaces, TensorRules, WordMemoMode),
                    settled: &mut SettledSummands| {
            let memo = match word_memo {
                WordMemoMode::None => None,
                WordMemoMode::Full => Some(WordMemo::new(&settings)),
                WordMemoMode::ClosedOnly => Some(WordMemo::new(&settings).closed_only()),
            };
            assert_eq!(WordMemoMode::of(memo.as_ref()), word_memo);
            spaces.tensor_rule_pass_cached(
                expression.as_view(),
                || &labels,
                &RefCell::new(SeparatedDummies::default()),
                rules,
                memo.as_ref(),
                Some(settled),
            )
        };

        let mut settled = SettledSummands::default();
        assert_eq!(pass(first, &mut settled), expression, "{changed}");
        assert!(
            settled.contains(summand.as_view()),
            "{changed}: the first pass must settle {summand}"
        );
        let reused = pass(second, &mut settled);
        let fresh = pass(second, &mut SettledSummands::default());
        assert_ne!(fresh, expression, "{changed}: the second pass must rewrite");
        assert_eq!(
            canonical(&reused),
            canonical(&fresh),
            "{changed}: a stale settled summand survived the new context"
        );
        assert!(!settled.contains(summand.as_view()), "{changed}");

        // The same context keeps its entries.
        reset_summand_counters();
        let again = pass(second, &mut settled);
        assert_eq!(canonical(&again), canonical(&fresh), "{changed}");
        assert_eq!(summand_counters().1, 1, "{changed}: survivor stays settled");
    }
}

#[test]
fn settled_summands_beyond_the_byte_limit_are_evaluated_again() {
    test_support::test_initialize();
    let sp = spaces();
    let terms = settled_sum("cap", 6);
    let expression = Atom::sum(&terms);
    let AtomView::Add(sum) = expression.as_view() else {
        panic!("expected a sum of settled summands");
    };
    let first = sum.iter().next().unwrap().to_owned();
    // Room for the first summand only, or for all of them.
    let limit = first.as_view().get_byte_size();
    let total = sum
        .iter()
        .map(|term| term.to_owned().as_view().get_byte_size())
        .sum();
    let dummies = ParseState::<AbstractIndex>::default();
    dummies.reserve_indices(expression.as_view());
    let touches = Cell::new(0);
    let labels = SplitLabels::with_touch_counter(&dummies, &[], &touches);

    for (max_bytes, kept) in [(0, 0), (limit, 1), (total, terms.len())] {
        let mut settled = SettledSummands::with_byte_limit(max_bytes);
        for pass in 0..2 {
            reset_summand_counters();
            let next = sp.tensor_rule_pass_cached(
                expression.as_view(),
                || &labels,
                &RefCell::new(SeparatedDummies::default()),
                reduce_rules(),
                None,
                Some(&mut settled),
            );
            assert_eq!(next, expression);
            assert_eq!(settled.terms.len(), kept);
            assert!(settled.bytes <= max_bytes);
            let hits = if pass == 0 { 0 } else { kept };
            assert_eq!(summand_counters(), (terms.len() - hits, hits));
        }
        assert_eq!(settled.contains(first.as_view()), kept > 0);
    }
}

/// `head(x^2)`, whose normalization callback keeps the function on the first
/// call after this constructor and gives 7 on the second. Resetting the
/// returned call counter restarts that sequence.
fn delayed_callback(head: &str) -> (Atom, Arc<AtomicUsize>) {
    let calls = Arc::new(AtomicUsize::new(0));
    let observed = Arc::clone(&calls);
    let head = symbol!(&format!("bmhv_settled_test::{head}"); Scalar; norm = move |_, output| {
        if observed.fetch_add(1, Ordering::Relaxed) == 1 {
            **output = Atom::num(7);
        }
    });
    let value = FunctionBuilder::new(head)
        .add_arg(scalar_var("delayed_x", 0).pow(2))
        .finish();
    calls.store(0, Ordering::Relaxed);
    (value, calls)
}

/// [`delayed_callback`] for a single run.
fn delayed_scalar(head: &str) -> Atom {
    delayed_callback(head).0
}

#[test]
fn summands_with_normalization_callbacks_are_never_settled() {
    test_support::test_initialize();
    let sp = spaces();
    let settled_terms = settled_sum("callback", 4);
    // Every pass rebuilds `f(x^2)` through its power. The first one leaves it
    // unchanged; the embedding contraction brings about the second one, which
    // must evaluate it again to see it normalize to 7.
    let tensor = |head: &str| {
        let active = embedding(Bar, "a", "x") * embedding(Bar, "a", "y") * metric(Bar, "x", "y");
        let tensor =
            SymbolicTensor::infer(Atom::sum(&settled_terms) + delayed_scalar(head) + active)
                .unwrap();
        assert!(!tensor.normalization_is_intrinsic());
        tensor
    };
    let expected = Atom::sum(&settled_terms) + Atom::num(4) + Atom::num(7);

    let reduced = tensor("algebra")
        .simplify_algebra(&bmhv_settings())
        .unwrap();
    assert_eq!(reduced.reduction_status(), ReductionStatus::Complete);
    let reference = uncached_fixed_point(&tensor("algebra_reference"), reduce_rules())
        .simplify_algebra(&bmhv_settings())
        .unwrap();
    assert_same(reduced.expression(), reference.expression());
    assert_same(reduced.expression(), &expected);

    let projected = sp.physical_projection(&tensor("projection")).unwrap();
    let reference = sp
        .physical_projection(&uncached_fixed_point(
            &tensor("projection_reference"),
            reduce_rules(),
        ))
        .unwrap();
    assert_same(projected.expression(), reference.expression());
    assert_same(projected.expression(), &native(&expected));

    // One pass at a time: no summand of such a tensor enters the cache, and
    // entries from an intrinsic tensor are not reused for it.
    let settings = bmhv_settings();
    let mut settled = SettledSummands::default();
    sp.tensor_step(&tensor("step"), &settings, None, &mut settled)
        .unwrap();
    assert!(settled.terms.is_empty());
    let intrinsic = SymbolicTensor::infer(Atom::sum(&settled_terms)).unwrap();
    sp.tensor_step(&intrinsic, &settings, None, &mut settled)
        .unwrap();
    assert_eq!(settled.terms.len(), settled_terms.len());
    reset_summand_counters();
    sp.tensor_step(&tensor("mixed_step"), &settings, None, &mut settled)
        .unwrap();
    // Such a tensor takes one pass over the whole expression.
    assert_eq!(summand_counters(), (0, 0));
    assert_eq!(settled.terms.len(), settled_terms.len());
}

#[test]
fn callbacks_within_the_index_of_a_hidden_slot_are_never_settled() {
    test_support::test_initialize();
    let sp = spaces();
    let settled_terms = settled_sum("hidden", 2);
    // Scalar metadata hides a slot whose index is no tensor index. The
    // interface treats that index as opaque, but every pass rebuilds it.
    let opaque = symbol!("bmhv_settled_test::opaque"; Scalar);
    let hidden = |index: Atom| {
        FunctionBuilder::new(opaque)
            .add_arg(sp.slot(Bar, index))
            .finish()
    };
    let tensor = |head: &str| {
        let active = embedding(Bar, "a", "x") * embedding(Bar, "a", "y") * metric(Bar, "x", "y");
        let summand = hidden(delayed_scalar(head));
        let tensor = SymbolicTensor::infer(Atom::sum(&settled_terms) + summand + active).unwrap();
        assert!(tensor.normalization_is_intrinsic());
        tensor
    };
    let reduced = sp
        .apply_tensor_rules(&tensor("hidden"), reduce_rules())
        .unwrap();
    let reference = uncached_fixed_point(&tensor("hidden_reference"), reduce_rules());
    assert_same(reduced.expression(), reference.expression());
    assert!(
        reduced
            .expression()
            .contains(hidden(Atom::num(7)).as_view())
    );
}

/// Check that one [`BmhvSpaces::tensor_step`] on `input` runs the normalization
/// callbacks counted by `calls` in the order of one
/// [`BmhvSpaces::tensor_rule_pass`] over the whole expression, which gives
/// `expected`, and settles none of its summands.
fn assert_step_keeps_callback_order(
    input: Atom,
    calls: &AtomicUsize,
    intrinsic: bool,
    expected: &Atom,
) {
    let sp = spaces();
    let tensor = SymbolicTensor::infer(input).unwrap();
    assert_eq!(tensor.normalization_is_intrinsic(), intrinsic);

    let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([&tensor]);
    let free = sp.free_full_slots(&tensor);
    let labels = SplitLabels::new(&dummies, &free);
    calls.store(0, Ordering::Relaxed);
    let separated = RefCell::new(SeparatedDummies::of(&tensor));
    let whole = sp.tensor_rule_pass(
        tensor.expression.as_view(),
        &labels,
        &separated,
        reduce_rules(),
        None,
    );
    assert_eq!(&whole, expected);

    let mut settled = SettledSummands::default();
    calls.store(0, Ordering::Relaxed);
    let step = sp
        .tensor_step(&tensor, &bmhv_settings(), None, &mut settled)
        .unwrap();
    assert_eq!(step.expression(), &whole);
    assert!(settled.terms.is_empty());
}

#[test]
fn normalization_callbacks_run_in_whole_expression_order() {
    test_support::test_initialize();
    // The pass over the whole sum rebuilds the base of `F^2` at once and
    // normalizes `a*F` only after the traversal, so `a*F` sees the second call.
    // One pass per summand would give `a*F + 49` instead.
    let (delayed, calls) = delayed_callback("ordered");
    let coefficient = scalar_var("ordered_a", 0);
    let input = &coefficient * &delayed + delayed.pow(2);
    let expected = &coefficient * Atom::num(7) + delayed.pow(2);
    assert_step_keeps_callback_order(input, &calls, false, &expected);
}

#[test]
fn hidden_slot_callbacks_run_in_whole_expression_order() {
    test_support::test_initialize();
    let sp = spaces();
    // As above, with the callback in the index of a slot that scalar metadata
    // hides from the check of the whole tensor. The settled summand comes
    // along to show that a single inadmissible one decides for the whole sum.
    let opaque = symbol!("bmhv_settled_test::opaque"; Scalar);
    let hidden = |index: Atom| {
        FunctionBuilder::new(opaque)
            .add_arg(sp.slot(Bar, index))
            .finish()
    };
    let (delayed, calls) = delayed_callback("hidden_ordered");
    let coefficient = scalar_var("hidden_ordered_a", 0);
    let settled_term = Atom::sum(settled_sum("hidden_ordered", 1));
    let power = hidden(delayed.clone()).pow(2);
    let input = &settled_term + &coefficient * hidden(delayed) + &power;
    let expected = &settled_term + &coefficient * hidden(Atom::num(7)) + &power;
    assert_step_keeps_callback_order(input, &calls, true, &expected);
}

#[test]
fn constants_and_variables_with_hooks_are_settled() {
    test_support::test_initialize();
    let sp = spaces();
    let calls = Arc::new(AtomicUsize::new(0));
    let observed = Arc::clone(&calls);
    let hooked = symbol!("bmhv_settled_test::hooked_variable"; Scalar; norm = move |_, output| {
        observed.fetch_add(1, Ordering::Relaxed);
        **output = Atom::num(7);
    });
    for constant in [Symbol::PI, Symbol::E] {
        assert!(constant.get_evaluation_info().is_some());
    }
    assert!(hooked.get_normalization_function().is_some());

    let variables = [Symbol::PI, Symbol::E, hooked];
    let settled_terms: Vec<Atom> = settled_sum("variables", variables.len())
        .into_iter()
        .zip(variables)
        .map(|(term, variable)| Atom::var(variable) * term)
        .collect();
    for term in &settled_terms {
        assert!(SettledSummands::admits(term.as_view()), "{term}");
    }
    let active = embedding(Bar, "a", "x") * embedding(Bar, "a", "y") * metric(Bar, "x", "y");
    let expected = Atom::sum(&settled_terms) + Atom::num(4);
    let tensor = SymbolicTensor::infer(Atom::sum(&settled_terms) + active).unwrap();
    let reference = uncached_fixed_point(&tensor, reduce_rules());

    // The first pass settles every summand and the later ones reuse it.
    let settings = bmhv_settings();
    let mut settled = SettledSummands::default();
    reset_summand_counters();
    let stepped = tensor_steps(&tensor, &settings, None, &mut settled);
    assert!(summand_counters().1 >= settled_terms.len());
    for term in &settled_terms {
        assert!(settled.contains(term.as_view()), "{term}");
    }
    assert_eq!(stepped, reference);

    reset_summand_counters();
    let reduced = sp.apply_tensor_rules(&tensor, reduce_rules()).unwrap();
    assert!(summand_counters().1 >= settled_terms.len());
    assert_eq!(reduced, reference);

    let simplified = tensor.simplify_algebra(&settings).unwrap();
    assert_eq!(simplified.reduction_status(), ReductionStatus::Complete);
    assert_same(simplified.expression(), &expected);
    // Symbolica normalizes variables without running their hook.
    assert_eq!(calls.load(Ordering::Relaxed), 0);
}
