//! The restoring solve inside the order loop: `DeltaS^(L)` from `X_L` by the
//! port's restoring solve (`b DeltaS = -X` in `D = 4` with the normalisation
//! conditions), on the frozen order data of the flavoured toy: the loop's
//! answer equals the oracle run's `r_alpha`; planted errors in the solve's
//! input are refused by name (a diagonal key without a fit, a normalisation
//! that leaves a kernel, a lower store of another target before anything is
//! solved). On chiral QED (bases computed by the crate) at orders 1 and 2: a
//! restorable breaking `X = -c b(Q_k)` is solved uniquely in the units of the
//! order, and a breaking with the one-leg abelian-ghost operator added (not
//! `b`-exact) is refused as such.

mod matching_support;
mod orders_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    functional::LocalFunctional,
    matching::OrderContext,
    mu_ladder::order_l::solve_order,
    order_loop::{restoring_input, restoring_solve},
    orders::{ClassSelection, KeyData},
    remainders::BstarError,
    spec::Model,
    st_solve::{Mode, Normalisation},
    store::OrderStore,
};
use matching_support::*;

const DATA: &str = "golden/toy_flavour_order_data.json.gz";
const RUN: &str = "runs/toy_flavour.json.gz";

fn toy() -> (&'static Model, OrderContext<'static>) {
    let model: &'static Model = Box::leak(Box::new(Model::builtin("toy_flavour").unwrap()));
    let q = oracle_basis(model, "bases/toy_flavour_counterterm_Q.json.gz");
    let ctx = OrderContext::new(model, 1, q, None, None).unwrap();
    (model, ctx)
}

/// The loop's restoring solve on the frozen `X_1` equals the oracle's run
/// (every non-zero `r_alpha`, the count of non-zero coefficients, strict
/// normalisation); `X_1` handed through [`restoring_input`] from the diagonal
/// key `(1, 1)` (no lower counterterm: the tree side is zero) is the same
/// functional.
#[test]
fn the_loops_restoring_solve_equals_the_oracle_run() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/order_loop_solve.rs:the_loops_restoring_solve_equals_the_oracle_run",
        || {
            the_loops_restoring_solve_equals_the_oracle_run_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `the_loops_restoring_solve_equals_the_oracle_run`, inside its not-carried scope (a non-closing entry).
fn the_loops_restoring_solve_equals_the_oracle_run_body() {
    let (model, ctx) = toy();
    let (_, x) = order_data(model, DATA);
    let lower = OrderStore::new(model.name(), 2).unwrap();
    let c1 = BTreeMap::from([((1u32, 1u32), x.clone())]);
    let xin = restoring_input(&ctx, &lower, &c1, &BTreeMap::new()).unwrap();
    assert!(equal_value(model, &xin, &x), "X_1 through restoring_input");
    let rs = restoring_solve(&ctx, &xin, None, 6).unwrap();
    assert!(rs.result.unique() && rs.result.flag().is_none());
    let run = run_results(RUN);
    let theirs = run["restoring"].as_object().unwrap();
    let bad = mismatches(&ctx.space, &rs.result.coefficients, theirs);
    assert!(bad.is_empty(), "r_alpha: {bad:#?}");
    assert_eq!(rs.result.nonzero().len(), theirs.len());
    assert!(!rs.functional.is_zero());
}

/// Planted errors in the input of the solve, each refused by name.
#[test]
fn planted_errors_in_the_solves_input_are_refused_by_name() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/order_loop_solve.rs:planted_errors_in_the_solves_input_are_refused_by_name",
        || {
            planted_errors_in_the_solves_input_are_refused_by_name_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `planted_errors_in_the_solves_input_are_refused_by_name`, inside its not-carried scope (a
/// non-closing entry).
fn planted_errors_in_the_solves_input_are_refused_by_name_body() {
    let (model, ctx) = toy();
    let (_, x) = order_data(model, DATA);
    let lower = OrderStore::new(model.name(), 2).unwrap();
    // (1) the diagonal key (1, 1) without a fit: never read as zero
    let err = restoring_input(&ctx, &lower, &BTreeMap::new(), &BTreeMap::new())
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("diagonal keys [(1, 1)]") && err.contains("never zero"),
        "{err}"
    );
    // (3) a normalisation without conditions leaves the closed directions: refused
    let none = Normalisation {
        conditions: Vec::new(),
        mode: Mode::Full,
        fallback: false,
    };
    let err = restoring_solve(&ctx, &x, Some(&none), 6)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("order 1, the restoring solve") && err.contains("unique"),
        "{err}"
    );
    // (4) a lower store of another target: refused before any fit, read-off or solve (the closer is
    // crate-private: the synthetic door admits the lower store first, as the run door does)
    let other = OrderStore::new(model.name(), 3).unwrap();
    let none = KeyData::new(1, BTreeMap::new(), BTreeMap::new(), true, BTreeMap::new()).unwrap();
    let all = ClassSelection::Enumeration;
    let err = solve_order(&ctx, &none, [&all, &all], &other, 2)
        .map(|_| ())
        .unwrap_err()
        .to_string();
    assert!(err.contains("wrong target"), "{err}");
}

/// Chiral QED at orders 1 and 2: the restorable breaking `X = -c b(Q_k)` (the
/// first element with a non-zero image) is solved by the loop uniquely, in the
/// units of the order; `X` plus the one-leg abelian-ghost breaking operator
/// (b-closed, not b-exact) is refused as a breaking outside `b(span Q)`.
#[test]
fn chiral_qed_restoring_at_orders_one_and_two_and_a_planted_anomaly() {
    use feynkit_renorm::{
        bases::{breaking_basis, counterterm_basis},
        exact::PrimeField,
        fingerprint::Fingerprinter,
        matching::Basis,
        params::GaussianRational,
    };
    let model = orders_support::chiral_qed();
    for order in [1u32, 2] {
        let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
        let q = Basis::from_operator_basis(&counterterm_basis(&model, &fp, order).unwrap());
        let n = Basis::from_operator_basis(&breaking_basis(&model, &fp, order).unwrap());
        let ctx = OrderContext::new(&model, order, q.clone(), Some(n.clone()), None).unwrap();
        let (qe, img) = q
            .elements
            .iter()
            .filter(|qe| !ctx.support(&qe.functional).unwrap().is_empty())
            .map(|qe| (qe, ctx.image("b", &qe.name, &qe.functional).unwrap()))
            .find(|(_, img)| !img.is_zero())
            .unwrap();
        let c = ctx.space.expression(
            &[(
                ctx.support(&qe.functional).unwrap()[0].clone(),
                GaussianRational::real(orders_support::rational("-1")),
            )]
            .into(),
        );
        let x = orders_support::scale(&model, &img, &c);
        // at L >= 2 without a given normalisation the loop applies the default (the one-loop rule
        // unchanged) and names it; the solution equals the one with that rule given explicitly
        let norm =
            feynkit_renorm::st_solve::standard_normalisation(&model, Mode::Full, true).unwrap();
        let given = (order >= 2).then_some(&norm);
        if order >= 2 {
            let d = restoring_solve(&ctx, &x, None, 6).unwrap();
            assert_eq!(
                d.normalisation_rule,
                feynkit_renorm::order_loop::d24_default_rule(order)
            );
            assert!(
                d.normalisation_rule.contains("(N1)-(N4) of the report, unchanged at order"),
                "{}",
                d.normalisation_rule
            );
            let e = restoring_solve(&ctx, &x, Some(&norm), 6).unwrap();
            assert_eq!(d.result.coefficients, e.result.coefficients);
            assert!(e.normalisation_rule.starts_with("given by the caller"));
        }
        let rs =
            restoring_solve(&ctx, &x, given, 6).unwrap_or_else(|e| panic!("order {order}: {e}"));
        assert!(
            rs.result.unique() && !rs.result.nonzero().is_empty(),
            "order {order}"
        );
        // planted: the one-leg abelian-ghost operator added
        let ghost = n
            .elements
            .iter()
            .find(|e| e.classes.len() == 1 && e.classes[0].len() == 1)
            .expect("a one-leg breaking operator");
        let planted = LocalFunctional::integrate(x.density() + ghost.functional.density()).unwrap();
        match restoring_solve(&ctx, &planted, given, 6) {
            Err(BstarError::Identity(m)) => assert!(
                m.contains("not b-exact") && m.contains(&format!("order {order}")),
                "{m}"
            ),
            other => panic!(
                "order {order}: {} not refused as not b-exact: {other:?}",
                ghost.name
            ),
        }
    }
}

/// The classes `b_d` couples ([`feynkit_renorm::order_loop::bd_couplings`],
/// chiral QED at order 2, all-order ghost-number-0 basis): every ghost-0
/// class of an image has the image's legs or one leg fewer (`b_d` replaces a
/// field by its variation), the photon two-point class reaches the photon
/// with its ghost; the partial closing refuses an order below its target
/// before reading anything.
#[test]
fn the_classes_b_d_couples_and_the_partial_closing_at_l_below_t() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/order_loop_solve.rs:the_classes_b_d_couples_and_the_partial_closing_at_l_below_t",
        || {
            the_classes_b_d_couples_and_the_partial_closing_at_l_below_t_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `the_classes_b_d_couples_and_the_partial_closing_at_l_below_t`, inside its not-carried scope (a
/// non-closing entry).
fn the_classes_b_d_couples_and_the_partial_closing_at_l_below_t_body() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    use feynkit_renorm::order_loop::{bd_couplings, partial_closing};
    let model = orders_support::chiral_qed();
    let ctx = orders_support::context(&model, 2);
    let couplings = bd_couplings(&ctx).unwrap();
    assert!(!couplings.is_empty());
    for (k1, k0s) in &couplings {
        for k0 in k0s {
            assert!(
                k1.len() == k0.len() || k1.len() == k0.len() + 1,
                "{k1:?} <- {k0:?}"
            );
        }
    }
    let gauge: Vec<String> = model
        .fields()
        .iter()
        .filter(|f| {
            f.ghost_number == 0 && !f.odd && !f.is_source() && !f.lorentz_slots().is_empty()
        })
        .map(|f| f.name.clone())
        .collect();
    assert!(!gauge.is_empty());
    assert!(
        couplings.iter().any(|(k1, k0s)| k1.len() == 2
            && k0s
                .iter()
                .any(|k0| k0.len() == 2 && k0.iter().all(|f| gauge.contains(f)))),
        "{couplings:?}"
    );
    let ctx1 = orders_support::context(&model, 1);
    let store = OrderStore::new(model.name(), 2).unwrap();
    let none = BTreeMap::new();
    let err = partial_closing(
        &ctx1,
        &store,
        &none,
        &none,
        &[],
        &[],
        &BTreeMap::new(),
        None,
        &couplings,
        2,
    )
    .unwrap_err()
    .to_string();
    assert!(err.contains("only the last order L = T"), "{err}");
}

/// The rank of the restoring solve on a subset of the ghost-number-1 classes
/// (chiral QED at order 2, the one-loop rule as the default): with every
/// class it is the number of unknowns (the solve is unique), with none the
/// normalisation's rank and every free unknown is fixed by all classes
/// together; a class's gain is what admitting it adds; a class named as
/// fixing an unknown alone does; the sufficient set reaches the full rank and
/// holds every indispensable class; a ghost-number-0 class is refused.
#[test]
fn the_rank_of_the_restoring_solve_on_the_admitted_classes() {
    use feynkit_renorm::{
        bases::{breaking_basis, counterterm_basis},
        exact::PrimeField,
        fingerprint::Fingerprinter,
        matching::Basis,
        st_solve::{restoring_rank_on_classes, standard_normalisation},
    };
    let model = orders_support::chiral_qed();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = Basis::from_operator_basis(&counterterm_basis(&model, &fp, 2).unwrap());
    let n = Basis::from_operator_basis(&breaking_basis(&model, &fp, 2).unwrap());
    let ctx = OrderContext::new(&model, 2, q, Some(n), None).unwrap();
    let norm = standard_normalisation(&model, Mode::Full, true).unwrap();
    let none = restoring_rank_on_classes(&ctx, &[], &norm, None).unwrap();
    let k = none.names.len();
    assert_eq!(none.rank_all, k, "the full solve is unique");
    assert_eq!(none.rank_admitted, none.rank_normalisation);
    assert!(none.rank_admitted < k && !none.unfixed.is_empty());
    assert!(none.unfixed.iter().all(|u| u.fixed_with_all));
    let all: Vec<Vec<String>> = none.classes.iter().map(|c| c.class.clone()).collect();
    let full = restoring_rank_on_classes(&ctx, &all, &norm, None).unwrap();
    assert_eq!(full.rank_admitted, k);
    assert!(full.unfixed.is_empty() && full.classes.iter().all(|c| c.gain == 0));
    let suff = restoring_rank_on_classes(&ctx, &none.sufficient, &norm, None).unwrap();
    assert_eq!(suff.rank_admitted, k);
    for c in none.classes.iter().filter(|c| c.indispensable) {
        assert!(none.sufficient.contains(&c.class), "{:?}", c.class);
    }
    let one = none.classes.iter().find(|c| c.gain > 0).unwrap();
    let r1 =
        restoring_rank_on_classes(&ctx, std::slice::from_ref(&one.class), &norm, None).unwrap();
    assert_eq!(r1.rank_admitted, none.rank_admitted + one.gain);
    if let Some(u) = none.unfixed.iter().find(|u| !u.fixed_by_one.is_empty()) {
        let r = restoring_rank_on_classes(&ctx, &u.fixed_by_one[..1], &norm, None).unwrap();
        assert!(r.unfixed.iter().all(|v| v.name != u.name), "{}", u.name);
    }
    let ghost0 = ctx.classes(0).unwrap().remove(0);
    let err = restoring_rank_on_classes(&ctx, &[ghost0], &norm, None).unwrap_err();
    assert!(
        err.to_string().contains("not a ghost-number-1 class"),
        "{err}"
    );
}
