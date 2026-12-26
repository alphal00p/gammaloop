//! The restoring counterterm at order 1 on the frozen order data:
//! `b DeltaS^(1) = -X_1` with (N1)-(N4) on the oracle's `Q`. Every expected
//! number comes from the oracle's run fixture at test time (the check details:
//! unknowns, allowed, ranks, the rows of every condition; the results: the
//! non-zero `r_alpha` and the existence conditions with their classes).

mod matching_support;

use feynkit_renorm::{
    brst::Brst,
    matching::{FunctionalData, OrderContext},
    spec::Model,
    st_solve::{Mode, StError, solve_restoring, standard_normalisation},
};
use matching_support::*;

const RUN1: &str = "runs/sm_one_family.json.gz";

/// `"Q29[G gh_B src_G] (testable in ['G G gh_B', ...])"` -> name and classes.
fn existence_entry(text: &str) -> (String, Vec<Vec<String>>) {
    let (name, rest) = text
        .split_once(" (testable in [")
        .expect("an existence entry");
    let inner = rest.trim_end_matches("])");
    let classes = inner
        .split(", ")
        .filter(|s| !s.is_empty())
        .map(|s| s.trim_matches('\'').split(' ').map(str::to_owned).collect())
        .collect();
    (name.to_owned(), classes)
}

#[test]
#[ignore = "slow (the one-family restoring solve with its reconstruction and verification)"]
fn one_family_restoring_counterterm_equals_the_oracle() {
    let model = Model::builtin("sm_one_family").unwrap();
    let q = oracle_basis(&model, "bases/sm_one_family_counterterm_Q.json.gz");
    let n = oracle_basis(&model, "bases/sm_one_family_breaking_N.json.gz");
    let ctx = OrderContext::new(&model, 1, q, Some(n), None).unwrap();
    let (_, x) = order_data(&model, "golden/sm_one_family_order_data.json.gz");
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, None, Some(x)).unwrap();
    let res = solve_restoring(&ctx, &data, None, None, 6).unwrap();
    // "<unknowns> unknowns, <allowed> allowed by the normalisation, rank <r>; rank of b on Q <r_all>"
    let ints = integers(&check_detail(RUN1, "restoring counterterm unique"));
    assert_eq!(
        vec![
            res.unknowns as i64,
            res.allowed as i64,
            res.rank_allowed as i64,
            res.rank_all as i64
        ],
        ints
    );
    assert!(res.unique());
    // the conditions: rows, applied, fixed, never relaxed
    let run = run_results(RUN1);
    let norm = run["normalisation"].as_array().unwrap();
    assert_eq!(res.conditions.len(), norm.len());
    for (ours, theirs) in res.conditions.iter().zip(norm) {
        assert_eq!(ours.name, theirs["name"].as_str().unwrap());
        assert_eq!(
            ours.rows as u64,
            theirs["rows"].as_u64().unwrap(),
            "{}",
            ours.name
        );
        assert_eq!(
            ours.fixed as u64,
            theirs["fixed"].as_u64().unwrap(),
            "{}",
            ours.name
        );
        assert_eq!(
            ours.applied.len(),
            theirs["applied"].as_array().unwrap().len(),
            "{}",
            ours.name
        );
        assert_eq!(ours.relaxed, theirs["relaxed"].as_bool().unwrap());
    }
    assert_eq!(
        res.conditions.iter().map(|c| c.fixed).sum::<usize>(),
        res.closed()
    );
    // the existence conditions, by name and class
    let ex: Vec<(String, Vec<Vec<String>>)> = run["existence"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| existence_entry(e.as_str().unwrap()))
        .collect();
    assert_eq!(res.existence_total, ex.len());
    assert_eq!(res.existence.len(), ex.len());
    for ((name, classes), (tn, tc)) in res.existence.iter().zip(&ex) {
        assert_eq!(name, tn);
        let mut a = classes.clone();
        let mut b = tc.clone();
        a.sort();
        b.sort();
        assert_eq!(a, b, "{name}");
    }
    // every r_alpha (39 non-zero in the oracle's run)
    let bad = mismatches(
        &ctx.space,
        &res.coefficients,
        run["restoring"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "r_alpha: {bad:#?}");
    assert_eq!(
        res.nonzero().len(),
        run["restoring"].as_object().unwrap().len()
    );
    // the frozen store: DeltaS1 and bd_DeltaS1, equal as values
    let ds = res.functional(&ctx).unwrap();
    let store = "golden/sm_one_family_store.json.gz";
    assert!(
        equal_value(&model, &ds, &stored_unit(&model, store, "DeltaS1", 0)),
        "DeltaS1"
    );
    assert!(
        equal_value(
            &model,
            &bd(&model, &ds),
            &stored_unit(&model, store, "bd_DeltaS1", 0)
        ),
        "bd_DeltaS1"
    );
}

/// An anomalous breaking (`X` with a component outside `b(span Q)`) is
/// refused with the anomaly analysis, not solved.
#[test]
#[ignore = "slow (the one-family restoring analysis)"]
fn an_anomalous_breaking_is_refused() {
    let model = Model::builtin("sm_one_family").unwrap();
    let q = oracle_basis(&model, "bases/sm_one_family_counterterm_Q.json.gz");
    let n = oracle_basis(&model, "bases/sm_one_family_breaking_N.json.gz");
    // the abelian-ghost operator N1[gh_B] alone: b-closed (one leg) and not b-exact
    let x = n.elements[0].functional.clone();
    let ctx = OrderContext::new(&model, 1, q, Some(n), None).unwrap();
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, None, Some(x)).unwrap();
    let norm = standard_normalisation(&model, Mode::Full, true).unwrap();
    let err = solve_restoring(&ctx, &data, Some(&norm), None, 6).unwrap_err();
    assert!(
        matches!(&err, StError::Anomaly(r) if r.anomalous()),
        "{err}"
    );
}

fn restoring_against_the_run(
    model: &Model,
    q_rel: &str,
    n_rel: &str,
    data_rel: &str,
    run_rel: &str,
    store: &str,
) {
    let q = oracle_basis(model, q_rel);
    let n = oracle_basis(model, n_rel);
    let ctx = OrderContext::new(model, 1, q, Some(n), None).unwrap();
    let (_, x) = order_data(model, data_rel);
    let brst = Brst::new(model);
    let data = FunctionalData::one_loop(&brst, None, Some(x)).unwrap();
    let res = solve_restoring(&ctx, &data, None, None, 6).unwrap();
    let ints = integers(&check_detail(run_rel, "restoring counterterm unique"));
    assert_eq!(
        vec![
            res.unknowns as i64,
            res.allowed as i64,
            res.rank_allowed as i64,
            res.rank_all as i64
        ],
        ints
    );
    assert!(res.unique());
    // "N1: 76/76, N2: 36/36, ..." (applied / rows) and the per-condition records
    let detail = check_detail(
        run_rel,
        "normalisation conditions applied without relaxation",
    );
    let counts = integers(&detail);
    let run = run_results(run_rel);
    let norm = run["normalisation"].as_array().unwrap();
    assert_eq!(res.conditions.len(), norm.len());
    for (k, (ours, theirs)) in res.conditions.iter().zip(norm).enumerate() {
        assert_eq!(ours.name, theirs["name"].as_str().unwrap());
        assert_eq!(
            ours.rows as u64,
            theirs["rows"].as_u64().unwrap(),
            "{}",
            ours.name
        );
        assert_eq!(
            ours.fixed as u64,
            theirs["fixed"].as_u64().unwrap(),
            "{}",
            ours.name
        );
        assert_eq!(
            ours.applied.len(),
            theirs["applied"].as_array().unwrap().len(),
            "{}",
            ours.name
        );
        assert!(!ours.relaxed && !theirs["relaxed"].as_bool().unwrap());
        // "N<k>: <applied>/<rows>"
        assert_eq!(
            &counts[3 * k..3 * k + 3],
            &[k as i64 + 1, ours.applied.len() as i64, ours.rows as i64]
        );
    }
    assert_eq!(
        res.conditions.iter().map(|c| c.fixed).sum::<usize>(),
        res.closed()
    );
    let ex: Vec<(String, Vec<Vec<String>>)> = run["existence"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| existence_entry(e.as_str().unwrap()))
        .collect();
    assert_eq!(
        (res.existence_total, res.existence.len()),
        (ex.len(), ex.len())
    );
    for ((name, classes), (tn, tc)) in res.existence.iter().zip(&ex) {
        assert_eq!(name, tn);
        let (mut a, mut b) = (classes.clone(), tc.clone());
        a.sort();
        b.sort();
        assert_eq!(a, b, "{name}");
    }
    let bad = mismatches(
        &ctx.space,
        &res.coefficients,
        run["restoring"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "r_alpha: {bad:#?}");
    assert_eq!(
        res.nonzero().len(),
        run["restoring"].as_object().unwrap().len()
    );
    let ds = res.functional(&ctx).unwrap();
    assert!(
        equal_value(model, &ds, &stored_unit(model, store, "DeltaS1", 0)),
        "DeltaS1"
    );
    assert!(
        equal_value(
            model,
            &bd(model, &ds),
            &stored_unit(model, store, "bd_DeltaS1", 0)
        ),
        "bd_DeltaS1"
    );
}

#[test]
#[ignore = "slow (the three-family restoring solve)"]
fn three_family_restoring_counterterm_equals_the_oracle() {
    let model = Model::builtin("sm").unwrap();
    restoring_against_the_run(
        &model,
        "bases/sm_counterterm_Q.json.gz",
        "bases_rows/n3.json.gz",
        "golden/sm_order_data.json.gz",
        "matching/sm_run.json.gz",
        "golden/sm_store.json.gz",
    );
}

/// The flavoured toy: (N1)-(N4) on the oracle's `Q` from the frozen `X_1`:
/// every count, existence condition and `r_alpha` equal to the oracle's run.
#[test]
fn toy_flavour_restoring_counterterm_equals_the_oracle() {
    let model = Model::builtin("toy_flavour").unwrap();
    let q = oracle_basis(&model, "bases/toy_flavour_counterterm_Q.json.gz");
    let ctx = OrderContext::new(&model, 1, q, None, None).unwrap();
    let (_, x) = order_data(&model, "golden/toy_flavour_order_data.json.gz");
    let brst = Brst::new(&model);
    let data = FunctionalData::one_loop(&brst, None, Some(x)).unwrap();
    let res = solve_restoring(&ctx, &data, None, None, 6).unwrap();
    let run_rel = "runs/toy_flavour.json.gz";
    let ints = integers(&check_detail(run_rel, "restoring counterterm unique"));
    assert_eq!(
        vec![
            res.unknowns as i64,
            res.allowed as i64,
            res.rank_allowed as i64,
            res.rank_all as i64
        ],
        ints
    );
    let run = run_results(run_rel);
    for (ours, theirs) in res
        .conditions
        .iter()
        .zip(run["normalisation"].as_array().unwrap())
    {
        assert_eq!(ours.name, theirs["name"].as_str().unwrap());
        assert_eq!(
            ours.rows as u64,
            theirs["rows"].as_u64().unwrap(),
            "{}",
            ours.name
        );
        assert_eq!(
            ours.fixed as u64,
            theirs["fixed"].as_u64().unwrap(),
            "{}",
            ours.name
        );
        assert_eq!(
            ours.applied.len(),
            theirs["applied"].as_array().unwrap().len()
        );
    }
    let ex: Vec<(String, Vec<Vec<String>>)> = run["existence"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| existence_entry(e.as_str().unwrap()))
        .collect();
    assert_eq!(res.existence.len(), ex.len());
    for ((name, classes), (tn, tc)) in res.existence.iter().zip(&ex) {
        assert_eq!(name, tn);
        let (mut a, mut b) = (classes.clone(), tc.clone());
        a.sort();
        b.sort();
        assert_eq!(a, b, "{name}");
    }
    let bad = mismatches(
        &ctx.space,
        &res.coefficients,
        run["restoring"].as_object().unwrap(),
    );
    assert!(bad.is_empty(), "r_alpha: {bad:#?}");
}
