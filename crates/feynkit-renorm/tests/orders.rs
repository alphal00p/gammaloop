//! The order-`l` matching (`orders`) against the oracle's
//! `test_matching_orders.py` on the same synthetic inputs (the exported
//! fixtures `orders/matching_chiral_qed.json.gz`,
//! `orders/matching_more.json.gz`: the inputs and the exact results of the
//! oracle), plus the refusals, the channel loop and the dimension-set rule.
//! Every expected number is read from a fixture; inputs built here are
//! synthetic.

mod orders_support;

use std::collections::BTreeMap;

use feynkit_renorm::matching::ClassData;
use feynkit_renorm::{
    brst::Brst,
    functional::{LocalFunctional, heads},
    matching::{FunctionalData, MatchingError, anomalous_dimensions, beta_functions, combine},
    orders::{
        self, FitOptions, KeyData, OrderError, TermBound, Verification, Verify, fit_classes,
        match_local, match_poles, pole_identity, quadratic_by_pole_order,
    },
    readout::{Readout, ReadoutError},
};
use orders_support::*;
use symbolica::atom::{Atom, AtomCore};

fn functional_map(
    model: &feynkit_renorm::spec::Model,
    v: &serde_json::Value,
) -> BTreeMap<u32, LocalFunctional> {
    v.as_object()
        .unwrap()
        .iter()
        .map(|(j, t)| (j.parse().unwrap(), oracle(model, t.as_str().unwrap())))
        .collect()
}

/// The order-2 data of the oracle's fixture: `C_1`, `C_2` (random on the
/// whole ghost-0 basis) and the quadratic pieces `S_1`, `S_2`.
fn order_two(
    model: &feynkit_renorm::spec::Model,
) -> (
    BTreeMap<u32, LocalFunctional>,
    BTreeMap<u32, LocalFunctional>,
) {
    let doc = qed_doc();
    (
        functional_map(model, &doc["input_counterterms"]),
        functional_map(model, &doc["quadratic_pieces"]),
    )
}

fn rational_s(s: &BTreeMap<u32, LocalFunctional>, j: u32) -> BTreeMap<String, LocalFunctional> {
    BTreeMap::from([("1".to_owned(), s[&j].clone())])
}

/// The skip of a verification, with its reason (recorded in the result).
fn blind() -> Verify {
    Verify::Skip("the test shows what a fit without the verification accepts".into())
}

#[test]
fn the_all_order_bases_of_chiral_qed_are_the_oracles() {
    let model = chiral_qed();
    let g0 = pinned_g0(&model);
    let names: Vec<String> = qed_doc()["ghost0_basis"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e["name"].as_str().unwrap().to_owned())
        .collect();
    let mut ours: Vec<String> = g0.iter().map(|e| e.name.clone()).collect();
    let mut theirs = names.clone();
    ours.sort();
    theirs.sort();
    assert_eq!(ours, theirs);
    let (g1, _) = pinned_g1(&model);
    assert!(g1.iter().any(|e| e.name.contains("~s")) && g1.iter().any(|e| e.evanescent));
}

#[test]
fn pole_orders_are_recovered_exactly() {
    // test_pole_orders_are_recovered_exactly, test_undetermined_constants_are_refused, test_single_pole_order
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let brst = Brst::new(&model);
    let g0 = pinned_g0(&model);
    let (c, s) = order_two(&model);
    let data = FunctionalData::new(&brst, 2, c.clone(), None, BTreeMap::new(), s.clone()).unwrap();
    let opts = FitOptions::default();
    let res = match_poles(&ctx, &data, &g0, None, &[], &opts).unwrap();
    let doc = qed_doc();
    for j in [1u32, 2] {
        let want = coefficients(&doc["result_coefficients"][j.to_string()]);
        assert_eq!(
            nonzero(res.poles[&j].coefficients()),
            want,
            "pole order {j}"
        );
        assert_eq!(res.poles[&j].channels.len(), 1, "no transcendental part");
        assert!(equal_value(
            &model,
            &res.functional(&ctx, j, "1").unwrap(),
            &c[&j]
        ));
    }
    let d = res.diagnostics.unwrap();
    assert!(!d.four_dimensional_b_closed && !d.spanned_by_directions);
    // the b_d-closedness of every hatted coefficient, against the zero test of its image
    let brst2 = Brst::new(&model);
    let (mut open, mut closed) = (0, 0);
    for (name, (_, flag)) in &res.evanescent {
        let e = g0.iter().find(|e| &e.name == name).unwrap();
        let img = LocalFunctional::integrate(
            brst2
                .b_d()
                .unwrap()
                .apply(model.fields(), e.functional.density())
                .unwrap(),
        )
        .unwrap();
        let zero = img.is_zero()
            || orders::certified_zero(&model, &img)
                .unwrap()
                .agreed()
                .unwrap();
        assert_eq!(flag.agreed(), Some(zero), "{name}");
        if zero { closed += 1 } else { open += 1 }
    }
    assert!(
        open > 0,
        "no hatted coefficient with a non-closed image ({closed} closed)"
    );
    let err = res.constants_result().unwrap_err();
    assert!(
        err.to_string()
            .contains("not spanned by the field and parameter directions"),
        "{err}"
    );
    // the dimension set: derived, recorded, decided
    let rec = res.dimensions.record("deltaS2");
    assert!(
        rec.decided && rec.fit == vec![6, 8] && rec.verification.len() >= 3,
        "{rec:?}"
    );
    assert_eq!(rec.status, "verified");
    assert_eq!(rec.verification_dimension(), Some(10));
    assert!(
        rec.bound_origin
            .starts_with("derived from the data's functionals"),
        "{rec:?}"
    );
    // one pole order only
    let double = match_poles(&ctx, &data, &g0, Some(&[2]), &[], &opts).unwrap();
    assert_eq!(double.poles.keys().copied().collect::<Vec<_>>(), vec![2]);
    assert_eq!(
        nonzero(double.poles[&2].coefficients()),
        coefficients(&doc["result_coefficients"]["2"])
    );
    let err = double.constants_result().unwrap_err();
    assert!(err.to_string().contains("simple pole"), "{err}");
    assert!(matches!(
        match_poles(&ctx, &data, &g0, Some(&[3]), &[], &opts),
        Err(OrderError::Invalid(_))
    ));
}

#[test]
#[ignore = "slow in the debug profile (over 60 s): run with --run-ignored, profile dev-optim"]
fn pole_identity_per_order_with_the_quadratic_pieces() {
    // test_pole_identity_per_order_with_the_quadratic_pieces, test_quadratic_pieces_without_the_loop_factor
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let brst = Brst::new(&model);
    let g0 = pinned_g0(&model);
    let (c, s) = order_two(&model);
    let data = FunctionalData::new(&brst, 2, c.clone(), None, BTreeMap::new(), s.clone()).unwrap();
    let opts = FitOptions::default();
    let res = match_poles(&ctx, &data, &g0, None, &[], &opts).unwrap();
    let fit1 = fit_classes(&ctx, 1).unwrap();
    for j in [1u32, 2] {
        let ok = pole_identity(
            &ctx,
            &res,
            &data,
            j,
            Some(&rational_s(&s, j)),
            &feynkit_renorm::orders::ClassSelection::Enumeration,
            2,
            &opts,
        )
        .unwrap();
        assert!(
            ok.holds() && ok.quadratic && ok.j == j,
            "j = {j}: {:?}",
            ok.failed
        );
        assert_eq!(ok.classes, fit1);
        assert!(ok.dimensions.len() >= 3 && ok.dimensions[..2] == [6, 8]);
        let bad = pole_identity(
            &ctx,
            &res,
            &data,
            j,
            None,
            &feynkit_renorm::orders::ClassSelection::Enumeration,
            2,
            &opts,
        )
        .unwrap();
        let mut expected: Vec<Vec<String>> = nonzero_classes(&model, &s[&j])
            .into_iter()
            .filter(|c| fit1.contains(c))
            .collect();
        expected.sort();
        assert!(!expected.is_empty(), "j = {j}");
        let mut failed = bad.failed.clone();
        failed.sort();
        assert_eq!(failed, expected, "j = {j}");
    }
    // S_j with the loop factor: quadratic_by_pole_order strips it; pi left is refused
    let pi2 = Atom::num(16) * Atom::var(symbolica::atom::Symbol::PI).pow(Atom::num(2));
    let lf = (Atom::num(1) / pi2.pow(Atom::num(2))).expand();
    let pieces: BTreeMap<i32, LocalFunctional> = [
        (-1, scale(&model, &s[&1], &lf)),
        (-2, scale(&model, &s[&2], &lf)),
        (0, scale(&model, &s[&1], &lf)),
    ]
    .into();
    let by_j = quadratic_by_pole_order(&ctx, &pieces).unwrap();
    assert_eq!(by_j.keys().copied().collect::<Vec<_>>(), vec![1, 2]);
    assert!(equal_value(&model, &by_j[&1], &s[&1]) && equal_value(&model, &by_j[&2], &s[&2]));
    assert!(matches!(
        quadratic_by_pole_order(&ctx, &[(-1, s[&1].clone())].into()),
        Err(OrderError::LoopFactor(_))
    ));
    let with_pi = BTreeMap::from([("1".to_owned(), pieces[&-1].clone())]);
    assert!(matches!(
        pole_identity(
            &ctx,
            &res,
            &data,
            1,
            Some(&with_pi),
            &feynkit_renorm::orders::ClassSelection::Enumeration,
            2,
            &opts
        ),
        Err(OrderError::LoopFactor(_))
    ));
    // an explicit d in S_j is refused by name (the d-expansion is not implemented)
    let d = Atom::var(heads().d);
    let with_d = BTreeMap::from([("1".to_owned(), scale(&model, &s[&1], &d))]);
    match pole_identity(
        &ctx,
        &res,
        &data,
        1,
        Some(&with_d),
        &feynkit_renorm::orders::ClassSelection::Enumeration,
        2,
        &opts,
    ) {
        Err(OrderError::ExplicitD { j: 1, pieces }) => {
            assert_eq!(pieces, vec!["S_1[1]".to_owned()])
        }
        other => panic!("{other:?}"),
    }
}

#[test]
#[ignore = "slow in the debug profile (over 60 s): run with --run-ignored, profile dev-optim"]
fn order_two_data_as_a_back_end_delivers_them() {
    // test_order_two_data_as_a_back_end_delivers_them: the units (-i)^(l-L) of the per-key data
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let brst = Brst::new(&model);
    let g0 = pinned_g0(&model);
    let (c, s) = order_two(&model);
    // one-loop graphs of order 2 (one order-1 vertex), ghost 0: a combination of the whole basis on the graded
    // supports of order 2 (the fixture's one-loop pole coefficients times e^2)
    let shifted: BTreeMap<String, feynkit_renorm::params::Polynomial> =
        coefficients(&qed_doc()["one_loop_coefficients"]["pole"])
            .into_iter()
            .map(|(n, p)| {
                (
                    n,
                    p.into_iter()
                        .map(|(e, c)| (e.iter().map(|x| x + 2).collect(), c))
                        .collect(),
                )
            })
            .collect();
    let g = combine(&ctx, &g0, &shifted).unwrap();
    let bd = |f: &LocalFunctional| {
        LocalFunctional::integrate(
            brst.b_d()
                .unwrap()
                .apply(model.fields(), f.density())
                .unwrap(),
        )
        .unwrap()
    };
    let tree: BTreeMap<u32, LocalFunctional> = [1u32, 2]
        .iter()
        .map(|j| (*j, sum(&[&bd(&c[j]), &s[j]])))
        .collect();
    let h = scale(&model, &tree[&1], &(Atom::num(2) / Atom::num(3)));
    let i = Atom::i();
    let times_i = |f: &LocalFunctional| scale(&model, f, &i);
    // pure one-loop graphs alone: C_1 = -G
    let alone = KeyData::new(
        2,
        BTreeMap::new(),
        BTreeMap::new(),
        false,
        [(1, [((0, 1), g.clone())].into())].into(),
    )
    .unwrap();
    let opts = FitOptions::default();
    let r = match_poles(&ctx, &alone, &g0, Some(&[1]), &[], &opts).unwrap();
    assert!(equal_value(
        &model,
        &r.functional(&ctx, 1, "1").unwrap(),
        &scale(&model, &g, &Atom::num(-1))
    ));
    // the class sums: i V_{C_j} (+ the one-loop graphs' G, -H entering as (-i) G and i H)
    let keys: BTreeMap<(i32, i32), LocalFunctional> = [
        (
            (0, 1),
            times_i(&sum(&[&c[&1], &g, &minus(&model, &tree[&1], &h)])),
        ),
        ((0, 2), times_i(&sum(&[&c[&2], &tree[&2]]))),
    ]
    .into();
    let lower = [(1u32, [((0, 1), minus(&model, &g, &h))].into())].into();
    let data = KeyData::new(2, keys, BTreeMap::new(), false, lower).unwrap();
    let res = match_poles(&ctx, &data, &g0, None, &[], &opts).unwrap();
    let doc = qed_doc();
    for j in [1u32, 2] {
        assert_eq!(
            nonzero(res.poles[&j].coefficients()),
            coefficients(&doc["result_coefficients"][j.to_string()])
        );
        assert!(
            res.poles[&j]
                .coefficients()
                .values()
                .flat_map(|p| p.values())
                .all(|v| v.im.is_zero())
        );
        assert!(
            pole_identity(
                &ctx,
                &res,
                &data,
                j,
                Some(&rational_s(&s, j)),
                &feynkit_renorm::orders::ClassSelection::Enumeration,
                2,
                &opts
            )
            .unwrap()
            .holds()
        );
        assert!(
            !pole_identity(
                &ctx,
                &res,
                &data,
                j,
                None,
                &feynkit_renorm::orders::ClassSelection::Enumeration,
                2,
                &opts
            )
            .unwrap()
            .holds()
        );
    }
    // match_local of the key (0, 2): the vertex function -C_2
    let local = match_local(
        &ctx,
        &data,
        &[Readout::kf(0, 2).unwrap()],
        &g0,
        &feynkit_renorm::orders::ClassSelection::Enumeration,
        &opts,
    )
    .unwrap();
    assert_eq!(
        nonzero(local.coefficients()),
        scaled(&coefficients(&doc["result_coefficients"]["2"]), -1)
    );
    // a step of another order refuses the data (units)
    let e = match_poles(&context(&model, 3), &data, &g0, Some(&[1]), &[], &opts).unwrap_err();
    assert!(
        matches!(
            e,
            OrderError::Matching(MatchingError::Units { data: 2, step: 3 })
        ),
        "{e}"
    );
    let one = FunctionalData::new(
        &brst,
        1,
        [(1, c[&1].clone())].into(),
        None,
        BTreeMap::new(),
        BTreeMap::new(),
    )
    .unwrap();
    assert!(matches!(
        match_poles(&ctx, &one, &g0, Some(&[1]), &[], &opts),
        Err(OrderError::Matching(MatchingError::Units {
            data: 1,
            step: 2
        }))
    ));
}

#[test]
fn match_local_recovers_ghost_one_combinations() {
    // test_match_local_recovers_ghost_one_combinations
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let (g1, _) = pinned_g1(&model);
    let classes = ghost_one_classes(&model);
    let doc = qed_doc();
    let keys = &doc["ghost1_keys"];
    let funcs: BTreeMap<(i32, i32), LocalFunctional> = keys
        .as_object()
        .unwrap()
        .iter()
        .map(|(rk, v)| {
            let (r, k) = rk.split_once(',').unwrap();
            (
                (r.parse().unwrap(), k.parse().unwrap()),
                oracle(&model, v["input_functional"].as_str().unwrap()),
            )
        })
        .collect();
    let amps = funcs
        .iter()
        .map(|(k, f)| (*k, amplitude(&model, f, 2)))
        .collect();
    let data = KeyData::new(2, amps, BTreeMap::new(), false, BTreeMap::new()).unwrap();
    let opts = FitOptions::default();
    for ((r, k), f) in &funcs {
        let m = match_local(
            &ctx,
            &data,
            &[Readout::kf(*r, *k).unwrap()],
            &g1,
            &feynkit_renorm::orders::ClassSelection::subset(&classes, "a test's named subset"),
            &opts,
        )
        .unwrap();
        let want = coefficients(&keys[format!("{r},{k}")]["result_coefficients"]);
        assert_eq!(nonzero(m.coefficients()), want, "({r}, {k})");
        assert!(m.monomials().is_empty());
        assert!(equal_value(&model, &m.functional(&ctx, "1").unwrap(), f));
    }
    // a sum of keys (a diagonal readout) is the sum
    let diag = match_local(
        &ctx,
        &data,
        &[Readout::kf(1, 1).unwrap(), Readout::kf(2, 2).unwrap()],
        &g1,
        &feynkit_renorm::orders::ClassSelection::subset(&classes, "a test's named subset"),
        &opts,
    )
    .unwrap();
    assert!(equal_value(
        &model,
        &diag.functional(&ctx, "1").unwrap(),
        &funcs[&(1, 1)]
    ));
    let both = match_local(
        &ctx,
        &data,
        &[Readout::kf(1, 1).unwrap(), Readout::kf(2, 1).unwrap()],
        &g1,
        &feynkit_renorm::orders::ClassSelection::subset(&classes, "a test's named subset"),
        &opts,
    )
    .unwrap();
    assert!(equal_value(
        &model,
        &both.functional(&ctx, "1").unwrap(),
        &sum(&[&funcs[&(1, 1)], &funcs[&(2, 1)]])
    ));
}

#[test]
fn match_local_reads_every_class_by_default() {
    // test_match_local_reads_every_class_by_default: data on a class the basis does not cover name it
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let (g1, full) = pinned_g1(&model);
    let doc = qed_doc();
    let f11 = oracle(
        &model,
        doc["ghost1_keys"]["1,1"]["input_functional"]
            .as_str()
            .unwrap(),
    );
    let target =
        feynkit_renorm::classes::canonical(&model, &["X", "gh_X", "P", "Pbar"].map(String::from));
    let extra = full
        .iter()
        .find(|e| e.classes.contains(&target) && e.evanescent)
        .expect("a hatted element of (X, gh_X, P, Pbar)");
    let data = KeyData::new(
        2,
        [(
            (1, 1),
            amplitude(&model, &sum(&[&f11, &extra.functional]), 2),
        )]
        .into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let opts = FitOptions::default();
    match match_local(
        &ctx,
        &data,
        &[Readout::kf(1, 1).unwrap()],
        &g1,
        &feynkit_renorm::orders::ClassSelection::Enumeration,
        &opts,
    ) {
        Err(OrderError::Matching(MatchingError::Orphan { classes, .. }))
        | Err(OrderError::Matching(MatchingError::NotInSpan { classes, .. })) => {
            assert_eq!(classes, vec![target])
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_verification_sees_an_operator_invisible_in_the_fit_dimensions() {
    // test_verification_sees_an_operator_invisible_in_the_fit_dimensions
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let (g1, _) = pinned_g1(&model);
    let classes = ghost_one_classes(&model);
    let doc = qed_doc();
    let four: Vec<_> = g1.iter().filter(|e| !e.evanescent).cloned().collect();
    let k11 = coefficients(&doc["ghost1_keys"]["1,1"]["input_coefficients"]);
    let base = combine(&ctx, &four, &k11).unwrap();
    let target = feynkit_renorm::classes::canonical(&model, &["X", "gh_X"].map(String::from));
    let hatted = g1
        .iter()
        .find(|e| e.evanescent && e.classes.contains(&target))
        .unwrap();
    let f = sum(&[&base, &hatted.functional]);
    let data = KeyData::new(
        2,
        [((1, 1), amplitude(&model, &f, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let blind_opts = FitOptions {
        fit_dimensions: vec![4],
        verify: blind(),
        ..FitOptions::default()
    };
    let blind = match_local(
        &ctx,
        &data,
        &[Readout::kf(1, 1).unwrap()],
        &four,
        &feynkit_renorm::orders::ClassSelection::subset(&classes, "a test's named subset"),
        &blind_opts,
    )
    .unwrap();
    let want: BTreeMap<_, _> = nonzero(&k11)
        .into_iter()
        .filter(|(n, _)| blind.coefficients().contains_key(n))
        .collect();
    assert_eq!(
        nonzero(blind.coefficients()),
        want,
        "the hatted part dropped silently without the verification"
    );
    let opts = FitOptions {
        fit_dimensions: vec![4],
        ..FitOptions::default()
    };
    match match_local(
        &ctx,
        &data,
        &[Readout::kf(1, 1).unwrap()],
        &four,
        &feynkit_renorm::orders::ClassSelection::subset(&classes, "a test's named subset"),
        &opts,
    ) {
        Err(OrderError::Matching(MatchingError::Verification { classes, .. })) => {
            assert_eq!(classes, vec![target])
        }
        other => panic!("{other:?}"),
    }
    // the whole basis in D = 4: the rows do not separate it
    let all = KeyData::new(
        2,
        [((1, 1), amplitude(&model, &f, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    assert!(matches!(
        match_local(
            &ctx,
            &all,
            &[Readout::kf(1, 1).unwrap()],
            &g1,
            &feynkit_renorm::orders::ClassSelection::subset(&classes, "a test's named subset"),
            &opts
        ),
        Err(OrderError::Matching(MatchingError::Kernel { .. }))
    ));
}

/// The table of the order-1 dimension rule: a component with a coefficient
/// polynomial in `D` that vanishes in some dimensions. At order 1 (fit in 6,
/// verification in 6, 8, 10) the last case was accepted silently; with the
/// derived set (up to `D = 14`) every case is decided (refused by the
/// verification, a blind fit recorded as not verified) or the set is refused by
/// name (degree 6 in `D`).
#[test]
#[ignore = "slow in the debug profile (over 60 s): run with --run-ignored, profile dev-optim"]
fn every_dimension_dependent_component_is_decided_or_refused_by_name() {
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let brst = Brst::new(&model);
    let g0 = pinned_g0(&model);
    let (c, _) = order_two(&model);
    let quartic = g0.iter().find(|e| e.name == "X_X_X_X_b1").unwrap();
    let target = quartic.classes.clone();
    let d = Atom::var(heads().d);
    let coupling = ctx.space.expression(
        &[(
            vec![6],
            feynkit_renorm::params::GaussianRational::real(rational("1")),
        )]
        .into(),
    );
    let factor = |zeros: &[i64]| {
        let mut a = coupling.clone();
        for z in zeros {
            a *= d.clone() - Atom::num(*z);
        }
        a.expand()
    };
    for zeros in [&[6][..], &[4], &[4, 6], &[6, 8], &[6, 8, 10]] {
        let hidden = scale(&model, &quartic.functional, &factor(zeros));
        let total = sum(&[&c[&1], &hidden]);
        let data = FunctionalData::new(
            &brst,
            2,
            [(1, total.clone())].into(),
            None,
            BTreeMap::new(),
            BTreeMap::new(),
        )
        .unwrap();
        let opts = FitOptions::default();
        // vanishing in 6, 8 and 10: rule 1 takes D up to 14 (the maximum) for the bound, the verified fit sees
        // the term in 12, 14 and is refused by name; the blind fit is recorded as not verified (never admissible)
        if zeros.len() == 3 {
            match match_poles(&ctx, &data, &g0, Some(&[1]), &[], &opts) {
                Err(OrderError::Matching(MatchingError::Verification {
                    classes,
                    dimensions,
                    ..
                })) => {
                    assert_eq!(classes, target, "zeros {zeros:?}");
                    assert!(dimensions.contains(&12), "{dimensions:?}");
                }
                other => panic!("zeros {zeros:?}: {other:?}"),
            }
            let o = FitOptions {
                verify: blind(),
                ..opts.clone()
            };
            match match_poles(&ctx, &data, &g0, Some(&[1]), &[], &o) {
                Ok(r) => {
                    assert!(r.dimensions.check.contains(&14), "{:?}", r.dimensions);
                    assert_eq!(r.dimensions.record("x").status, "fitted, not verified");
                }
                other => panic!("zeros {zeros:?} (blind): {other:?}"),
            }
            continue;
        }
        match match_poles(&ctx, &data, &g0, Some(&[1]), &[], &opts) {
            Err(OrderError::Matching(MatchingError::Verification { classes, .. })) => {
                assert_eq!(classes, target, "zeros {zeros:?}")
            }
            Err(OrderError::Matching(MatchingError::NotInSpan { classes, .. })) => {
                assert_eq!(classes, target, "zeros {zeros:?}")
            }
            Err(OrderError::DimensionBound { needed, hatted, .. }) => {
                assert!(hatted && needed > orders::MAX_DIMENSION, "zeros {zeros:?}")
            }
            other => panic!("zeros {zeros:?}: {other:?}"),
        }
    }
    // a coefficient of degree 6 in D needs dimensions above the stated bound: refused by name
    let hidden = scale(
        &model,
        &quartic.functional,
        &factor(&[6, 8, 10, 12, 14, 16]),
    );
    let total = sum(&[&c[&1], &hidden]);
    let data = FunctionalData::new(
        &brst,
        2,
        [(1, total.clone())].into(),
        None,
        BTreeMap::new(),
        BTreeMap::new(),
    )
    .unwrap();
    match match_poles(&ctx, &data, &g0, Some(&[1]), &[], &FitOptions::default()) {
        Err(OrderError::DimensionBound {
            h,
            t,
            hatted,
            bound,
            needed,
            ..
        }) => {
            assert!(t >= 6 && bound == orders::MAX_DIMENSION && hatted);
            assert_eq!(
                needed,
                orders::needed_dimension(&orders::FIT_DIMENSIONS, TermBound { h, t, hatted })
            );
            assert!(needed > bound);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_logarithm_is_refused_naming_the_classes() {
    // test_logarithm_is_refused
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let g0 = pinned_g0(&model);
    let (c, _) = order_two(&model);
    let xx: Vec<_> = g0
        .iter()
        .filter(|e| e.classes.len() == 1 && e.classes[0] == ["X", "X"])
        .cloned()
        .collect();
    let log = combine(
        &ctx,
        &xx,
        &[(
            "X_X_b1".to_owned(),
            [(
                vec![4],
                feynkit_renorm::params::GaussianRational::real(rational("1/3")),
            )]
            .into(),
        )]
        .into(),
    )
    .unwrap();
    let minus1 = |f: &LocalFunctional| amplitude(&model, &scale(&model, f, &Atom::num(-1)), 2);
    let data = KeyData::new(
        2,
        [((0, 1), minus1(&c[&1])), ((0, 2), minus1(&c[&2]))].into(),
        [(
            "logM".to_owned(),
            [((0, 1), amplitude(&model, &log, 2))].into(),
        )]
        .into(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let opts = FitOptions::default();
    for verify in [Verify::Yes, blind()] {
        let o = FitOptions {
            verify,
            ..opts.clone()
        };
        match match_poles(&ctx, &data, &g0, None, &[], &o) {
            Err(OrderError::Matching(MatchingError::Readout {
                source: ReadoutError::NonLocal { monomial, .. },
                classes,
                ..
            })) => {
                assert_eq!(monomial, "logM");
                assert_eq!(classes, vec![vec!["X".to_owned(), "X".to_owned()]]);
            }
            other => panic!("{other:?}"),
        }
        assert!(matches!(
            match_local(
                &ctx,
                &data,
                &[Readout::kf(0, 1).unwrap()],
                &g0,
                &feynkit_renorm::orders::ClassSelection::Enumeration,
                &o
            ),
            Err(OrderError::Matching(MatchingError::Readout { .. }))
        ));
    }
    // the same part at a key the readout does not sum is not read
    let m = match_local(
        &ctx,
        &data,
        &[Readout::kf(0, 2).unwrap()],
        &g0,
        &feynkit_renorm::orders::ClassSelection::Enumeration,
        &opts,
    )
    .unwrap();
    assert_eq!(
        nonzero(m.coefficients()),
        scaled(&coefficients(&qed_doc()["input_coefficients"]["2"]), -1)
    );
}

#[test]
fn zeta3_is_a_channel_from_three_loops() {
    // test_zeta3_is_a_channel_from_three_loops (fixture transcendental_channel)
    let model = chiral_qed();
    let ctx3 = context(&model, 3);
    let g0 = pinned_g0(&model);
    let t = &more_doc()["transcendental_channel"];
    let f = oracle(&model, t["input_functional"].as_str().unwrap());
    let z = oracle(&model, t["input_zeta3"].as_str().unwrap());
    let data = |order: u32| {
        KeyData::new(
            order,
            [((0, 1), amplitude(&model, &f, order))].into(),
            [(
                "zeta3".to_owned(),
                [((0, 1), amplitude(&model, &z, order))].into(),
            )]
            .into(),
            false,
            BTreeMap::new(),
        )
        .unwrap()
    };
    let opts = FitOptions::default();
    let m = match_local(
        &ctx3,
        &data(3),
        &[Readout::kf(0, 1).unwrap()],
        &g0,
        &feynkit_renorm::orders::ClassSelection::Enumeration,
        &opts,
    )
    .unwrap();
    assert_eq!(m.monomials(), vec!["zeta3".to_owned()]);
    assert_eq!(
        nonzero(m.coefficients()),
        coefficients(&t["result_coefficients"])
    );
    assert_eq!(
        nonzero(&m.channels["zeta3"]),
        coefficients(&t["result_zeta3"])
    );
    // the simple pole carries the channel too (C_1 = -pole)
    let p = match_poles(&ctx3, &data(3), &g0, Some(&[1]), &[], &opts).unwrap();
    assert_eq!(
        nonzero(&p.poles[&1].channels["zeta3"]),
        scaled(&coefficients(&t["result_zeta3"]), -1)
    );
    // at order 2 zeta3 is refused
    match match_local(
        &context(&model, 2),
        &data(2),
        &[Readout::kf(0, 1).unwrap()],
        &g0,
        &feynkit_renorm::orders::ClassSelection::Enumeration,
        &opts,
    ) {
        Err(OrderError::Matching(MatchingError::Readout {
            source: ReadoutError::NonLocal { monomial, .. },
            ..
        })) => {
            assert_eq!(monomial, "zeta3")
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_noninvariant_simple_pole_and_its_constants() {
    // test_noninvariant_four_dimensional_pole (fixture noninvariant_pole), test_invariant_simple_pole_gives_the_constants
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let brst = Brst::new(&model);
    let g0 = pinned_g0(&model);
    let n = &more_doc()["noninvariant_pole"];
    let c1 = oracle(&model, n["input_functional"].as_str().unwrap());
    let data = FunctionalData::new(
        &brst,
        2,
        [(1, c1.clone())].into(),
        None,
        BTreeMap::new(),
        BTreeMap::new(),
    )
    .unwrap();
    let opts = FitOptions::default();
    let plain = match_poles(&ctx, &data, &g0, Some(&[1]), &[], &opts).unwrap();
    let d = plain.diagnostics.unwrap();
    assert!(!d.four_dimensional_b_closed && !d.spanned_by_directions);
    assert!(plain.constants.is_none());
    let names: Vec<String> = n["noninvariant_elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap().to_owned())
        .collect();
    let split = match_poles(&ctx, &data, &g0, Some(&[1]), &names, &opts).unwrap();
    assert_eq!(
        nonzero(&split.noninvariant["1"]),
        coefficients(&n["result_noninvariant"])
    );
    let consts = &split.constants.as_ref().unwrap()["1"];
    for (name, text) in n["result_constants"].as_object().unwrap() {
        assert!(
            same_expression(&ctx, &consts[name], text.as_str().unwrap()),
            "{name}"
        );
    }
    assert!(split.unmatched_directions.is_empty());
    // naming a non-four-dimensional element is refused
    assert!(matches!(
        match_poles(&ctx, &data, &g0, Some(&[1]), &["X_X_e1".to_owned()], &opts),
        Err(OrderError::Invalid(_))
    ));
    // an invariant simple pole: spanned and closed, the constants read without naming any element; beta = 2 l delta p,
    // gamma = -l delta Z (inputs Z[X] = 2/5 e^4, d[e] = 3/2 e^5 chosen here)
    let dirs = ctx.directions().unwrap();
    let e4 = |q: (i64, i64)| {
        ctx.space.expression(
            &[(
                vec![4],
                feynkit_renorm::params::GaussianRational::real(rational(&format!(
                    "{}/{}",
                    q.0, q.1
                ))),
            )]
            .into(),
        )
    };
    let e5 = |q: (i64, i64)| {
        ctx.space.expression(
            &[(
                vec![5],
                feynkit_renorm::params::GaussianRational::real(rational(&format!(
                    "{}/{}",
                    q.0, q.1
                ))),
            )]
            .into(),
        )
    };
    let zx = dirs.iter().find(|d| d.name == "Z[X]").unwrap();
    let de = dirs.iter().find(|d| d.name == "d[e]").unwrap();
    let inv = sum(&[
        &scale(&model, &zx.functional, &(e4((2, 5)) / Atom::num(2))),
        &scale(&model, &de.functional, &e5((3, 2))),
    ]);
    let data = FunctionalData::new(
        &brst,
        2,
        [(1, inv.clone())].into(),
        None,
        BTreeMap::new(),
        BTreeMap::new(),
    )
    .unwrap();
    let res = match_poles(&ctx, &data, &g0, Some(&[1]), &[], &FitOptions::default()).unwrap();
    let d = res.diagnostics.unwrap();
    assert!(d.four_dimensional_b_closed && d.spanned_by_directions);
    let sr = res.constants_result().unwrap();
    assert!(same_poly_expr(&ctx, &sr.constants["Z[X]"], &e4((2, 5))));
    let beta = beta_functions(&sr, 2);
    let gamma = anomalous_dimensions(&sr, 2);
    assert!(same_poly_expr(
        &ctx,
        &beta["e"]["1"],
        &(e5((3, 2)) * Atom::num(4)).expand()
    ));
    assert!(same_poly_expr(
        &ctx,
        &gamma["X"]["1"],
        &(e4((2, 5)) * Atom::num(-2)).expand()
    ));
}

fn same_poly_expr(
    ctx: &feynkit_renorm::matching::OrderContext,
    p: &feynkit_renorm::params::Polynomial,
    a: &Atom,
) -> bool {
    (ctx.space.expression(p) - a).expand().is_zero()
}

#[test]
fn the_order_one_fits_refuse_what_they_cannot_do() {
    let model = chiral_qed();
    let brst = Brst::new(&model);
    assert!(
        feynkit_renorm::matching::OrderContext::new(&model, 0, Default::default(), None, None)
            .is_err()
    );
    let ctx2 = context(&model, 2);
    let (c, _) = order_two(&model);
    let data = FunctionalData::new(
        &brst,
        2,
        [(1, c[&1].clone())].into(),
        None,
        BTreeMap::new(),
        BTreeMap::new(),
    )
    .unwrap();
    assert!(matches!(
        feynkit_renorm::matching::match_singular(&ctx2, &data, &[6], &[8, 10], 6),
        Err(MatchingError::NotPorted(_))
    ));
    // the single-channel breaking fit at an order with a transcendental channel: data without the channel (and
    // no block) are read; data with it are refused by name (tests/orders_refusals.rs)
    let ctx3 = context(&model, 3);
    let x = FunctionalData::new(
        &brst,
        3,
        BTreeMap::new(),
        Some(c[&1].clone()),
        BTreeMap::new(),
        BTreeMap::new(),
    )
    .unwrap();
    let blocks = vec![];
    let fp = ctx3
        .fingerprinter(
            &feynkit_renorm::exact::PrimeField::standard(),
            4,
            feynkit_renorm::fingerprint::ISign::Plus,
        )
        .unwrap();
    assert!(
        feynkit_renorm::matching::data_rows(&ctx3, &x, &Readout::finite(), &fp, &blocks).is_ok()
    );
    // data that are only numbers need a declared bound (who, from what); a declaration below the data is refused
    let g0 = pinned_g0(&model);
    let numbers = Numbers(&data);
    match match_poles(
        &ctx2,
        &numbers,
        &g0,
        Some(&[1]),
        &[],
        &FitOptions::default(),
    ) {
        Err(OrderError::Bound { why, .. }) => assert!(why.contains("no bound"), "{why}"),
        other => panic!("{other:?}"),
    }
    let unattributed = FitOptions::declared(TermBound::default(), "", "");
    assert!(matches!(
        match_poles(&ctx2, &numbers, &g0, Some(&[1]), &[], &unattributed),
        Err(OrderError::Bound { .. })
    ));
    let d = Atom::var(heads().d);
    let hidden = (d.clone() - Atom::num(6)) * (d.clone() - Atom::num(8)) * (d - Atom::num(10));
    let planted = sum(&[&c[&1], &scale(&model, &c[&1], &hidden.expand())]);
    let pdata = FunctionalData::new(
        &brst,
        2,
        [(1, planted)].into(),
        None,
        BTreeMap::new(),
        BTreeMap::new(),
    )
    .unwrap();
    let low = FitOptions::declared(TermBound::default(), "the test", "nothing");
    match match_poles(&ctx2, &pdata, &g0, Some(&[1]), &[], &low) {
        Err(OrderError::Bound { why, .. }) => {
            assert!(why.contains("below the bound derived"), "{why}")
        }
        other => panic!("{other:?}"),
    }
    // a verification with no samples decides nothing
    let none = FitOptions {
        check_samples: 0,
        ..FitOptions::default()
    };
    assert!(matches!(
        match_poles(&ctx2, &data, &g0, Some(&[1]), &[], &none),
        Err(OrderError::Invalid(_))
    ));
    // match_poles is the order-l matching
    let ctx1 = context(&model, 1);
    assert!(matches!(
        match_poles(&ctx1, &data, &[], None, &[], &FitOptions::default()),
        Err(OrderError::Invalid(_))
    ));
}

#[test]
fn term_bounds_count_hatted_gammas_contractions_and_d() {
    let model = chiral_qed();
    let g0 = pinned_g0(&model);
    let b = TermBound::of_functionals(g0.iter().map(|e| &e.functional)).unwrap();
    // the basis of chiral QED is decided by the derived set
    let set =
        orders::DimensionSet::derive(&orders::FIT_DIMENSIONS, b, orders::MAX_DIMENSION, "basis")
            .unwrap();
    assert!(orders::decides(&set.all(), b) && !set.check.is_empty());
    let quartic = g0.iter().find(|e| e.name == "X_X_X_X_b1").unwrap();
    let d = Atom::var(heads().d);
    let cubic = scale(
        &model,
        &quartic.functional,
        &((d.clone() - Atom::num(6)) * (d.clone() - Atom::num(8)) * (d - Atom::num(10))),
    );
    let bq = TermBound::of_functional(&quartic.functional).unwrap();
    let bc = TermBound::of_functional(&cubic).unwrap();
    assert_eq!((bc.h, bc.t), (bq.h, bq.t + 3));
}

#[test]
fn the_fit_classes_include_the_classes_with_hatted_structures_only() {
    // test_fit_classes_include_the_classes_with_hatted_structures_only: the classes of the order-l fits are the leg
    // classes with full Dirac legs plus the classes whose all-order elements are all hatted (from the oracle's
    // exported all-order names)
    let sm = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let ctx = context(&sm, 2);
    let canon = |v: &serde_json::Value| -> Vec<String> {
        let c: Vec<String> = v
            .as_array()
            .unwrap()
            .iter()
            .map(|n| n.as_str().unwrap().to_owned())
            .collect();
        feynkit_renorm::classes::canonical(&sm, &c)
    };
    let four: std::collections::BTreeSet<Vec<String>> =
        feynkit_renorm::classes::leg_classes(&sm, 1, None, false, None)
            .unwrap()
            .into_iter()
            .map(|c| feynkit_renorm::classes::canonical(&sm, &c.fields))
            .collect();
    let fit: std::collections::BTreeSet<Vec<String>> =
        fit_classes(&ctx, 1).unwrap().into_iter().collect();
    assert!(four.is_subset(&fit));
    let names = json("names/sm_one_family_g1.json");
    let mut forms: BTreeMap<Vec<String>, std::collections::BTreeSet<String>> = BTreeMap::new();
    for e in names["names"].as_array().unwrap() {
        forms
            .entry(canon(&e["class"]))
            .or_default()
            .insert(e["form"].as_str().unwrap().to_owned());
    }
    let hatted_only: std::collections::BTreeSet<Vec<String>> = forms
        .iter()
        .filter(|(_, f)| !f.contains("b"))
        .map(|(c, _)| c.clone())
        .collect();
    assert!(!hatted_only.is_empty());
    let extra: std::collections::BTreeSet<Vec<String>> = fit.difference(&four).cloned().collect();
    assert_eq!(extra, hatted_only);
    let four0: Vec<Vec<String>> = feynkit_renorm::classes::leg_classes(&sm, 0, None, false, None)
        .unwrap()
        .into_iter()
        .map(|c| feynkit_renorm::classes::canonical(&sm, &c.fields))
        .collect();
    let fit0: std::collections::BTreeSet<Vec<String>> =
        fit_classes(&ctx, 0).unwrap().into_iter().collect();
    assert_eq!(
        fit0,
        four0.into_iter().collect::<std::collections::BTreeSet<_>>()
    );
}

/// Class data equal to `base` on every request of the fit (parametric rows)
/// and carrying an extra operator on any value the fit did not read (the
/// verification's fresh samples): an operator the fit's own samples miss.
struct SeenOnly<'b, 'm> {
    base: FunctionalData<'b, 'm>,
    extra: FunctionalData<'b, 'm>,
}

impl ClassData for SeenOnly<'_, '_> {
    fn has_key_text(&self) -> bool {
        false
    }

    fn order(&self) -> Option<u32> {
        self.base.order()
    }
    fn term_bound(
        &self,
        classes: &[Vec<String>],
    ) -> Result<Option<orders::DataBound>, MatchingError> {
        let b = |d: Option<orders::DataBound>| match d {
            Some(orders::DataBound::Derived(b)) => b,
            _ => panic!("functional data derive their bound"),
        };
        let x = b(self.base.term_bound(classes)?).max(b(self.extra.term_bound(classes)?));
        Ok(Some(orders::DataBound::Derived(x)))
    }
    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &feynkit_renorm::fingerprint::Fingerprinter,
        space: &feynkit_renorm::params::ParameterSpace,
        samples: &feynkit_renorm::fingerprint::Samples,
    ) -> Result<feynkit_renorm::params::ParametricMatrix, MatchingError> {
        self.base.parametric(readout, class, fp, space, samples)
    }
    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &feynkit_renorm::fingerprint::Fingerprinter,
        samples: &feynkit_renorm::fingerprint::Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        let a = self.base.values(readout, class, fp, samples)?;
        let b = self.extra.values(readout, class, fp, samples)?;
        Ok(a.iter()
            .zip(&b)
            .map(|(x, y)| fp.field().add(*x, *y))
            .collect())
    }
}

#[test]
fn the_verification_reads_samples_the_fit_has_not_seen() {
    // test_verification_reads_samples_the_fit_has_not_seen
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let brst = Brst::new(&model);
    let g0 = pinned_g0(&model);
    let (c, _) = order_two(&model);
    let xx = g0
        .iter()
        .find(|e| e.classes.len() == 1 && e.classes[0] == ["X", "X"])
        .unwrap();
    let mk = |f: &LocalFunctional| {
        FunctionalData::new(
            &brst,
            2,
            [(1, f.clone())].into(),
            None,
            BTreeMap::new(),
            BTreeMap::new(),
        )
        .unwrap()
    };
    let data = SeenOnly {
        base: mk(&c[&1]),
        extra: mk(&xx.functional),
    };
    let opts = FitOptions::default();
    let unverified = match_poles(
        &ctx,
        &data,
        &g0,
        Some(&[1]),
        &[],
        &FitOptions {
            verify: blind(),
            ..opts.clone()
        },
    )
    .unwrap();
    assert!(equal_value(
        &model,
        &unverified.functional(&ctx, 1, "1").unwrap(),
        &c[&1]
    ));
    assert!(matches!(
        unverified.dimensions.verification,
        Verification::Skipped(_)
    ));
    let rec = unverified.dimensions.record("deltaS2");
    assert!(
        rec.status == "fitted, not verified"
            && rec.skip_reason.is_some()
            && rec.verification_dimension().is_none()
            && rec.bound_origin.starts_with("derived"),
        "{rec:?}"
    );
    match match_poles(&ctx, &data, &g0, Some(&[1]), &[], &opts) {
        Err(OrderError::Matching(MatchingError::Verification { classes, .. })) => {
            assert_eq!(classes, vec![vec!["X".to_owned(), "X".to_owned()]])
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_dimension_record_for_the_store_header() {
    let set = orders::DimensionSet::derive(
        &orders::FIT_DIMENSIONS,
        TermBound {
            h: 0,
            t: 3,
            hatted: false,
        },
        orders::MAX_DIMENSION,
        "x",
    )
    .unwrap();
    assert_eq!(set.fit, orders::FIT_DIMENSIONS.to_vec());
    // (0, 3) without a hatted object: 6, 8 and the verification 10, 12 decide it (D = 4 not needed)
    assert_eq!(set.check, vec![10, 12], "{set:?}");
    let j = set.record("deltaS2").to_json().to_serde();
    assert_eq!(j["what"], "deltaS2");
    assert_eq!(j["status"], "fitted, not verified");
    assert_eq!(j["skip_reason"], "no verification run");
    assert_eq!(j["bound_origin"], "not recorded");
    assert_eq!(j["decided"], true);
    assert_eq!(j["t"], 3);
    // rule 2: a fit in every dimension of the engine leaves no verification dimension above it, only D = 4 below
    let all = orders::DimensionSet::derive(
        &[6, 8, 10, 12, 14],
        TermBound::default(),
        orders::MAX_DIMENSION,
        "x",
    )
    .unwrap();
    assert_eq!(all.check, vec![4]);
    // a bound beyond every set of the engine is refused by name
    assert!(matches!(
        orders::DimensionSet::derive(
            &orders::FIT_DIMENSIONS,
            TermBound {
                h: 0,
                t: 6,
                hatted: false,
            },
            orders::MAX_DIMENSION,
            "x"
        ),
        Err(OrderError::DimensionBound {
            needed: 16,
            bound: 14,
            ..
        })
    ));
}

/// Class data that are only numbers: the values of another provider without
/// its bound.
struct Numbers<'a>(&'a dyn ClassData);

impl ClassData for Numbers<'_> {
    fn has_key_text(&self) -> bool {
        false
    }

    fn order(&self) -> Option<u32> {
        self.0.order()
    }
    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &feynkit_renorm::fingerprint::Fingerprinter,
        space: &feynkit_renorm::params::ParameterSpace,
        samples: &feynkit_renorm::fingerprint::Samples,
    ) -> Result<feynkit_renorm::params::ParametricMatrix, MatchingError> {
        self.0.parametric(readout, class, fp, space, samples)
    }
    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &feynkit_renorm::fingerprint::Fingerprinter,
        samples: &feynkit_renorm::fingerprint::Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        self.0.values(readout, class, fp, samples)
    }
}
