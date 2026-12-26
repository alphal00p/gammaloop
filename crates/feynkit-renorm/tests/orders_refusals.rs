//! Controls of the order-l matching: the
//! order-2 breaking and restoring solve with the vertex units in their
//! verifications (and order 3 refused by name), planted dimension-dependent
//! terms at orders 1-3 refused by name with the bound derived from the data,
//! the transcendental channel in the verification, the constants and the pole
//! identity, the pole identity outside the fit dimensions and without inputs,
//! the count of hatted metrics, and the table of the dimension rule.

mod orders_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    bases::{breaking_basis, counterterm_basis},
    brst::Brst,
    exact::PrimeField,
    fields::Space,
    fingerprint::Fingerprinter,
    functional::{Density, LocalFunctional, Occurrence, fresh, heads},
    matching::{Basis, Element, FunctionalData, MatchingError, OrderContext, match_breaking},
    orders::{
        self, FitOptions, KeyData, OrderError, TermBound, decides, match_local, match_poles,
        pole_identity,
    },
    params::GaussianRational,
    readout::{Readout, ReadoutError},
    st_solve::solve_restoring,
};
use orders_support::*;
use symbolica::atom::{Atom, AtomCore};

/// The first monomial of the graded support of an element at the order of `ctx`.
fn coupling(ctx: &OrderContext, f: &LocalFunctional) -> Atom {
    let e = ctx.support(f).unwrap()[0].clone();
    ctx.space
        .expression(&[(e, GaussianRational::real(rational("1")))].into())
}

fn of_class(els: &[Element], class: &[&str]) -> Vec<Element> {
    let c: Vec<String> = class.iter().map(|s| (*s).to_owned()).collect();
    els.iter()
        .filter(|e| e.classes == vec![c.clone()])
        .cloned()
        .collect()
}

fn bd(model: &feynkit_renorm::spec::Model, f: &LocalFunctional) -> LocalFunctional {
    let brst = Brst::new(model);
    LocalFunctional::integrate(
        brst.b_d()
            .unwrap()
            .apply(model.fields(), f.density())
            .unwrap(),
    )
    .unwrap()
}

/// The breaking `X = c N_k` and the restorable breaking `X = -c b(Q_k)` at
/// orders 1, 2 and 3 (accepted, verified with the units `i^(l-1)`); at order 3
/// the same data with a `zeta3` channel are refused by name (a single-channel
/// fit does not read it and would drop it).
#[test]
fn breaking_and_restoring_with_the_vertex_units_at_orders_one_to_three() {
    let model = chiral_qed();
    let brst = Brst::new(&model);
    for order in [1u32, 2, 3] {
        let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
        let q = Basis::from_operator_basis(&counterterm_basis(&model, &fp, order).unwrap());
        let n = Basis::from_operator_basis(&breaking_basis(&model, &fp, order).unwrap());
        let ctx = OrderContext::new(&model, order, q.clone(), Some(n.clone()), None).unwrap();
        let e = n
            .elements
            .iter()
            .find(|e| !ctx.support(&e.functional).unwrap().is_empty())
            .unwrap();
        let x = scale(&model, &e.functional, &coupling(&ctx, &e.functional));
        let data = FunctionalData::new(
            &brst,
            order,
            BTreeMap::new(),
            Some(x.clone()),
            BTreeMap::new(),
            BTreeMap::new(),
        )
        .unwrap();
        let r = match_breaking(&ctx, &data, true, 6);
        let b = r.unwrap_or_else(|e| panic!("order {order}: {e}"));
        let polys = b.polynomials.unwrap();
        let nonzero: Vec<&String> = polys
            .iter()
            .filter(|(_, p)| !p.is_empty())
            .map(|(k, _)| k)
            .collect();
        assert_eq!(nonzero, vec![&e.name], "order {order}");
        // the same breaking with a zeta3 channel (key data): the single-channel fit refuses it by name
        let with_zeta3 = |f: &LocalFunctional| {
            let a = amplitude(&model, f, order);
            KeyData::new(
                order,
                BTreeMap::from([((1, 1), a.clone())]),
                BTreeMap::from([("zeta3".to_owned(), BTreeMap::from([((1, 1), a)]))]),
                true,
                BTreeMap::new(),
            )
            .unwrap()
        };
        if order == 3 {
            match match_breaking(&ctx, &with_zeta3(&x), true, 6) {
                Err(MatchingError::NotPorted(m)) => assert!(m.contains("\"zeta3\""), "{m}"),
                other => panic!("order 3: a zeta3 channel not refused: {:?}", other.err()),
            }
        }
        // restoring: X = -c b(Q_k) for the first element with a non-zero image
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
                GaussianRational::real(rational("-1")),
            )]
            .into(),
        );
        let xr = scale(&model, &img, &c);
        let data = FunctionalData::new(
            &brst,
            order,
            BTreeMap::new(),
            Some(xr.clone()),
            BTreeMap::new(),
            BTreeMap::new(),
        )
        .unwrap();
        let r = solve_restoring(&ctx, &data, None, None, 6);
        let s = r.unwrap_or_else(|e| panic!("order {order}: {e}"));
        assert!(s.unique(), "order {order}");
        assert!(!s.nonzero().is_empty(), "order {order}");
        if order == 3 {
            let e = solve_restoring(&ctx, &with_zeta3(&xr), None, None, 6)
                .unwrap_err()
                .to_string();
            assert!(e.contains("not ported") && e.contains("\"zeta3\""), "{e}");
        }
    }
}

fn subsets() -> Vec<Vec<i64>> {
    let base = [4i64, 6, 8, 10];
    (1u32..16)
        .map(|m| {
            base.iter()
                .enumerate()
                .filter(|(i, _)| m & (1 << i) != 0)
                .map(|(_, d)| *d)
                .collect()
        })
        .collect()
}

/// `3 c E + c prod_{z in Z} (d - z) E` (`E = X_X_X_X_b1`) for every non-empty
/// `Z` of `{4, 6, 8, 10}`: refused by name with the bound derived from the data
/// (never accepted), and a declaration below the data refused.
fn planted_at_order(order: u32) {
    let model = chiral_qed();
    let ctx = context(&model, order);
    let els = of_class(&pinned_g0(&model), &["X", "X", "X", "X"]);
    let b1 = els.iter().find(|e| e.name == "X_X_X_X_b1").unwrap();
    let cls = vec![vec!["X".to_owned(); 4]];
    let c = coupling(&ctx, &b1.functional);
    let d = Atom::var(heads().d);
    let base = scale(&model, &b1.functional, &(c.clone() * Atom::num(3)));
    for zeros in subsets() {
        let mut fac = c.clone();
        for z in &zeros {
            fac *= d.clone() - Atom::num(*z);
        }
        let total = sum(&[&base, &scale(&model, &b1.functional, &fac.expand())]);
        let data = KeyData::new(
            order,
            [((0, 1), amplitude(&model, &total, order))].into(),
            BTreeMap::new(),
            false,
            BTreeMap::new(),
        )
        .unwrap();
        let ro = [Readout::kf(0, 1).unwrap()];
        let r = match_local(
            &ctx,
            &data,
            &ro,
            &els,
            &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
            &FitOptions::default(),
        );
        match r {
            Err(OrderError::Matching(MatchingError::Verification { classes, .. }))
            | Err(OrderError::Matching(MatchingError::NotInSpan { classes, .. })) => {
                assert_eq!(classes, cls, "order {order} zeros {zeros:?}")
            }
            Err(OrderError::DimensionBound { t, needed, .. }) => {
                assert!(
                    t >= 2 && needed > orders::MAX_DIMENSION,
                    "order {order} zeros {zeros:?}"
                )
            }
            other => panic!("order {order} zeros {zeros:?}: {other:?}"),
        }
        let under = FitOptions::declared(TermBound::default(), "a caller", "nothing");
        assert!(
            matches!(
                match_local(
                    &ctx,
                    &data,
                    &ro,
                    &els,
                    &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
                    &under
                ),
                Err(OrderError::Bound { .. })
            ),
            "order {order} zeros {zeros:?}: a declaration below the data was accepted"
        );
    }
}

#[test]
fn planted_terms_are_refused_by_name_at_order_one() {
    planted_at_order(1);
}

#[test]
fn planted_terms_are_refused_by_name_at_order_two() {
    planted_at_order(2);
}

#[test]
fn planted_terms_are_refused_by_name_at_order_three() {
    planted_at_order(3);
}

/// `zeta3` at order 3: a plain part is kept, a part hidden in `(6, 8)` is
/// refused by the verification of the `zeta3` channel; misspelt channels refused.
#[test]
fn the_zeta3_channel_is_verified_and_unknown_channels_are_refused() {
    let model = chiral_qed();
    let ctx = context(&model, 3);
    // the fermion kinetic class: its elements hold no hatted object, so the hidden part below is decided
    let els = of_class(&pinned_g0(&model), &["P", "Pbar"]);
    let b1 = &els[0];
    assert!(
        !TermBound::of_functionals(els.iter().map(|e| &e.functional))
            .unwrap()
            .hatted
    );
    let cls = vec![vec!["P".to_owned(), "Pbar".to_owned()]];
    let c = coupling(&ctx, &b1.functional);
    let d = Atom::var(heads().d);
    let base = scale(&model, &b1.functional, &(c.clone() * Atom::num(3)));
    let zplain = scale(&model, &b1.functional, &(c.clone() * Atom::num(5)));
    // invisible in the fit dimensions 6, 8; decided (seen) in the verification dimension 10
    let hidden = (c * (d.clone() - Atom::num(6)) * (d - Atom::num(8))).expand();
    let zhidden = scale(&model, &b1.functional, &hidden);
    let mk = |z: &LocalFunctional| {
        KeyData::new(
            3,
            [((0, 1), amplitude(&model, &base, 3))].into(),
            [(
                "zeta3".to_owned(),
                [((0, 1), amplitude(&model, z, 3))].into(),
            )]
            .into(),
            false,
            BTreeMap::new(),
        )
        .unwrap()
    };
    let ro = [Readout::kf(0, 1).unwrap()];
    let ok = match_local(
        &ctx,
        &mk(&zplain),
        &ro,
        &els,
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        &FitOptions::default(),
    )
    .unwrap();
    assert_eq!(ok.monomials(), vec!["zeta3".to_owned()]);
    assert!(equal_value(
        &model,
        &ok.functional(&ctx, "zeta3").unwrap(),
        &zplain
    ));
    assert!(matches!(
        ok.functional(&ctx, "zeta_3"),
        Err(OrderError::Invalid(_))
    ));
    assert!(matches!(
        ok.functional(&context(&model, 2), "zeta3"),
        Err(OrderError::Invalid(_))
    ));
    match match_local(
        &ctx,
        &mk(&zhidden),
        &ro,
        &els,
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        &FitOptions::default(),
    ) {
        Err(OrderError::Matching(MatchingError::Verification { what, classes, .. })) => {
            assert!(what.contains("[channel zeta3]"), "{what}");
            assert_eq!(classes, cls);
        }
        other => panic!("{other:?}"),
    }
}

/// The first element of a class whose `b_d` image is non-zero and free of an
/// explicit `d` (a tree the pole identity can evaluate).
fn with_image<'a>(model: &feynkit_renorm::spec::Model, els: &'a [Element]) -> Vec<&'a Element> {
    els.iter()
        .filter(|e| {
            let im = bd(model, &e.functional);
            !im.is_zero() && !orders::contains(&im, heads().d)
        })
        .collect()
}

/// The pole identity at order 3 in the `zeta3` channel, under the coordinate rule: tagged ghost 1 admits `zeta3`
/// at `(1, 1)` only. With the `zeta3` part's tree, the ghost-1 classes' `pole(1)` data carry `zeta3` at `(0, 1)`
/// (`-b_d` of the `zeta3` part of `C_1`) and are refused BY NAME (`NonLocal` at `(0, 1)`, nothing allowed),
/// fail-closed. Without it they carry no `zeta3`, there is nothing to refuse, and the identity fails, only in
/// that channel's classes.
#[test]
fn the_pole_identity_checks_the_zeta3_channel() {
    let model = chiral_qed();
    let ctx = context(&model, 3);
    let xx = of_class(&pinned_g0(&model), &["X", "X"]);
    let good = with_image(&model, &xx);
    assert!(good.len() >= 2, "two X X elements with a b_d image");
    let (e1, e2) = (good[0], good[1]);
    let c1 = scale(&model, &e1.functional, &coupling(&ctx, &e1.functional));
    let z1 = scale(
        &model,
        &e2.functional,
        &(coupling(&ctx, &e2.functional) * Atom::num(2)),
    );
    let neg = |f: &LocalFunctional| scale(&model, f, &Atom::num(-1));
    let mk = |with_zeta_tree: bool| {
        let zeta = if with_zeta_tree {
            sum(&[&neg(&z1), &neg(&bd(&model, &z1))])
        } else {
            neg(&z1)
        };
        KeyData::new(
            3,
            [(
                (0, 1),
                amplitude(&model, &sum(&[&neg(&c1), &neg(&bd(&model, &c1))]), 3),
            )]
            .into(),
            [(
                "zeta3".to_owned(),
                [((0, 1), amplitude(&model, &zeta, 3))].into(),
            )]
            .into(),
            false,
            BTreeMap::new(),
        )
        .unwrap()
    };
    let ghost1 = orders::fit_classes(&ctx, 1).unwrap();
    for with in [true, false] {
        let data = mk(with);
        let poles = match_poles(&ctx, &data, &xx, Some(&[1]), &[], &FitOptions::default()).unwrap();
        assert!(poles.poles[&1].channels.contains_key("zeta3"));
        let got = pole_identity(
            &ctx,
            &poles,
            &data,
            1,
            None,
            &feynkit_renorm::orders::ClassSelection::subset(&ghost1, "a test's named subset"),
            1,
            &FitOptions::default(),
        );
        if !with {
            let id = got.unwrap();
            // one sample set per field of the one function
            assert_eq!(id.sample_sets, feynkit_renorm::exact::decision_fields().len());
            let want = nonzero_classes(&model, &bd(&model, &z1));
            assert!(!id.failed.is_empty());
            for c in &id.failed {
                assert!(
                    want.contains(c),
                    "{c:?} not a class of b_d of the zeta3 part"
                );
            }
            continue;
        }
        match got {
            Err(OrderError::Matching(MatchingError::Readout {
                source: ReadoutError::NonLocal { readout, monomial, key, allowed },
                classes,
                ..
            })) => {
                assert_eq!(readout, "pole(1)", "with {with}");
                assert_eq!(monomial, "zeta3", "with {with}");
                assert_eq!(key, (0, 1), "with {with}");
                assert!(allowed.is_empty(), "with {with}: {allowed:?}");
                assert!(
                    classes.contains(&vec!["X".to_owned(), "gh_X".to_owned()]),
                    "with {with}: {classes:?}"
                );
            }
            other => panic!(
                "with {with}: the ghost-1 zeta3 at (0, 1) is not refused by name: {:?}",
                other.map(|id| id.holds())
            ),
        }
    }
}

/// The pole identity sees a ghost-1 term ` Y` that vanishes in the fit dimensions (it is evaluated
/// in the derived set), and refuses to pass with nothing to evaluate.
#[test]
fn the_pole_identity_outside_the_fit_dimensions_and_without_inputs() {
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let brst = Brst::new(&model);
    let xx = of_class(&pinned_g0(&model), &["X", "X"]);
    let e = with_image(&model, &xx)[0];
    let c1 = scale(&model, &e.functional, &coupling(&ctx, &e.functional));
    let (g1, _) = pinned_g1(&model);
    let target = feynkit_renorm::classes::canonical(&model, &["X", "gh_X"].map(String::from));
    let y = g1
        .iter()
        .find(|e| e.evanescent && e.classes.contains(&target))
        .unwrap();
    let d = Atom::var(heads().d);
    let fac =
        (coupling(&ctx, &y.functional) * (d.clone() - Atom::num(6)) * (d - Atom::num(8))).expand();
    let planted = scale(&model, &y.functional, &fac);
    let bd1 = bd(&model, &c1);
    let mk = |v: LocalFunctional| {
        FunctionalData::new(
            &brst,
            2,
            [(1, c1.clone())].into(),
            None,
            [(1, v)].into(),
            BTreeMap::new(),
        )
        .unwrap()
    };
    let clean = mk(bd1.clone());
    let dirty = mk(sum(&[&bd1, &planted]));
    let poles = match_poles(&ctx, &clean, &xx, Some(&[1]), &[], &FitOptions::default()).unwrap();
    let cls = vec![target.clone()];
    let ok = pole_identity(
        &ctx,
        &poles,
        &clean,
        1,
        None,
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        2,
        &FitOptions::default(),
    )
    .unwrap();
    assert!(ok.holds());
    let bad = pole_identity(
        &ctx,
        &poles,
        &dirty,
        1,
        None,
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        2,
        &FitOptions::default(),
    )
    .unwrap();
    assert_eq!(bad.failed, cls, "dimensions {:?}", bad.dimensions);
    assert!(bad.dimensions.iter().any(|d| *d != 6 && *d != 8));
    // nothing to evaluate: refused, never "holds"
    assert!(matches!(
        pole_identity(
            &ctx,
            &poles,
            &clean,
            1,
            None,
            &feynkit_renorm::orders::ClassSelection::subset(&[], "a test's named subset"),
            2,
            &FitOptions::default()
        ),
        Err(OrderError::Invalid(_))
    ));
    assert!(matches!(
        pole_identity(
            &ctx,
            &poles,
            &clean,
            1,
            None,
            &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
            0,
            &FitOptions::default()
        ),
        Err(OrderError::Invalid(_))
    ));
}

/// The constants of `P C_1` per channel: an invariant simple pole at order 3
/// with a `zeta3` part along the directions gives its `zeta3` constants.
#[test]
fn the_zeta3_constants_of_an_invariant_simple_pole() {
    let model = chiral_qed();
    let ctx = context(&model, 3);
    let g0 = pinned_g0(&model);
    let dirs = ctx.directions().unwrap();
    let zx = dirs.iter().find(|d| d.name == "Z[X]").unwrap();
    let de = dirs.iter().find(|d| d.name == "d[e]").unwrap();
    let cz = coupling(&ctx, &zx.functional);
    let ce = coupling(&ctx, &de.functional);
    // rational: Z[X] = 2/5 c, d[e] = 3/2 c'; zeta3: Z[X] = -7/3 c (half of delta Z on O_Phi)
    let rat = sum(&[
        &scale(
            &model,
            &zx.functional,
            &(cz.clone() * Atom::num(1) / Atom::num(5)),
        ),
        &scale(
            &model,
            &de.functional,
            &(ce.clone() * Atom::num(3) / Atom::num(2)),
        ),
    ]);
    let zet = scale(
        &model,
        &zx.functional,
        &(cz.clone() * Atom::num(-7) / Atom::num(6)),
    );
    let neg = |f: &LocalFunctional| amplitude(&model, &scale(&model, f, &Atom::num(-1)), 3);
    let data = KeyData::new(
        3,
        [((0, 1), neg(&rat))].into(),
        [("zeta3".to_owned(), [((0, 1), neg(&zet))].into())].into(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let res = match_poles(&ctx, &data, &g0, Some(&[1]), &[], &FitOptions::default()).unwrap();
    let d = res.diagnostics.unwrap();
    assert!(d.four_dimensional_b_closed && d.spanned_by_directions);
    let same = |p: &feynkit_renorm::params::Polynomial, a: Atom| {
        (ctx.space.expression(p) - a).expand().is_zero()
    };
    let r = res.constants_result().unwrap();
    assert!(same(
        &r.constants["Z[X]"],
        (cz.clone() * Atom::num(2) / Atom::num(5)).expand()
    ));
    let z = res.constants_result_of("zeta3").unwrap();
    assert!(same(
        &z.constants["Z[X]"],
        (cz * Atom::num(-7) / Atom::num(3)).expand()
    ));
    assert!(z.constants["d[e]"].is_empty());
    assert!(matches!(
        res.constants_result_of("zeta5"),
        Err(OrderError::Invalid(_))
    ));
}

/// `t` counts the metrics whose two indices are inside the coefficient (a trace
/// or a chain of hatted indices), not those with an index on a field.
#[test]
fn hatted_metrics_inside_the_coefficient_count_in_t() {
    let model = chiral_qed();
    let f = model.fields();
    let h = heads();
    let l: Vec<Atom> = (0..4).map(|_| fresh(&Space::Lorentz)).collect();
    let mono = |coeff: Atom, a: &Atom, b: &Atom| {
        LocalFunctional::integrate(
            Density::monomial(
                f,
                coeff,
                vec![
                    Occurrence::new("X", vec![a.clone()]),
                    Occurrence::new("X", vec![b.clone()]),
                ],
            )
            .unwrap(),
        )
        .unwrap()
    };
    // ghat(a, b) on the two fields: no power of n
    let open = mono(h.ghat.call((&l[0], &l[1])), &l[0], &l[1]);
    assert_eq!(
        TermBound::of_functional(&open).unwrap(),
        TermBound {
            h: 1,
            t: 0,
            hatted: true
        }
    );
    // ghat(m, n) ghat(m, n) gbar(a, b): a hatted trace, two metrics inside
    let trace = mono(
        h.ghat.call((&l[2], &l[3])) * h.ghat.call((&l[2], &l[3])) * h.gbar.call((&l[0], &l[1])),
        &l[0],
        &l[1],
    );
    let b = TermBound::of_functional(&trace).unwrap();
    assert!(b.t >= 1, "{b:?}");
    // a hatted scalar product counts in t, a hatted metric with an open index in h
    let none = std::collections::BTreeSet::new();
    assert_eq!(
        TermBound::of_atom(h.sphat.call((1, 2)).as_view(), &none).unwrap(),
        TermBound {
            h: 0,
            t: 1,
            hatted: true
        }
    );
    let open: std::collections::BTreeSet<String> = [format!("{}", l[0])].into();
    assert_eq!(
        TermBound::of_atom(h.ghat.call((&l[0], &l[1])).as_view(), &open).unwrap(),
        TermBound {
            h: 1,
            t: 0,
            hatted: true
        }
    );
}

/// The table (and the rank dependence: `D = 4` decides rank-0 structures only).
#[test]
fn the_dimension_rule_reproduces_the_table() {
    let table: [(&[usize], [usize; 3]); 4] = [
        (&[4, 6, 8], [4, 2, 0]),
        (&[6, 8, 10], [5, 3, 1]),
        (&[4, 6, 8, 10], [6, 4, 2]),
        (&[6, 8, 10, 12], [7, 5, 3]),
    ];
    for (set, hmax) in table {
        for (t, hm) in hmax.iter().enumerate() {
            assert!(
                decides(
                    set,
                    TermBound {
                        h: *hm,
                        t,
                        hatted: false
                    }
                ),
                "{set:?} t = {t} h = {hm}"
            );
            assert!(
                !decides(
                    set,
                    TermBound {
                        h: hm + 1,
                        t,
                        hatted: false
                    }
                ),
                "{set:?} t = {t} h = {}",
                hm + 1
            );
        }
    }
    assert!(!decides(
        &[4, 6, 8],
        TermBound {
            h: 1,
            t: 2,
            hatted: false
        }
    ));
    // a term with a hatted object: D = 4 never counts; with it the sets decide what they decide without it
    for (set, without) in [
        (&[4usize, 6, 8, 10][..], &[6usize, 8, 10][..]),
        (&[4, 6, 8][..], &[6, 8][..]),
    ] {
        for h in 0..8 {
            for t in 0..4 {
                let b = TermBound { h, t, hatted: true };
                assert_eq!(
                    decides(set, b),
                    decides(without, b),
                    "{set:?} h = {h} t = {t}"
                );
            }
        }
    }
    assert!(!decides(
        &[4, 6, 8, 10],
        TermBound {
            h: 0,
            t: 3,
            hatted: true
        }
    ));
    assert!(decides(
        &[4, 6, 8, 10],
        TermBound {
            h: 0,
            t: 3,
            hatted: false
        }
    ));
    assert_eq!(
        orders::needed_dimension(
            &orders::FIT_DIMENSIONS,
            TermBound {
                h: 7,
                t: 0,
                hatted: true
            }
        ),
        12
    );
    assert_eq!(
        orders::needed_dimension(
            &orders::FIT_DIMENSIONS,
            TermBound {
                h: 9,
                t: 0,
                hatted: true
            }
        ),
        14
    );
}

/// A complex scalar parameter is refused by name when the order context is
/// built (not by the grading later), at every order.
#[test]
fn a_complex_scalar_parameter_is_refused_when_the_context_is_built() {
    let text = feynkit_renorm::spec::Model::builtin_text("sm_one_family")
        .unwrap()
        .replace("m2 = {}", "m2 = { real = false }");
    let m = feynkit_renorm::spec::Model::from_toml(&text).unwrap();
    for order in [1, 2] {
        match OrderContext::new(&m, order, Basis::default(), None, None) {
            Err(MatchingError::NotPorted(t)) => assert!(t.contains("m2"), "{t}"),
            Err(e) => panic!("order {order}: {e}"),
            Ok(_) => panic!("order {order}: accepted"),
        }
    }
    let sm = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    assert!(OrderContext::new(&sm, 2, Basis::default(), None, None).is_ok());
}

/// A refusal names the dimension rule 1 needs (not the bound plus two).
#[test]
fn a_dimension_refusal_names_the_dimension_it_needs() {
    match orders::DimensionSet::derive(
        &orders::FIT_DIMENSIONS,
        TermBound {
            h: 13,
            t: 0,
            hatted: true,
        },
        orders::MAX_DIMENSION,
        "x",
    ) {
        Err(OrderError::DimensionBound { needed, bound, .. }) => {
            assert_eq!(bound, orders::MAX_DIMENSION);
            assert_eq!(
                needed,
                orders::needed_dimension(
                    &orders::FIT_DIMENSIONS,
                    TermBound {
                        h: 13,
                        t: 0,
                        hatted: true
                    }
                )
            );
            assert!(needed > bound + 2, "{needed}");
        }
        other => panic!("{other:?}"),
    }
}

/// Fast default controls on one class: the units of graphs of lower loop
/// number (`(-i)^(l-L)`), the quadratic pieces in the pole identity, and the
/// refusal of a tree with an explicit `d`.
#[test]
fn lower_loop_units_and_quadratic_pieces_on_one_class() {
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let brst = Brst::new(&model);
    let xx = of_class(&pinned_g0(&model), &["X", "X"]);
    let e = with_image(&model, &xx)[0];
    let g = scale(&model, &e.functional, &coupling(&ctx, &e.functional));
    // one-loop graphs alone at order 2: C_1 = -G (the lower loop number enters with (-i))
    let alone = KeyData::new(
        2,
        BTreeMap::new(),
        BTreeMap::new(),
        false,
        [(1, [((0, 1), g.clone())].into())].into(),
    )
    .unwrap();
    let r = match_poles(&ctx, &alone, &xx, Some(&[1]), &[], &FitOptions::default()).unwrap();
    assert!(equal_value(
        &model,
        &r.functional(&ctx, 1, "1").unwrap(),
        &scale(&model, &g, &Atom::num(-1))
    ));
    // the pole identity with a quadratic piece S_1 on (X, gh_X)
    let (g1, _) = pinned_g1(&model);
    let target = feynkit_renorm::classes::canonical(&model, &["X", "gh_X"].map(String::from));
    let y = g1
        .iter()
        .find(|e| e.evanescent && e.classes.contains(&target))
        .unwrap();
    let s1 = scale(&model, &y.functional, &coupling(&ctx, &y.functional));
    let data = FunctionalData::new(
        &brst,
        2,
        [(1, g.clone())].into(),
        None,
        BTreeMap::new(),
        [(1, s1.clone())].into(),
    )
    .unwrap();
    let poles = match_poles(&ctx, &data, &xx, Some(&[1]), &[], &FitOptions::default()).unwrap();
    let cls = vec![target.clone()];
    let with: BTreeMap<String, LocalFunctional> = [("1".to_owned(), s1.clone())].into();
    let ok = pole_identity(
        &ctx,
        &poles,
        &data,
        1,
        Some(&with),
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        1,
        &FitOptions::default(),
    )
    .unwrap();
    assert!(ok.holds() && ok.quadratic, "{:?}", ok.failed);
    let without = pole_identity(
        &ctx,
        &poles,
        &data,
        1,
        None,
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        1,
        &FitOptions::default(),
    )
    .unwrap();
    assert_eq!(without.failed, cls);
    let d = Atom::var(heads().d);
    let with_d: BTreeMap<String, LocalFunctional> =
        [("1".to_owned(), scale(&model, &s1, &d))].into();
    assert!(matches!(
        pole_identity(
            &ctx,
            &poles,
            &data,
            1,
            Some(&with_d),
            &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
            1,
            &FitOptions::default()
        ),
        Err(OrderError::ExplicitD { .. })
    ));
}

/// Zero tests from `D = 4`: a term ` E` is decided non-zero (in `D = 4`), and a term no set within
/// the engine decides is refused by name.
#[test]
fn zero_tests_start_at_four_dimensions() {
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let els = of_class(&pinned_g0(&model), &["X", "X", "X", "X"]);
    let b1 = els.iter().find(|e| e.name == "X_X_X_X_b1").unwrap();
    let d = Atom::var(heads().d);
    let c = coupling(&ctx, &b1.functional);
    let three = (c.clone()
        * (d.clone() - Atom::num(6))
        * (d.clone() - Atom::num(8))
        * (d.clone() - Atom::num(10)))
    .expand();
    let f = scale(&model, &b1.functional, &three);
    assert_eq!(orders::zero_dimensions(&f).unwrap(), vec![4, 6, 8, 10]);
    assert_eq!(
        orders::certified_zero(&model, &f).unwrap().agreed(),
        Some(false)
    );
    // one more factor (t = 4): rule 1 takes D = 12 (maximum 14), where the term is non-zero
    let four = scale(
        &model,
        &b1.functional,
        &(three * (d - Atom::num(4))).expand(),
    );
    assert_eq!(
        orders::zero_dimensions(&four).unwrap(),
        vec![4, 6, 8, 10, 12]
    );
    assert_eq!(
        orders::certified_zero(&model, &four).unwrap().agreed(),
        Some(false)
    );
}

/// The planted term of the study of the dimension rule: `3 c X_X_b1 + c (d-6)(d-8)(d-10) X_X_e2` (`X_X_e2`
/// with two hatted metrics with open indices): zero in `D = 4, 6, 8, 10`. It
/// holds a hatted object, so `D = 4` does not count: rule 1 takes `D` up to 14
/// (maximum 14), a verified fit sees it in `12, 14` and is refused by name, a
/// blind fit is recorded as not verified; never accepted with the term dropped. The
/// same factor on the four-dimensional `X_X_b1` is decided in `D = 4`.
#[test]
fn the_planted_rank_zero_hatted_term_is_refused_by_name() {
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let xx = of_class(&pinned_g0(&model), &["X", "X"]);
    let b1 = xx.iter().find(|e| e.name == "X_X_b1").unwrap();
    let e2 = xx.iter().find(|e| e.name == "X_X_e2").unwrap();
    let be2 = TermBound::of_functional(&e2.functional).unwrap();
    // a hatted metric whose two indices sit on derivatives is a hatted scalar product of
    // two momenta (t); the other carries an open index (h)
    assert!(
        be2.hatted && (be2.h, be2.t) == (1, 1),
        "two hatted metrics: {be2:?} in {:?}",
        e2.functional
    );
    assert!(!TermBound::of_functional(&b1.functional).unwrap().hatted);
    let d = Atom::var(heads().d);
    let c = coupling(&ctx, &b1.functional);
    let fac =
        (c.clone() * (d.clone() - Atom::num(6)) * (d.clone() - Atom::num(8)) * (d - Atom::num(10)))
            .expand();
    let p2 = sum(&[
        &scale(&model, &b1.functional, &(c * Atom::num(3))),
        &scale(&model, &e2.functional, &fac),
    ]);
    let data = KeyData::new(
        2,
        [((0, 1), amplitude(&model, &p2, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let cls = vec![vec!["X".to_owned(), "X".to_owned()]];
    let ro = [Readout::kf(0, 1).unwrap()];
    for opts in [
        FitOptions::default(),
        FitOptions::unverified("the blind fit of the study"),
        FitOptions {
            fit_dimensions: vec![6, 8, 10],
            ..FitOptions::default()
        },
    ] {
        match match_local(
            &ctx,
            &data,
            &ro,
            &xx,
            &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
            &opts,
        ) {
            // rule 1 takes D up to 14 for (2, 3): a verified fit sees the planted term in 12, 14
            // and is refused by name; never accepted with the term dropped
            Err(OrderError::Matching(MatchingError::Verification { dimensions, .. }))
                if matches!(opts.verify, feynkit_renorm::orders::Verify::Yes) =>
            {
                assert!(dimensions.contains(&12), "{dimensions:?}");
            }
            // the blind fit (no verification) is recorded as such: fitted, not verified (never
            // admissible for a store)
            Ok(m) if !matches!(opts.verify, feynkit_renorm::orders::Verify::Yes) => {
                assert!(m.dimensions.check.contains(&14), "{:?}", m.dimensions);
                assert_eq!(m.dimensions.record("x").status, "fitted, not verified");
            }
            other => panic!("{other:?}"),
        }
    }
    // the zero test of the planted part: rule 1 takes D up to 14, it is decided non-zero; on the
    // four-dimensional element: decided (not zero) in D = 4
    let planted = scale(&model, &e2.functional, &fac);
    assert_eq!(
        orders::zero_dimensions(&planted).unwrap(),
        vec![4, 6, 8, 10, 12, 14]
    );
    assert_eq!(
        orders::certified_zero(&model, &planted).unwrap().agreed(),
        Some(false)
    );
    let four = scale(&model, &b1.functional, &fac);
    assert_eq!(orders::zero_dimensions(&four).unwrap(), vec![4, 6, 8, 10]);
    assert_eq!(
        orders::certified_zero(&model, &four).unwrap().agreed(),
        Some(false)
    );
}

/// The counterexample: `(d-8)(d-10)` times the antisymmetrised product of four hatted metrics with
/// open indices (zero in `D = 4` to 10, not in 12). A count that sees only gamma matrices takes it
/// as `(0, 2)` and `(6, 8, 10)` would accept it; counted as delivered (every hatted metric with an
/// open index in `h`) it is `(4, 2)`, and the set is refused by name.
#[test]
fn the_antisymmetrised_hatted_metrics_are_counted_and_refused() {
    let h = heads();
    let a: Vec<Atom> = (0..8).map(|_| fresh(&Space::Lorentz)).collect();
    let perms: [[usize; 4]; 24] = {
        let mut out = [[0; 4]; 24];
        let mut n = 0;
        for p0 in 0..4 {
            for p1 in 0..4 {
                for p2 in 0..4 {
                    for p3 in 0..4 {
                        let p = [p0, p1, p2, p3];
                        if (0..4).all(|i| (0..4).all(|j| i == j || p[i] != p[j])) {
                            out[n] = p;
                            n += 1;
                        }
                    }
                }
            }
        }
        out
    };
    let mut sum_atom = Atom::num(0);
    for p in perms {
        let mut inv = 0;
        for i in 0..4 {
            for j in i + 1..4 {
                inv += usize::from(p[i] > p[j]);
            }
        }
        let mut term = Atom::num(if inv % 2 == 0 { 1 } else { -1 });
        for i in 0..4 {
            term *= h.ghat.call((&a[i], &a[4 + p[i]]));
        }
        sum_atom += term;
    }
    let d = Atom::var(h.d);
    let coeff = (sum_atom * (d.clone() - Atom::num(8)) * (d - Atom::num(10))).expand();
    let external: std::collections::BTreeSet<String> = a.iter().map(|x| format!("{x}")).collect();
    let b = TermBound::of_atom(coeff.as_view(), &external).unwrap();
    assert_eq!(
        b,
        TermBound {
            h: 4,
            t: 2,
            hatted: true
        }
    );
    // the gamma-only count would be decided by (6, 8, 10)
    assert!(decides(
        &[6, 8, 10],
        TermBound {
            h: 0,
            t: 2,
            hatted: true
        }
    ));
    assert!(!decides(&[6, 8, 10], b) && !decides(&[4, 6, 8, 10], b));
    // rule 1 needs D = 14 for it: within the maximum, the fit verifies in 10, 12, 14 (it is
    // non-zero in 12): decided, never fitted to zero in 6, 8, 10
    assert_eq!(orders::needed_dimension(&orders::FIT_DIMENSIONS, b), 14);
    let set = orders::DimensionSet::derive(
        &orders::FIT_DIMENSIONS,
        b,
        orders::MAX_DIMENSION,
        "counterexample",
    )
    .unwrap();
    assert_eq!(set.check, vec![10, 12, 14]);
    // one more power of d (t = 3): rule 1 needs D = 16, refused by name
    let b3 = TermBound { t: 3, ..b };
    match orders::DimensionSet::derive(
        &orders::FIT_DIMENSIONS,
        b3,
        orders::MAX_DIMENSION,
        "counterexample",
    ) {
        Err(OrderError::DimensionBound {
            h,
            t,
            hatted,
            needed,
            ..
        }) => {
            assert_eq!((h, t, hatted), (4, 3, true));
            assert_eq!(
                needed,
                orders::needed_dimension(&orders::FIT_DIMENSIONS, b3)
            );
            assert!(needed > orders::MAX_DIMENSION);
        }
        other => panic!("{other:?}"),
    }
}

/// Rule 1's sentence, implemented here independently: a set decides a
/// term with a hatted object if for every `k <= h` the number of its dimensions
/// other than 4 with `D >= 4 + k` exceeds `floor((h - k)/2) + t`; a term without
/// one (`h = 0`) if it has more than `t` dimensions. The table of the four sets
/// (largest `h` decided at `t = 0, 1, 2`) computed from it equals the one of
/// `decides`, and so does every decision.
#[test]
fn the_rule_one_table_from_its_sentence() {
    fn sentence(set: &[usize], h: usize, t: usize, hatted: bool) -> bool {
        if !hatted {
            return h == 0 && set.len() > t;
        }
        (0..=h).all(|k| set.iter().filter(|&&d| d != 4 && d >= 4 + k).count() > (h - k) / 2 + t)
    }
    let sets: [&[usize]; 4] = [&[4, 6, 8], &[6, 8, 10], &[4, 6, 8, 10], &[6, 8, 10, 12]];
    let largest = |f: &dyn Fn(usize, usize) -> bool, t: usize| -> Option<usize> {
        (0..20).take_while(|h| f(*h, t)).last()
    };
    for set in sets {
        for t in 0..3 {
            let mine = largest(&|h, t| decides(set, TermBound { h, t, hatted: true }), t);
            let rule = largest(&|h, t| sentence(set, h, t, true), t);
            assert_eq!(mine, rule, "{set:?} t = {t}");
        }
        for h in 0..12 {
            for t in 0..4 {
                assert_eq!(
                    decides(set, TermBound { h, t, hatted: true }),
                    sentence(set, h, t, true),
                    "{set:?} {h} {t}"
                );
            }
            assert_eq!(
                decides(
                    set,
                    TermBound {
                        h: 0,
                        t: h,
                        hatted: false
                    }
                ),
                sentence(set, 0, h, false),
                "{set:?} t = {h}"
            );
        }
    }
    // D = 4 added decides, for hatted terms, exactly what the set decides without it
    for (with, without) in [(sets[2], sets[1]), (sets[0], &[6usize, 8][..])] {
        for h in 0..10 {
            for t in 0..4 {
                let b = TermBound { h, t, hatted: true };
                assert_eq!(decides(with, b), decides(without, b));
            }
        }
    }
}

/// Class data that are only numbers.
struct OnlyNumbers<'a>(&'a dyn feynkit_renorm::matching::ClassData);

impl feynkit_renorm::matching::ClassData for OnlyNumbers<'_> {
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
        fp: &Fingerprinter,
        space: &feynkit_renorm::params::ParameterSpace,
        samples: &feynkit_renorm::fingerprint::Samples,
    ) -> Result<feynkit_renorm::params::ParametricMatrix, MatchingError> {
        self.0.parametric(readout, class, fp, space, samples)
    }
    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        samples: &feynkit_renorm::fingerprint::Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        self.0.values(readout, class, fp, samples)
    }
}

/// Bare numbers (rule 1 (iii)): the declaration must be at least `h = I +
/// omega`, `t = omega/2` of the class; a smaller one is refused; the declared
/// one is recorded with who declared it. `(P, Pbar)`: `I = 0`, `omega = 1`,
/// decided by `(6, 8; 10)`; `(X, X)`: `I = 2`, `omega = 2`, `(4, 1)`, which no set
/// within `D <= 10` decides: refused by name.
#[test]
fn bare_numbers_need_the_bound_of_their_class() {
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let g0 = pinned_g0(&model);
    let pp = feynkit_renorm::classes::canonical(&model, &["P", "Pbar"].map(String::from));
    assert_eq!(
        orders::number_bound(&model, &pp).unwrap(),
        TermBound {
            h: 1,
            t: 0,
            hatted: true
        }
    );
    let xx_class = vec!["X".to_owned(), "X".to_owned()];
    assert_eq!(
        orders::number_bound(&model, &xx_class).unwrap(),
        TermBound {
            h: 4,
            t: 1,
            hatted: true
        }
    );
    let els: Vec<Element> = g0
        .iter()
        .filter(|e| e.classes == vec![pp.clone()])
        .cloned()
        .collect();
    let f = scale(
        &model,
        &els[0].functional,
        &coupling(&ctx, &els[0].functional),
    );
    let keys = KeyData::new(
        2,
        [((0, 1), amplitude(&model, &f, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let numbers = OnlyNumbers(&keys);
    let ro = [Readout::kf(0, 1).unwrap()];
    let cls = vec![pp.clone()];
    let low = FitOptions::declared(TermBound::default(), "the test", "nothing");
    match match_local(
        &ctx,
        &numbers,
        &ro,
        &els,
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        &low,
    ) {
        Err(OrderError::Bound { why, .. }) => assert!(why.contains("superficial degree"), "{why}"),
        other => panic!("{other:?}"),
    }
    let honest = FitOptions::declared(
        orders::number_bound(&model, &pp).unwrap(),
        "the test's provider",
        "the legs of (P, Pbar) and its superficial degree",
    );
    let m = match_local(
        &ctx,
        &numbers,
        &ro,
        &els,
        &feynkit_renorm::orders::ClassSelection::subset(&cls, "a test's named subset"),
        &honest,
    )
    .unwrap();
    assert!(equal_value(&model, &m.functional(&ctx, "1").unwrap(), &f));
    let rec = m.dimensions.record("x");
    assert!(
        rec.bound_origin.contains("declared by the test's provider"),
        "{rec:?}"
    );
    // (X, X): the honest declaration (4, 1) needs D = 12 (within the maximum 14): fitted and
    // verified in 10, 12
    let xx: Vec<Element> = g0
        .iter()
        .filter(|e| e.classes == vec![xx_class.clone()])
        .cloned()
        .collect();
    let g = scale(
        &model,
        &xx[0].functional,
        &coupling(&ctx, &xx[0].functional),
    );
    let keys = KeyData::new(
        2,
        [((0, 1), amplitude(&model, &g, 2))].into(),
        BTreeMap::new(),
        false,
        BTreeMap::new(),
    )
    .unwrap();
    let honest = FitOptions::declared(
        orders::number_bound(&model, &xx_class).unwrap(),
        "the test's provider",
        "the legs of (X, X) and its superficial degree",
    );
    match match_local(
        &ctx,
        &OnlyNumbers(&keys),
        &ro,
        &xx,
        &feynkit_renorm::orders::ClassSelection::subset(
            std::slice::from_ref(&xx_class),
            "a test's named subset",
        ),
        &honest,
    ) {
        Ok(m) => {
            assert!(equal_value(&model, &m.functional(&ctx, "1").unwrap(), &g));
            assert_eq!(m.dimensions.check, vec![10, 12]);
        }
        other => panic!("{other:?}"),
    }
}

/// The text count of a full momentum: with an open index it is a full
/// bosonic object with an open index (h, hatted), two contracted with each
/// other a full scalar product (t, hatted); contracted with a barred metric
/// it is barred (nothing). The delivered key text `gbar(c, x) p(k, x) (p(k, a)
/// - gbar(a, y) p(k, y)) p(k, b)` (value `phat^a p^b ..`) is hatted and not
/// decided in `D = 4` alone.
#[test]
fn a_full_momentum_with_an_open_index_is_counted() {
    use feynkit_renorm::{
        fields::Space,
        functional::{heads, label},
        orders::{TermBound, decides},
    };
    use std::collections::BTreeSet;
    let h = heads();
    let l = |n| label(&Space::Lorentz, n);
    let ext: BTreeSet<String> = [
        format!("{}", l(1)),
        format!("{}", l(2)),
        format!("{}", l(3)),
    ]
    .into();
    let p = |k: i64, i: u64| h.p.call((k, &l(i)));
    let hat1 = TermBound {
        h: 1,
        t: 0,
        hatted: true,
    };
    assert_eq!(TermBound::of_atom(p(1, 1).as_view(), &ext).unwrap(), hat1);
    // p(k, x) p(q, x): a full scalar product
    assert_eq!(
        TermBound::of_atom((p(1, 9) * p(2, 9)).as_view(), &ext).unwrap(),
        TermBound {
            h: 0,
            t: 1,
            hatted: true
        }
    );
    assert_eq!(
        TermBound::of_atom(
            symbolica::atom::Atom::pow(&p(1, 9), symbolica::atom::Atom::num(2)).as_view(),
            &ext
        )
        .unwrap(),
        TermBound {
            h: 0,
            t: 1,
            hatted: true
        }
    );
    // contracted with a barred metric: a barred momentum
    let barred = h.gbar.call((&l(1), &l(8))) * p(1, 8);
    assert_eq!(
        TermBound::of_atom(barred.as_view(), &ext).unwrap(),
        TermBound::default()
    );
    // a key with one barred metric and two momenta
    let key = h.gbar.call((&l(3), &l(7)))
        * p(1, 7)
        * (p(1, 1) - h.gbar.call((&l(1), &l(9))) * p(1, 9))
        * p(1, 2);
    let b = TermBound::of_atom(key.expand().as_view(), &ext).unwrap();
    assert!(b.hatted && b.h >= 2, "{b:?}");
    assert!(!decides(&[4], b), "{b:?}");
}

/// The dimensions of a zero decision follow rule 1 up to the configured maximum `D = 14`: the
/// two-loop bound `(h, t) = (1, 3)` is decided by `(6, 8, 10, 12)` (a fit verifies in `10, 12`); a
/// term that needs `D = 14` is decided in it; a term whose bound needs `D = 16` and that vanishes
/// in every dimension up to 14 is refused by name with the bound and the dimension it would need.
#[test]
fn zero_decisions_take_the_dimensions_rule_one_asks_up_to_fourteen() {
    assert_eq!(orders::MAX_DIMENSION, 14);
    let b13 = TermBound {
        h: 1,
        t: 3,
        hatted: true,
    };
    assert!(decides(&[6, 8, 10, 12], b13) && !decides(&[6, 8, 10], b13));
    assert_eq!(orders::needed_dimension(&[4, 6, 8], b13), 12);
    let set = orders::DimensionSet::derive(&[6, 8], b13, orders::MAX_DIMENSION, "test").unwrap();
    assert_eq!(set.check, vec![10, 12]);
    // a bound that needs D = 16 is refused by a fit by name
    let b16 = TermBound {
        h: 0,
        t: 5,
        hatted: true,
    };
    assert_eq!(orders::needed_dimension(&[6, 8], b16), 16);
    match orders::DimensionSet::derive(&[6, 8], b16, orders::MAX_DIMENSION, "test") {
        Err(
            e @ OrderError::DimensionBound {
                needed: 16,
                bound: 14,
                h: 0,
                t: 5,
                ..
            },
        ) => {
            let m = e.to_string();
            assert!(m.contains("up to D = 16") && m.contains("D <= 14"), "{m}");
        }
        other => panic!("{other:?}"),
    }
    let model = chiral_qed();
    let ctx = context(&model, 2);
    let els = of_class(&pinned_g0(&model), &["X", "X", "X", "X"]);
    let b1 = els.iter().find(|e| e.name == "X_X_X_X_b1").unwrap();
    assert_eq!(
        TermBound::of_functional(&b1.functional).unwrap(),
        TermBound::default()
    );
    let d = Atom::var(heads().d);
    let mut fac = coupling(&ctx, &b1.functional);
    for z in [4, 6, 8, 10, 12] {
        fac *= d.clone() - Atom::num(z);
    }
    // t = 5 without a hatted object: decided by D = 4, ..., 14, non-zero in D = 14 alone
    let f14 = scale(&model, &b1.functional, &fac.clone().expand());
    assert_eq!(
        orders::zero_dimensions(&f14).unwrap(),
        vec![4, 6, 8, 10, 12, 14]
    );
    assert_eq!(
        orders::certified_zero(&model, &f14).unwrap().agreed(),
        Some(false)
    );
    // t = 6: needs D = 16, zero in every dimension up to 14: refused by name (never decided zero)
    let f16 = scale(
        &model,
        &b1.functional,
        &(fac * (d - Atom::num(14))).expand(),
    );
    for r in [
        orders::zero_dimensions(&f16).map(|_| ()),
        orders::certified_zero(&model, &f16).map(|_| ()),
    ] {
        match r {
            Err(
                e @ OrderError::DimensionBound {
                    h: 0,
                    t: 6,
                    hatted: false,
                    needed: 16,
                    bound: 14,
                    ..
                },
            ) => assert!(e.to_string().contains("up to D = 16")),
            other => panic!("{other:?}"),
        }
    }
}

/// The term `(d - 8)(d - 10) det_4(p_i.p_j - pbar_i.pbar_j)`, as a functional of five scalar legs
/// (four independent momenta): counted `(0, 6)`, which rule 1 decides only up to `D = 18`. It is zero
/// in `D = 4` to 10 and not in 12: the zero decision evaluates it in every dimension up to 14 and
/// decides it NON-zero (a non-zero value is a witness, whatever the count); never decided zero.
#[test]
fn a_term_that_vanishes_up_to_ten_dimensions_is_decided_non_zero() {
    let model = feynkit_renorm::spec::Model::builtin("toy_flavour").unwrap();
    let t6 = term_that_vanishes_up_to_ten_dimensions(&model);
    let clock = std::time::Instant::now();
    let b = TermBound::of_functional(&t6).unwrap();
    assert_eq!((b.h, b.t, b.hatted), (0, 6, true), "{b:?}");
    match orders::zero_dimensions(&t6) {
        Err(OrderError::DimensionBound {
            needed, bound: 14, ..
        }) => assert_eq!(needed, 18),
        other => panic!("{other:?}"),
    }
    // zero in D = 4, ..., 10 (the old dimensions would have called it zero), non-zero in 12 and 14
    for (dims, zero) in [
        (vec![4, 6, 8, 10], true),
        (vec![12], false),
        (vec![14], false),
    ] {
        for field in [PrimeField::standard(), PrimeField::second()] {
            assert_eq!(
                feynkit_renorm::fingerprint::is_zero(&model, &t6, field, &dims, 3).unwrap(),
                zero,
                "D = {dims:?}"
            );
        }
    }
    // the decision by dimensions of the zero decision (orders::certified_zero takes these and
    // cross-checks with the exact reduction: the slow test below, 85 s): non-zero witnessed in
    // D = 4, ..., 14, recorded with the bound and the dimension rule 1 would need for a zero
    let (dims, beyond) = orders::zero_decision_dimensions(&t6).unwrap();
    assert_eq!(dims, vec![4, 6, 8, 10, 12, 14]);
    let zero = feynkit_renorm::fingerprint::is_zero(&model, &t6, PrimeField::standard(), &dims, 3)
        .unwrap();
    assert!(!zero);
    let rec = orders::zero_decision_outcome(&dims, beyond, zero).unwrap();
    assert!(
        rec.contains("non-zero witnessed") && rec.contains("D up to 18"),
        "{rec}"
    );
    // the same object read as zero (control): refused by name, never decided zero
    let (_, beyond) = orders::zero_decision_dimensions(&t6).unwrap();
    assert!(matches!(
        orders::zero_decision_outcome(&dims, beyond, true),
        Err(OrderError::DimensionBound { needed: 18, .. })
    ));
    eprintln!("T6: {:.1} s", clock.elapsed().as_secs_f64());
}

mod slow {
    use super::*;

    /// That term through the whole zero decision (`orders::certified_zero`: the dimensions up to 14
    /// on two primes, then the exact reduction cross-checks): both say non-zero (about 85 s for the
    /// exact reduction of its 384 monomials, above the default gate's limit).
    #[test]
    #[ignore = "slow: the exact reduction of T6 takes about 85 s"]
    fn a_term_that_vanishes_up_to_ten_dimensions_is_certified_non_zero() {
        let model = feynkit_renorm::spec::Model::builtin("toy_flavour").unwrap();
        let z = orders::certified_zero(&model, &term_that_vanishes_up_to_ten_dimensions(&model)).unwrap();
        assert_eq!(z.agreed(), Some(false), "{z:?}");
        assert!(z.record().contains("non-zero witnessed"), "{}", z.record());
    }
}

/// That term as a functional of five scalar legs `phi phi phidag phidag phi`: the full scalar
/// products are contracted derivatives, the barred ones carry `gbar`.
fn term_that_vanishes_up_to_ten_dimensions(model: &feynkit_renorm::spec::Model) -> LocalFunctional {
    let f = model.fields();
    let h = heads();
    let fields = ["phi", "phi", "phidag", "phidag", "phi"];
    let d = Atom::var(h.d);
    let mut dens = Density::zero();
    let perms: Vec<[usize; 4]> = {
        let mut v = Vec::new();
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    for e in 0..4 {
                        let p = [a, b, c, e];
                        if (0..4).all(|i| (i + 1..4).all(|j| p[i] != p[j])) {
                            v.push(p);
                        }
                    }
                }
            }
        }
        v
    };
    for p in &perms {
        let inv = (0..4)
            .map(|i| (i + 1..4).filter(|&j| p[i] > p[j]).count())
            .sum::<usize>();
        for mask in 0..16u32 {
            // entry (i, p[i]): full p_i.p_j (one label) or barred pbar_i.pbar_j (two labels and gbar)
            let mut coef = Atom::num(if (inv + mask.count_ones() as usize).is_multiple_of(2) {
                1
            } else {
                -1
            });
            let mut ders: Vec<Vec<Atom>> = vec![Vec::new(); 5];
            for i in 0..4 {
                let m = fresh(&Space::Lorentz);
                ders[i].push(m.clone());
                if mask >> i & 1 == 1 {
                    let n = fresh(&Space::Lorentz);
                    coef *= h.gbar.call((m, n.clone()));
                    ders[p[i]].push(n);
                } else {
                    ders[p[i]].push(m);
                }
            }
            let occ = fields
                .iter()
                .zip(ders)
                .map(|(fl, dd)| Occurrence::new(fl, vec![]).with_derivatives(dd))
                .collect();
            let coef = coef * (d.clone() - Atom::num(8)) * (d.clone() - Atom::num(10));
            dens = &dens + &Density::monomial(f, coef.expand(), occ).unwrap();
        }
    }
    LocalFunctional::integrate(dens).unwrap()
}

/// `pole_identity` reads the supplied fit's channels (`PoleFit::channels`) besides the quadratic pieces; at entry every
/// channel must be one of the order's, and one holding a non-empty coefficient is admitted by `known_channel`. A
/// supplied order-4 `PoleResult` whose simple-pole fit holds a non-zero `zeta3` coefficient, with rational data (no
/// element, no quadratic piece), is refused `NotStated` by name (four loops have no rule for a constant's channel).
/// Controls: the same order-4 fit with an all-zero `zeta3` channel passes the entry, and the non-zero fit at order 3
/// too (their outcomes, whatever they are, are no channel refusal); the order-2 and order-3 identities of this file
/// (`the_pole_identity_checks_the_zeta3_channel` among them) and of `orders.rs` are unchanged.
#[test]
fn fd_an_order_four_identity_refuses_a_supplied_zeta3_fit_channel() {
    use feynkit_renorm::orders::{BoundSet, ClassSelection, DimensionSet, PoleFit, PoleResult, Verification};
    let model = chiral_qed();
    let supplied = |order: u32, nonzero: bool| {
        let one: feynkit_renorm::params::Polynomial = if nonzero {
            [(vec![0], GaussianRational::real(rational("1")))].into_iter().collect()
        } else {
            feynkit_renorm::params::Polynomial::new()
        };
        let channels = BTreeMap::from([
            (feynkit_renorm::constants::RATIONAL.to_owned(), BTreeMap::new()),
            ("zeta3".to_owned(), BTreeMap::from([("x".to_owned(), one)])),
        ]);
        PoleResult {
            decision_rule: feynkit_renorm::dirac_basis::DecisionRule::interim(),
            order,
            elements: Vec::new(),
            poles: BTreeMap::from([(1, PoleFit { j: 1, channels })]),
            dimensions: DimensionSet {
                fit: vec![6, 8],
                check: vec![10],
                bounds: BoundSet::default(),
                data_bound: None,
                verification: Verification::NotRun,
            },
            diagnostics: None,
            constants: None,
            noninvariant: BTreeMap::new(),
            directions: Vec::new(),
            unmatched_directions: Vec::new(),
            closure_rank: 0,
            evanescent: BTreeMap::new(),
        }
    };
    let run = |order: u32, nonzero: bool| -> Result<(), String> {
        let ctx = context(&model, order);
        let data = KeyData::new(
            order,
            BTreeMap::from([((0, 1), LocalFunctional::default())]),
            BTreeMap::new(),
            false,
            BTreeMap::new(),
        )
        .unwrap();
        pole_identity(&ctx, &supplied(order, nonzero), &data, 1, None, &ClassSelection::Enumeration, 1, &FitOptions::default())
            .map(|_| ())
            .map_err(|e| e.to_string())
    };
    let not_stated = feynkit_renorm::constants::ConstantError::NotStated(4).to_string();
    let e = run(4, true).unwrap_err();
    assert!(e.contains("the channel \"zeta3\" at order 4") && e.contains(&not_stated), "{e}");
    // the controls pass the entry: the same order-4 fit with an all-zero zeta3 channel, and the non-zero fit at order 3
    for (order, nonzero) in [(4, false), (3, true)] {
        if let Err(e) = run(order, nonzero) {
            assert!(
                !e.contains("the channel \"zeta3\"") && !e.contains("of the supplied fit is not admitted"),
                "order {order}, non-zero {nonzero}: {e}"
            );
        }
    }
}
