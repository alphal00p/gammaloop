//! The projected solve of the singular part at `T` (`feynkit_renorm::target_solve`)
//! on the order-1 data of one and three families (the frozen order-1 data of the
//! matching fixtures, which the forest runs reproduce class by class): with the
//! pole-identity rows of the ghost-number-1 classes of the top-order set it is
//! unique, its residual is zero and it equals the oracle's order-1 fit on every
//! coefficient of `Q`; without them it is refused by name, and the projector's
//! unique solve on the ghost-number-0 classes alone refuses the elements without
//! a row. Controls: a class the identity rows must cover and do not; a class of
//! the wrong ghost number; a changed datum leaves a residual, refused naming its class
//! (slow tests).

mod matching_support;

use feynkit_renorm::{
    brst::Brst,
    exact::PrimeField,
    fingerprint::Fingerprinter,
    matching::{Basis, FunctionalData, OrderContext},
    projectors::{ProjectorError, SolveMode, projected_solve},
    readout::Readout,
    spec::Model,
    target_solve::{TargetError, TargetRows, solve_at_target},
};
use matching_support::*;
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    coefficient::CoefficientView,
};

/// The image of a printed polynomial of the oracle at a point of small integers.
fn value_at(f: &PrimeField, i: u64, text: &str, values: &[(String, i64)]) -> u64 {
    let mut a = parse(text);
    for (name, v) in values {
        let var = Atom::parse(
            name.replace("conj:", "conj_"),
            "feynkit_renorm_p6test",
            symbolica::parser::ParseSettings::symbolica(),
        )
        .unwrap();
        a = a.replace(var.to_pattern()).with(Atom::num(*v).to_pattern());
    }
    let a = a.expand();
    let AtomView::Num(n) = a.as_view() else {
        panic!("{text} at the point is not a number: {a}");
    };
    match n.get_coeff_view() {
        CoefficientView::Natural(nr, dr, ni, di) => {
            let re = f.div(f.int(nr), f.int(dr)).unwrap();
            let im = f.div(f.int(ni), f.int(di)).unwrap();
            f.add(re, f.mul(im, i))
        }
        CoefficientView::Large(re, im) => f.add(
            f.rational(&re.to_rat()).unwrap(),
            f.mul(f.rational(&im.to_rat()).unwrap(), i),
        ),
        _ => panic!("{text}"),
    }
}

struct Family {
    model: Model,
    q: Basis,
    n: Basis,
    data: &'static str,
    run: &'static str,
}

fn family(three: bool) -> Family {
    if three {
        let model = Model::builtin("sm").unwrap();
        Family {
            q: oracle_basis(&model, "bases/sm_counterterm_Q.json.gz"),
            n: oracle_basis(&model, "bases_rows/n3.json.gz"),
            model,
            data: "golden/sm_order_data.json.gz",
            run: "matching/sm_run.json.gz",
        }
    } else {
        let model = Model::builtin("sm_one_family").unwrap();
        Family {
            q: oracle_basis(&model, "bases/sm_one_family_counterterm_Q.json.gz"),
            n: oracle_basis(&model, "bases/sm_one_family_breaking_N.json.gz"),
            model,
            data: "golden/sm_one_family_order_data.json.gz",
            run: "runs/sm_one_family.json.gz",
        }
    }
}

/// The classes of ghost number `g` of the top-order set (the independent count's list).
fn set_p(g: i32) -> Vec<Vec<String>> {
    let model = Model::builtin("sm_one_family").unwrap();
    json("projectors/rc_channels.json")["classes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| {
            c["class"]
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_str().unwrap().to_owned())
                .collect::<Vec<String>>()
        })
        .filter(|c| {
            c.iter()
                .map(|n| model.fields().field(n).unwrap().ghost_number)
                .sum::<i32>()
                == g
        })
        .collect()
}

struct Setup {
    f: PrimeField,
    rows: TargetRows,
    fit: Vec<u64>,
}

/// The rows of the solve of `C` (the fit of `-pole(1)`) on `ghost0`, with the
/// pole identity on `ghost1`, at a point of the parameters, and the oracle's
/// order-1 fit at that point.
fn setup(fam: &Family, ghost0: &[Vec<String>], ghost1: &[Vec<String>]) -> Setup {
    let model = &fam.model;
    let f = PrimeField::standard();
    let ctx = OrderContext::new(model, 1, fam.q.clone(), Some(fam.n.clone()), None).unwrap();
    let names: Vec<String> = ctx.space.names().to_vec();
    let point: Vec<u64> = (0..names.len()).map(|k| 3 + 2 * k as u64).collect();
    let values = ctx.space.values(&point);
    let small: Vec<(String, i64)> = values
        .iter()
        .map(|(n, v)| {
            let feynkit_renorm::fingerprint::Value::Scalar(r) = v else {
                panic!("scalar")
            };
            (n.clone(), r.to_string().parse::<i64>().unwrap())
        })
        .collect();
    let fp = Fingerprinter::new(model, f.clone(), 4)
        .unwrap()
        .with_values(values.iter().map(|(n, v)| (n.as_str(), v.clone())))
        .unwrap();
    let i = fp.representation().i();
    let (c, _) = order_data(model, fam.data);
    let brst = Brst::new(model);
    let data = FunctionalData::one_loop(&brst, Some(c), None).unwrap();
    let rows = TargetRows::build(
        &ctx,
        &fam.q,
        &fp,
        &data,
        &Readout::pole(1).unwrap(),
        true,
        ghost0,
        ghost1,
        "singular part at T",
    )
    .unwrap();
    let run = run_results(fam.run);
    let printed = run["singular_coefficients"].as_object().unwrap();
    let fit = fam
        .q
        .elements
        .iter()
        .map(|e| {
            printed
                .get(&e.name)
                .map_or(0, |t| value_at(&f, i, t.as_str().unwrap(), &small))
        })
        .collect();
    Setup { f, rows, fit }
}

/// The full check on the top-order set; returns (elements, elements without a row
/// in the ghost-number-0 classes alone).
fn full(three: bool) -> (usize, usize) {
    let fam = family(three);
    let s = setup(&fam, &set_p(0), &set_p(1));
    let sol = solve_at_target(&s.f, &s.rows, "singular part at T").expect("unique");
    assert!(sol.exact(), "residual on {:?}", sol.failing());
    assert!(sol.partial.is_none() && sol.unfixed.is_empty() && sol.undetermined.is_empty());
    assert_eq!(
        sol.y, s.fit,
        "the solve equals the order-1 fit on every coefficient"
    );
    // planted: one changed datum of the pole identity leaves a residual, refused naming its class
    let mut planted = s.rows.clone();
    let class = planted.identity[0].0.clone();
    let v = &mut planted.identity[0].2[0];
    *v = s.f.add(*v, 1);
    let err = solve_at_target(&s.f, &planted, "planted datum").unwrap_err();
    assert!(
        matches!(&err, TargetError::Projector(ProjectorError::Residual { classes, .. }) if classes.contains(&class)),
        "{err}"
    );
    // without the identity rows: refused by name, and by the projector's unique solve
    let err = solve_at_target(&s.f, &s.rows.without_identity(), "no identity").unwrap_err();
    assert!(matches!(err, TargetError::NoPoleIdentity { .. }), "{err}");
    let err = projected_solve(
        &s.f,
        &s.rows.ghost0,
        &s.rows.names,
        &s.rows.support,
        "ghost 0 alone",
        SolveMode::Unique,
    )
    .unwrap_err();
    let ProjectorError::Unfixed { elements, .. } = err else {
        panic!("expected the elements without a row: {err}")
    };
    println!(
        "TARGET_SOLVE three={three} elements={} compared={} unfixed_without_identity={}",
        fam.q.len(),
        sol.y.len(),
        elements.len()
    );
    (fam.q.len(), elements.len())
}

#[test]
fn a_target_solve_without_the_pole_identity_is_refused_by_name() {
    let fam = family(false);
    let two: Vec<Vec<String>> = set_p(0).into_iter().filter(|c| c.len() == 2).collect();
    let s = setup(&fam, &two, &[]);
    let err = solve_at_target(&s.f, &s.rows, "two-point classes").unwrap_err();
    assert!(
        matches!(err, TargetError::NoPoleIdentity { ghost0, .. } if ghost0 == two.len()),
        "{err}"
    );
    assert!(err.to_string().contains("pole-identity rows"), "{err}");
}

/// A ghost-number-1 class given as a ghost-number-0 class is refused (the
/// planted class without identity rows is in `mod slow`: building identity
/// rows takes 55 to 60 s, above the default gate's limit under load).
#[test]
fn classes_are_given_with_their_ghost_number() {
    let fam = family(false);
    let two1: Vec<Vec<String>> = set_p(1).into_iter().filter(|c| c.len() == 2).collect();
    assert!(!two1.is_empty());
    let model = &fam.model;
    let ctx = OrderContext::new(model, 1, fam.q.clone(), Some(fam.n.clone()), None).unwrap();
    let fp = Fingerprinter::new(model, PrimeField::standard(), 4).unwrap();
    let brst = Brst::new(model);
    let (c, _) = order_data(model, fam.data);
    let data = FunctionalData::one_loop(&brst, Some(c), None).unwrap();
    let err = TargetRows::build(
        &ctx,
        &fam.q,
        &fp,
        &data,
        &Readout::pole(1).unwrap(),
        true,
        &two1[..1],
        &[],
        "wrong ghost",
    )
    .unwrap_err();
    assert!(
        matches!(err, TargetError::Ghost { expected: 0, .. }),
        "{err}"
    );
}

/// A ghost-number-1 class the identity rows must cover and do not (its rows
/// empty) is refused by name before any solve; with its rows present that
/// refusal is not raised (rows built by hand: the check reads the identity
/// rows only; the same check on the real rows is the slow test
/// `slow::identity_rows_must_cover_every_ghost_one_class`; the ghost-number refusal is
/// `classes_are_given_with_their_ghost_number`).
#[test]
fn a_ghost_one_class_without_identity_rows_is_refused_by_name() {
    let f = PrimeField::standard();
    let x = vec!["X".to_owned(), "X".to_owned()];
    let y1 = vec!["Y".to_owned(), "gh".to_owned()];
    let y2 = vec!["Z".to_owned(), "gh".to_owned()];
    let full = TargetRows {
        names: vec!["a".into(), "b".into()],
        support: vec![vec![x.clone()], vec![y1.clone(), y2.clone()]],
        ghost0: vec![(x.clone(), vec![vec![1, 0]], vec![0])],
        identity: vec![
            (y1.clone(), vec![vec![0, 1]], vec![0]),
            (y2.clone(), vec![vec![0, 1]], vec![0]),
        ],
        identity_classes: vec![y1.clone(), y2.clone()],
    };
    let mut planted = full.clone();
    planted.identity[1].1.clear();
    planted.identity[1].2.clear();
    let err = solve_at_target(&f, &planted, "planted").unwrap_err();
    assert!(
        matches!(&err, TargetError::MissingIdentityClass { classes, .. } if classes == &vec![y2.clone()]),
        "{err}"
    );
    assert!(
        !matches!(
            solve_at_target(&f, &full, "control"),
            Err(TargetError::MissingIdentityClass { .. })
        ),
        "the control is refused as a missing class"
    );
}

mod slow {
    use super::*;

    /// Planted: one ghost-number-1 class of the list loses its identity rows;
    /// the solve is refused naming exactly that class.
    #[test]
    #[ignore = "55 to 60 s under load (the identity rows of the two-point classes): above the default gate's limit"]
    fn identity_rows_must_cover_every_ghost_one_class() {
        let fam = family(false);
        let two0: Vec<Vec<String>> = set_p(0).into_iter().filter(|c| c.len() == 2).collect();
        let two1: Vec<Vec<String>> = set_p(1).into_iter().filter(|c| c.len() == 2).collect();
        assert!(two1.len() >= 2);
        let s = setup(&fam, &two0, &two1);
        let mut rows = s.rows.clone();
        let lost = rows.identity.remove(0).0;
        let err = solve_at_target(&s.f, &rows, "planted").unwrap_err();
        assert!(
            matches!(&err, TargetError::MissingIdentityClass { classes, .. } if classes == &vec![lost.clone()]),
            "{err}"
        );
    }

    /// One family: unique with the identity rows and equal to the fit on every
    /// coefficient of `Q`; 50 elements without a row on the ghost-number-0
    /// classes alone (as the projectors' own measurement found).
    #[test]
    #[ignore = "over 60 s in the debug profile (163 s alone): the one-family target solve"]
    fn the_target_solve_is_unique_and_equals_the_fit_one_family() {
        assert_eq!(full(false), (109, 50));
    }

    /// Three families: 571 coefficients, 289 without a row on ghost 0 alone.
    #[test]
    #[ignore = "slow: 20 minutes in the debug profile: the three-family target solve (571 coefficients)"]
    fn the_target_solve_is_unique_and_equals_the_fit_three_families() {
        assert_eq!(full(true), (571, 289));
    }
}
