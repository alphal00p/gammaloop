//! The TYPED outcomes of the restoring solve's existence decision ([`ExistenceOutcome`], [`ExistenceTest`],
//! [`StError::NoSolution`]), case by case as in `tests/existence_wording.rs` (same data): (a) exists, the class
//! condition holds; (b) exists, the class condition fails (an observation, decides nothing); (c) no solution under
//! (N1)-(N4), one with (N4) relaxed (typed, with the measured component; without the fallback
//! `StError::NoSolution`); (d) outside `b(span Q)` (`StError::Anomaly`); (e) not unique (exists; the loop refuses it
//! by uniqueness, not existence). Step 2 (the request 9 (c)): the refusal carries the failing PART of N2 and N3
//! ([`NoSolution::failing_part`]): (f) a failure planted in N2's part of `X`, (g) in N3's part of `X` (the plants of
//! `tests/existence_wording.rs`),
//! (h) one failing part among several named alone, (i) two parts that fail only together named together.

mod matching_support;
mod orders_support;

use std::collections::BTreeSet;

use feynkit_renorm::{
    brst::Brst,
    fields::FieldKind,
    functional::LocalFunctional,
    matching::{FunctionalData, OrderContext},
    params::GaussianRational,
    spec::Model,
    st_solve::{
        ClassCondition, Condition, ConditionPart, ElementCondition, ExistenceOutcome, FailingPart,
        Group, Labelled, Mode, NoSolution, Normalisation, RestoringResult, StError,
        solve_restoring, standard_normalisation, transverse_two_point,
    },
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

fn minus_b(model: &Model, ctx: &OrderContext, name: &str) -> LocalFunctional {
    let qe = ctx.q().elements.iter().find(|e| e.name == name).unwrap();
    let img = ctx.image("b", &qe.name, &qe.functional).unwrap();
    let c = ctx.space.expression(
        &[(
            ctx.support(&qe.functional).unwrap()[0].clone(),
            GaussianRational::real(orders_support::rational("-1")),
        )]
        .into(),
    );
    orders_support::scale(model, &img, &c)
}

fn sorted(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

fn solve(
    model: &Model,
    ctx: &OrderContext,
    x: LocalFunctional,
    norm: Option<&Normalisation>,
) -> Result<RestoringResult, StError> {
    let brst = Brst::new(model);
    let data = FunctionalData::one_loop(&brst, None, Some(x)).unwrap();
    solve_restoring(ctx, &data, norm, None, 6)
}

/// The listed classes of the toy's existence conditions (from its own solve) and the allowed elements with a
/// non-zero image and the classes of that image.
#[allow(clippy::type_complexity)]
fn setup(
    model: &Model,
    ctx: &OrderContext,
) -> (
    RestoringResult,
    BTreeSet<Vec<String>>,
    Vec<(String, BTreeSet<Vec<String>>)>,
) {
    let (_, x) = order_data(model, DATA);
    let reference = solve(model, ctx, x, None).unwrap();
    let listed: BTreeSet<Vec<String>> = reference
        .existence
        .iter()
        .flat_map(|(_, c)| c.iter().map(|k| sorted(k)))
        .collect();
    let run = run_results(RUN);
    let allowed = run["restoring"]
        .as_object()
        .unwrap()
        .keys()
        .filter_map(|name| {
            let qe = ctx.q().elements.iter().find(|e| &e.name == name).unwrap();
            let img = ctx.image("b", &qe.name, &qe.functional).unwrap();
            (!img.is_zero()).then(|| {
                let cls = img
                    .leg_classes(model.fields())
                    .unwrap()
                    .iter()
                    .map(|c| sorted(c))
                    .collect();
                (name.clone(), cls)
            })
        })
        .collect();
    (reference, listed, allowed)
}

/// The reference solve: the typed test agrees with the result's own numbers and list.
#[test]
fn the_typed_test_agrees_with_the_results_numbers() {
    let (model, ctx) = toy();
    let (reference, _, _) = setup(model, &ctx);
    let ExistenceOutcome::Exists(t) = &reference.outcome else {
        panic!("the reference solve exists");
    };
    assert!(t.exists() && t.failed().is_empty());
    assert_eq!(t.conditions, ["N1", "N2", "N3", "N4"]);
    assert_eq!(t.rank, reference.rank_allowed);
    let rows: Vec<(String, Vec<Vec<String>>)> = t
        .per_direction
        .iter()
        .filter(|c| !c.completion)
        .map(|c| (c.direction.clone(), c.classes.clone()))
        .collect();
    assert_eq!(rows, reference.existence);
    assert_eq!(t.per_direction.len(), reference.existence_total);
}

/// (a) exists, the class condition holds (`X` vanishes in every listed class); (b) exists, the class condition
/// fails (`X` is non-zero in a listed class: reported as an observation, by name), every condition met.
#[test]
fn exists_typed_with_and_without_the_class_condition() {
    let (model, ctx) = toy();
    let (_, listed, allowed) = setup(model, &ctx);
    let (a, _) = allowed.iter().find(|(_, c)| c.is_disjoint(&listed)).unwrap();
    let ra = solve(model, &ctx, minus_b(model, &ctx, a), None).unwrap();
    let ExistenceOutcome::Exists(t) = &ra.outcome else {
        panic!("(a) {a}");
    };
    assert!(t.exists() && t.failed().is_empty() && t.x_nonzero_in_listed().is_empty(), "(a) {a}");
    let (b, _) = allowed.iter().find(|(_, c)| !c.is_disjoint(&listed)).unwrap();
    let rb = solve(model, &ctx, minus_b(model, &ctx, b), None).unwrap();
    let ExistenceOutcome::Exists(t) = &rb.outcome else {
        panic!("(b) {b}");
    };
    assert!(t.exists() && t.failed().is_empty(), "(b) {b}");
    assert!(
        !t.x_nonzero_in_listed().is_empty(),
        "(b) {b}: X should be non-zero in a listed class"
    );
    eprintln!(
        "EVIDENCE typed (b): X = -m b({b}): exists, {} of {} conditions met; X non-zero in listed classes of {:?}",
        t.per_direction.iter().filter(|c| c.met).count(),
        t.per_direction.len(),
        t.x_nonzero_in_listed()
            .iter()
            .map(|c| (c.direction.as_str(), &c.x_nonzero_in))
            .collect::<Vec<_>>()
    );
    assert!(rb.flag().is_none());
}

/// (c) no solution under (N1)-(N4), one with (N4) relaxed: typed with the measured component (exactly the
/// planted direction); without the fallback `StError::NoSolution` with the same test.
#[test]
fn no_solution_typed_with_the_measured_component() {
    let (model, ctx) = toy();
    let (reference, _, _) = setup(model, &ctx);
    let (dir, _) = reference
        .existence
        .iter()
        .find(|(d, _)| ctx.q().elements.iter().any(|e| &e.name == d))
        .unwrap();
    let x = minus_b(model, &ctx, dir);
    // fallback on
    let rs = solve(model, &ctx, x.clone(), None).unwrap();
    assert_eq!(rs.relaxed, ["N4"]);
    let ExistenceOutcome::OnlyRelaxed {
        stated,
        relaxed,
        values,
        values_text,
    } = &rs.outcome
    else {
        panic!("(c) a relaxed solve is OnlyRelaxed");
    };
    assert_eq!(stated.failing, "N4");
    assert_eq!(
        stated.failing_part,
        FailingPart::Whole,
        "(c) N4 has no parts"
    );
    assert_eq!(stated.test.conditions, ["N1", "N2", "N3", "N4"]);
    assert!(!stated.test.exists() && stated.test.rank_with_x == stated.test.rank + 1);
    let failed: Vec<&str> = stated
        .test
        .failed()
        .iter()
        .map(|c| c.direction.as_str())
        .collect();
    assert_eq!(failed, [dir.as_str()], "(c) the measured component");
    assert!(relaxed.exists() && relaxed.failed().is_empty());
    assert!(!values.is_empty() && values.len() == values_text.len(), "(c) {values_text:?}");
    let flag = rs.flag().unwrap();
    assert!(flag.starts_with("NO SOLUTION") && flag.contains("RELAXED NORMALISATION: N4"), "{flag}");
    // fallback off
    let strict = standard_normalisation(model, Mode::Full, false).unwrap();
    match solve(model, &ctx, x, Some(&strict)) {
        Err(StError::NoSolution(e)) => {
            assert_eq!(e.failing, "N4");
            assert_eq!(e.failing_part, FailingPart::Whole);
            assert_eq!(e.test, stated.test, "(c) the same test with and without the fallback");
        }
        other => panic!("(c) fallback off: {other:?}"),
    }
}

/// (d) outside `b(span Q)` (chiral QED, the one-leg abelian-ghost breaking operator): `StError::Anomaly`.
#[test]
fn outside_b_span_q_is_an_anomaly() {
    use feynkit_renorm::{
        bases::{breaking_basis, counterterm_basis},
        exact::PrimeField,
        fingerprint::Fingerprinter,
        matching::Basis,
    };
    let model = orders_support::chiral_qed();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let q = Basis::from_operator_basis(&counterterm_basis(&model, &fp, 1).unwrap());
    let n = Basis::from_operator_basis(&breaking_basis(&model, &fp, 1).unwrap());
    let ctx = OrderContext::new(&model, 1, q, Some(n.clone()), None).unwrap();
    let ghost = n
        .elements
        .iter()
        .find(|e| e.classes.len() == 1 && e.classes[0].len() == 1)
        .unwrap();
    match solve(&model, &ctx, ghost.functional.clone(), None) {
        Err(StError::Anomaly(r)) => assert!(r.anomalous()),
        other => panic!("(d) {other:?}"),
    }
}

/// (e) no conditions: a solution exists (typed), not unique.
#[test]
fn not_unique_exists_typed() {
    let (model, ctx) = toy();
    let (_, x) = order_data(model, DATA);
    let none = Normalisation {
        conditions: Vec::new(),
        mode: Mode::Full,
        fallback: false,
    };
    let rs = solve(model, &ctx, x, Some(&none)).unwrap();
    assert!(!rs.unique());
    let ExistenceOutcome::Exists(t) = &rs.outcome else {
        panic!("(e)");
    };
    assert!(t.exists() && t.conditions.is_empty() && t.per_direction.is_empty());
}

/// The toy's (N1)-(N4) with a planted condition `P` between N1 and N2 (as in `tests/existence_wording.rs`).
fn planted(model: &Model, p: Box<dyn Condition>, fallback: bool) -> Normalisation {
    let mut norm = standard_normalisation(model, Mode::Full, fallback).unwrap();
    norm.conditions.insert(1, p);
    norm
}

fn named(ctx: &OrderContext, names: &[&str]) -> Vec<String> {
    for n in names {
        assert!(ctx.q().elements.iter().any(|e| e.name == *n), "{n}");
    }
    names.iter().map(|n| (*n).to_owned()).collect()
}

fn remove(name: &str, elements: Vec<String>) -> Box<dyn Condition> {
    Box::new(ElementCondition {
        name: name.into(),
        description: format!("planted: no {elements:?}"),
        elements,
    })
}

/// (f)'s plant (`tests/existence_wording.rs`): no degree-2 `X X` element other than `Q5[X X]`; `X = -m b(Q5)`.
fn plant_n2(ctx: &OrderContext) -> Box<dyn Condition> {
    let xx = vec![vec!["X".to_owned(), "X".to_owned()]];
    let others = ctx
        .q()
        .elements
        .iter()
        .filter(|e| e.classes == xx && e.degree == Some(2) && e.name != "Q5[X X]")
        .map(|e| e.name.clone())
        .collect();
    remove("P", others)
}

/// (g)'s plant (`tests/existence_wording.rs`): no class with a matter field; `X = -m b(Q10[gh_X src_X])`.
fn plant_n3() -> Box<dyn Condition> {
    Box::new(ClassCondition {
        name: "P".into(),
        description: "planted: no class with a matter field".into(),
        predicate: Box::new(|model: &Model, cls: &[String]| {
            cls.iter().any(|n| {
                model.fields().field(n).is_ok_and(|fi| {
                    matches!(
                        fi.kind,
                        FieldKind::Fermion
                            | FieldKind::FermionBar
                            | FieldKind::Scalar
                            | FieldKind::ScalarConj
                    )
                })
            })
        }),
    })
}

/// The typed refusal, fallback off (`StError::NoSolution`) and on (`OnlyRelaxed`'s `stated`): the same failing
/// condition and part.
fn refusals(
    model: &Model,
    ctx: &OrderContext,
    x: &LocalFunctional,
    norm: &dyn Fn(bool) -> Normalisation,
) -> (NoSolution, NoSolution) {
    let off = match solve(model, ctx, x.clone(), Some(&norm(false))) {
        Err(StError::NoSolution(e)) => *e,
        other => panic!("fallback off: {other:?}"),
    };
    let on = solve(model, ctx, x.clone(), Some(&norm(true))).unwrap();
    let ExistenceOutcome::OnlyRelaxed { stated, .. } = on.outcome else {
        panic!("fallback on: not OnlyRelaxed");
    };
    assert_eq!(stated.failing, off.failing);
    assert_eq!(stated.failing_part, off.failing_part);
    assert!(!off.test.exists() && !stated.test.exists());
    (off, stated)
}

/// (f) a failure planted in N2's part of the gauge factor `X`: `failing = "N2"`, `failing_part = One` with the
/// factor `X` and the leg class `X X`.
#[test]
fn a_failure_in_n2_carries_its_part_typed() {
    let (model, ctx) = toy();
    let x = minus_b(model, &ctx, "Q5[X X]");
    let (off, _) = refusals(model, &ctx, &x, &|fb| planted(model, plant_n2(&ctx), fb));
    eprintln!(
        "EVIDENCE typed (f): failing {}, failing_part {:?}",
        off.failing, off.failing_part
    );
    assert_eq!(off.failing, "N2");
    let FailingPart::One(p) = &off.failing_part else {
        panic!("(f) {:?}", off.failing_part);
    };
    assert_eq!(p.factors, ["X"]);
    assert_eq!(p.leg_class, ["X", "X"]);
    assert_eq!(off.failing_part.factors(), ["X"]);
}

/// (g) a failure planted in N3's part of the gauge factor `X`: `failing = "N3"`, `failing_part = One` with the
/// factor `X` and the leg class of the ghost-source two-point term (`Q10`'s class).
#[test]
fn a_failure_in_n3_carries_its_part_typed() {
    let (model, ctx) = toy();
    let q10 = "Q10[gh_X src_X]";
    let x = minus_b(model, &ctx, q10);
    let (off, _) = refusals(model, &ctx, &x, &|fb| planted(model, plant_n3(), fb));
    eprintln!(
        "EVIDENCE typed (g): failing {}, failing_part {:?}",
        off.failing, off.failing_part
    );
    assert_eq!(off.failing, "N3");
    let FailingPart::One(p) = &off.failing_part else {
        panic!("(g) {:?}", off.failing_part);
    };
    assert_eq!(p.factors, ["X"]);
    let class = &ctx
        .q()
        .elements
        .iter()
        .find(|e| e.name == q10)
        .unwrap()
        .classes;
    assert_eq!(class, &vec![p.leg_class.clone()]);
}

/// A part with a planted label (factor `X`, leg class `X X`, a description saying what it removes).
fn part(description: &str) -> ConditionPart {
    ConditionPart {
        factors: vec!["X".into()],
        leg_class: vec!["X".into(), "X".into()],
        description: description.into(),
    }
}

fn labelled(description: &str, condition: Box<dyn Condition>) -> Box<dyn Condition> {
    Box::new(Labelled {
        part: part(description),
        condition,
    })
}

/// (h) N2 with two parts, a planted one first (no `X.X` term: `Q1` and its copies) and the standard part of `X`,
/// after the plant of (f), `X = -m b(Q5)`: the planted part passes, the standard part fails alone: named alone.
#[test]
fn one_failing_part_among_several_is_named_alone() {
    let (model, ctx) = toy();
    let x = minus_b(model, &ctx, "Q5[X X]");
    let xx = || -> Box<dyn Condition> {
        let p = transverse_two_point(model, "X", None).unwrap();
        Box::new(Labelled {
            part: ConditionPart {
                factors: vec!["X".into()],
                leg_class: p.leg_class.clone(),
                description: p.description.clone(),
            },
            condition: Box::new(p),
        })
    };
    let mass = named(
        &ctx,
        &[
            "Q1[X X]",
            "Q2[X X]{Tr(y_a y_a^dag)}",
            "Q3[X X]{Tr(y_b y_b^dag)}",
        ],
    );
    let norm = |fb: bool| {
        let mut n = planted(model, plant_n2(&ctx), fb);
        n.conditions[2] = Box::new(Group {
            name: "N2".into(),
            description: "planted: two parts".into(),
            parts: vec![labelled("no X.X term", remove("N2a", mass.clone())), xx()],
        });
        n
    };
    let (off, _) = refusals(model, &ctx, &x, &norm);
    eprintln!(
        "EVIDENCE typed (h): failing {}, failing_part {:?}",
        off.failing, off.failing_part
    );
    assert_eq!(off.failing, "N2");
    let FailingPart::One(p) = &off.failing_part else {
        panic!("(h) {:?}", off.failing_part);
    };
    assert_eq!(
        p.description,
        "two-point X part of DeltaS longitudinal (no transverse kinetic term)"
    );
}

/// (i) N2 with three parts: a harmless one (no `Q1`), no longitudinal `X X` term (`Q4` and its copies), no
/// `X box X` term (`Q5` and its copies); `X = -m b(Q5)`: `b(Q5) = b(Q4)` (`Q4 - Q5` is `F^2` up to a total
/// derivative, closed), so each of the last two alone passes and they fail together: both named, the harmless
/// part not.
#[test]
fn parts_that_fail_only_together_are_named_together() {
    let (model, ctx) = toy();
    let x = minus_b(model, &ctx, "Q5[X X]");
    let harmless = named(&ctx, &["Q1[X X]"]);
    let longitudinal = named(
        &ctx,
        &[
            "Q4[X X]",
            "Q6[X X]{Tr(y_a y_a^dag)}",
            "Q7[X X]{Tr(y_b y_b^dag)}",
        ],
    );
    let boxed = named(
        &ctx,
        &[
            "Q5[X X]",
            "Q8[X X]{Tr(y_a y_a^dag)}",
            "Q9[X X]{Tr(y_b y_b^dag)}",
        ],
    );
    let norm = |fb: bool| {
        let mut n = standard_normalisation(model, Mode::Full, fb).unwrap();
        n.conditions[1] = Box::new(Group {
            name: "N2".into(),
            description: "planted: three parts".into(),
            parts: vec![
                labelled("no Q1", remove("N2a", harmless.clone())),
                labelled(
                    "no longitudinal X X term",
                    remove("N2b", longitudinal.clone()),
                ),
                labelled("no X box X term", remove("N2c", boxed.clone())),
            ],
        });
        n
    };
    let (off, _) = refusals(model, &ctx, &x, &norm);
    eprintln!(
        "EVIDENCE typed (i): failing {}, failing_part {:?}",
        off.failing, off.failing_part
    );
    assert_eq!(off.failing, "N2");
    assert_eq!(
        off.failing_part,
        FailingPart::Jointly(vec![
            part("no longitudinal X X term"),
            part("no X box X term")
        ])
    );
    let text = off.to_string();
    assert!(text.contains("only when its parts of gauge factor X (leg class X X: no longitudinal X X term) and of gauge factor X (leg class X X: no X box X term) are taken together"), "{text}");
}
