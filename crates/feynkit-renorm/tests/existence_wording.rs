//! What the restoring solve reports about EXISTENCE says exactly what was tested. A solution under the
//! normalisation exists iff `-X in b(U)` (`U` the span the conditions allow; the necessary and sufficient test);
//! `-X in b(span Q)` is necessary for every normalisation; "`X` vanishes in the classes listed for the existence
//! conditions" (called the class condition here) is not necessary, not sufficient in general, and decides nothing.
//! One test per case, through the loop's door ([`restoring_solve`]), checking only the TEXT of results and
//! refusals:
//!
//! (a) a solution exists and the class condition holds; (b) a solution exists although the class condition fails;
//! (c) no solution under (N1)-(N4) but one with a relaxed condition: refused, saying so with the measured
//! component (fallback on: the loop's own rule; fallback off: the solve's refusal); (d) `-X` outside `b(span Q)`:
//! its own refusal; (e) not unique. Step 2 of the package (the request 9 (c)): (f) a failure planted in the part
//! of gauge factor `X` of N2 names that factor and the part's leg class, not only "N2";
//! (g) the same in N3.
//!
//! Data: the flavoured toy (the oracle's `Q`, its existence conditions from the toy's own solve) and chiral QED
//! (bases computed by the crate) for (d). `X = -m b(Q_k)` with `m` a monomial of `Q_k`'s support (then
//! `DeltaS = m Q_k` solves `b DeltaS = -X` when `Q_k` is allowed).

mod matching_support;
mod orders_support;

use std::collections::BTreeSet;

use feynkit_renorm::{
    fields::FieldKind,
    functional::LocalFunctional,
    matching::OrderContext,
    order_loop::restoring_solve,
    params::GaussianRational,
    remainders::BstarError,
    spec::Model,
    st_solve::{
        ClassCondition, Condition, ElementCondition, Mode, Normalisation, standard_normalisation,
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

/// `-m b(Q_k)`, `m` the first monomial of `Q_k`'s support.
fn minus_b(model: &Model, ctx: &OrderContext, name: &str) -> LocalFunctional {
    let qe = ctx
        .q()
        .elements
        .iter()
        .find(|e| e.name == name)
        .unwrap_or_else(|| panic!("no element {name}"));
    let img = ctx.image("b", &qe.name, &qe.functional).unwrap();
    assert!(!img.is_zero(), "b({name}) is zero");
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

/// The classes of a functional (sorted field names).
fn classes(model: &Model, f: &LocalFunctional) -> BTreeSet<Vec<String>> {
    f.leg_classes(model.fields())
        .unwrap()
        .iter()
        .map(|c| sorted(c))
        .collect()
}

/// The toy's existence conditions (direction, classes), from its own solve on the oracle's `X_1`.
fn existence_conditions(ctx: &OrderContext, model: &Model) -> Vec<(String, BTreeSet<Vec<String>>)> {
    let (_, x) = order_data(model, DATA);
    let rs = restoring_solve(ctx, &x, None, 6).unwrap();
    assert!(
        !rs.result.existence.is_empty(),
        "the toy has existence conditions"
    );
    rs.result
        .existence
        .iter()
        .map(|(d, cls)| (d.clone(), cls.iter().map(|c| sorted(c)).collect()))
        .collect()
}

/// The allowed elements of the toy's solution (non-zero `r_alpha` of the oracle run: they lie in `U`) with a
/// non-zero image, and the classes of the image.
fn allowed(model: &Model, ctx: &OrderContext) -> Vec<(String, BTreeSet<Vec<String>>)> {
    let run = run_results(RUN);
    run["restoring"]
        .as_object()
        .unwrap()
        .keys()
        .filter(|name| {
            let qe = ctx.q().elements.iter().find(|e| &e.name == *name).unwrap();
            !ctx.image("b", &qe.name, &qe.functional).unwrap().is_zero()
        })
        .map(|name| (name.clone(), classes(model, &minus_b(model, ctx, name))))
        .collect()
}

/// (a) and (b): a solution exists (strict, unique) whether or not `X` vanishes in the classes of the existence
/// conditions: the solve never reads the class condition as a decision.
#[test]
fn exists_with_and_without_the_class_condition() {
    let (model, ctx) = toy();
    let ex = existence_conditions(&ctx, model);
    let listed: BTreeSet<Vec<String>> = ex.iter().flat_map(|(_, c)| c.iter().cloned()).collect();
    let candidates = allowed(model, &ctx);
    // (a) X vanishes in every listed class: the class condition holds
    let (a, _) = candidates
        .iter()
        .find(|(_, c)| c.is_disjoint(&listed))
        .expect("an allowed element whose image avoids every listed class");
    let rs = restoring_solve(&ctx, &minus_b(model, &ctx, a), None, 6)
        .unwrap_or_else(|e| panic!("(a) {a}: {e}"));
    assert!(rs.result.unique() && rs.result.flag().is_none(), "(a) {a}");
    // (b) X does NOT vanish in a listed class: the class condition fails, a solution exists all the same
    let (b, bc) = candidates
        .iter()
        .find(|(_, c)| !c.is_disjoint(&listed))
        .expect("an allowed element whose image reaches a listed class");
    let hit: Vec<&Vec<String>> = bc.intersection(&listed).collect();
    assert!(!hit.is_empty());
    let rs = restoring_solve(&ctx, &minus_b(model, &ctx, b), None, 6)
        .unwrap_or_else(|e| panic!("(b) {b} (X non-zero in {hit:?}): {e}"));
    assert!(rs.result.unique() && rs.result.flag().is_none(), "(b) {b}");
    eprintln!(
        "EVIDENCE (a): X = -m b({a}) solved; (b): X = -m b({b}) solved although X is non-zero in {hit:?}"
    );
}

/// (c) `X = -m b(Q_k)` with `Q_k` the first existence direction: NO solution under (N1)-(N4), one with (N4)
/// relaxed. Fallback on (the loop's rule): refused, the text says that no solution exists under the stated
/// conditions, names the test, the measured component (the direction) and that a solution exists under the
/// relaxed ones. Fallback off: the solve's refusal says the same for the conditions imposed in full.
#[test]
fn no_solution_under_n4_one_relaxed_is_refused_saying_so() {
    let (model, ctx) = toy();
    let ex = existence_conditions(&ctx, model);
    let (dir, _) = ex
        .iter()
        .find(|(d, _)| ctx.q().elements.iter().any(|e| &e.name == d))
        .expect("an existence direction that is one element");
    let x = minus_b(model, &ctx, dir);
    // fallback on: the loop's default normalisation
    let err = restoring_solve(&ctx, &x, None, 6).unwrap_err().to_string();
    eprintln!("EVIDENCE (c, fallback on): {err}");
    for want in [
        "NO SOLUTION under the normalisation conditions N1, N2, N3, N4 imposed in full",
        "the necessary and sufficient test -X in b(U) fails from N4 on",
        "the measured component: -X has a non-zero component modulo b(U) (in the solve's greedy complement basis of b(span Q)/b(U) from the condition rows and Q, at the analysis point) along 1 direction(s)",
        &format!("b({dir})"),
        "a solution exists only under the relaxed conditions: RELAXED NORMALISATION: N4",
        "its coefficients on the elements of the dropped equations",
        "the loop takes the strict normalisation only (refused",
    ] {
        assert!(err.contains(want), "(c) missing {want:?} in: {err}");
    }
    // fallback off: the solve's own refusal
    let strict = standard_normalisation(model, Mode::Full, false).unwrap();
    let err = restoring_solve(&ctx, &x, Some(&strict), 6)
        .unwrap_err()
        .to_string();
    eprintln!("EVIDENCE (c, fallback off): {err}");
    for want in [
        "NO SOLUTION under the normalisation conditions N1, N2, N3, N4 imposed in full",
        "fails from N4 on",
        &format!("b({dir})"),
        "(refused)",
    ] {
        assert!(
            err.contains(want),
            "(c, fallback off) missing {want:?} in: {err}"
        );
    }
    assert!(!err.contains("RELAXED"), "{err}");
}

/// (d) `-X` outside `b(span Q)` (the one-leg abelian-ghost operator added to a restorable breaking, chiral QED):
/// its own refusal, saying that no solution exists under any normalisation.
#[test]
fn outside_b_span_q_is_its_own_refusal() {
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
    let ctx = OrderContext::new(&model, 1, q.clone(), Some(n.clone()), None).unwrap();
    let ghost = n
        .elements
        .iter()
        .find(|e| e.classes.len() == 1 && e.classes[0].len() == 1)
        .expect("a one-leg breaking operator");
    match restoring_solve(&ctx, &ghost.functional, None, 6) {
        Err(BstarError::Identity(m)) => {
            eprintln!("EVIDENCE (d): {m}");
            for want in [
                "not b-exact",
                "-X is outside b(span Q)",
                "no solution exists under any normalisation",
            ] {
                assert!(m.contains(want), "(d) missing {want:?} in: {m}");
            }
        }
        other => panic!("(d) not refused as outside b(span Q): {other:?}"),
    }
}

/// (e) no conditions at all: the closed directions stay; refused as not unique (a solution exists).
#[test]
fn not_unique_is_refused_as_such() {
    let (model, ctx) = toy();
    let (_, x) = order_data(model, DATA);
    let none = Normalisation {
        conditions: Vec::new(),
        mode: Mode::Full,
        fallback: false,
    };
    let err = restoring_solve(&ctx, &x, Some(&none), 6)
        .unwrap_err()
        .to_string();
    eprintln!("EVIDENCE (e): {err}");
    assert!(err.contains("not unique"), "(e) {err}");
    assert!(!err.contains("NO SOLUTION"), "(e) {err}");
}

/// The toy's (N1)-(N4) with a planted condition `P` between N1 and N2, fallback as given.
fn planted(model: &Model, p: Box<dyn Condition>, fallback: bool) -> Normalisation {
    let mut norm = standard_normalisation(model, Mode::Full, fallback).unwrap();
    norm.conditions.insert(1, p);
    norm
}

/// (f)'s plant: `P` removes the degree-2 `X X` elements other than `Q5[X X]` (`X_nu box X_nu`, the transverse
/// kinetic structure; the others are `Q4[X X]` (`X_nu d_nu d.X`) and the flavour-weighted copies of both), so that
/// `b(Q5)` is reached in the allowed span only through `Q5`; N2's part of the gauge factor `X` removes its
/// transverse two-point term: `X = -m b(Q5)` passes N1 and `P` and fails at N2.
fn plant_n2(ctx: &OrderContext) -> (Box<dyn Condition>, &'static str) {
    let keep = "Q5[X X]";
    let xx = vec![vec!["X".to_owned(), "X".to_owned()]];
    assert!(ctx.q().elements.iter().any(|e| e.name == keep), "{keep}");
    let others: Vec<String> = ctx
        .q()
        .elements
        .iter()
        .filter(|e| e.classes == xx && e.degree == Some(2) && e.name != keep)
        .map(|e| e.name.clone())
        .collect();
    assert!(!others.is_empty());
    let p = ElementCondition {
        name: "P".into(),
        description: "planted: no degree-2 X X element other than Q5[X X]".into(),
        elements: others,
    };
    (Box::new(p), keep)
}

/// (g)'s plant: `P` removes every class with a matter field (fermion or scalar; the pure-matter classes are
/// N1's already), so that `b(Q10[gh_X src_X])` (`gh_X d.(b src_X)`, the currents of `b src_X`) is reached in the
/// allowed span only through the `gh_X src_X` elements, which N3's part of the gauge factor `X` removes:
/// `X = -m b(Q10)` passes N1, `P` and N2 and fails at N3.
fn plant_n3() -> (Box<dyn Condition>, &'static str) {
    let p = ClassCondition {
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
    };
    (Box::new(p), "Q10[gh_X src_X]")
}

/// The refusal of a planted failure, fallback off (the solve's own) and on (the loop's rule): the plant fails at
/// `stage` (checked first: this holds before the change too), and the text names the part (fails before).
fn planted_refusals(
    model: &Model,
    ctx: &OrderContext,
    plant: &dyn Fn() -> (Box<dyn Condition>, &'static str),
    stage: &str,
    part: &str,
) {
    let (_, element) = plant();
    let x = minus_b(model, ctx, element);
    for fallback in [false, true] {
        let norm = planted(model, plant().0, fallback);
        let err = restoring_solve(ctx, &x, Some(&norm), 6)
            .unwrap_err()
            .to_string();
        eprintln!("EVIDENCE ({stage}, fallback {fallback}): {err}");
        // fallback off: the conditions up to the failing one; on: every stated condition
        let stated = ["N1", "P", "N2", "N3", "N4"];
        let upto = if fallback {
            stated.len()
        } else {
            stated.iter().position(|c| *c == stage).unwrap() + 1
        };
        for want in [
            &format!(
                "NO SOLUTION under the normalisation conditions {} imposed in full",
                stated[..upto].join(", ")
            ),
            &format!("the necessary and sufficient test -X in b(U) fails from {stage} on"),
        ] {
            assert!(
                err.contains(want.as_str()),
                "the plant ({stage}, fallback {fallback}): missing {want:?} in: {err}"
            );
        }
        if fallback {
            let relaxed = format!(
                "a solution exists only under the relaxed conditions: RELAXED NORMALISATION: {stage}"
            );
            assert!(
                err.contains(&relaxed),
                "the plant ({stage}, fallback on): missing {relaxed:?} in: {err}"
            );
        }
        let want = format!("fails from {stage} on, at its part of {part}");
        assert!(
            err.contains(&want),
            "({stage}, fallback {fallback}) the part is not named: missing {want:?} in: {err}"
        );
    }
}

/// (f) a failure planted in the part of the gauge factor `X` of N2 (`X = -m b(Q5[X X])` after the plant `P`):
/// refused, naming N2's part of `X` with its leg class (before the change: only "N2").
#[test]
fn a_failure_planted_in_n2_names_its_gauge_factor() {
    let (model, ctx) = toy();
    planted_refusals(
        model,
        &ctx,
        &|| plant_n2(&ctx),
        "N2",
        "gauge factor X (leg class X X: two-point X part of DeltaS longitudinal (no transverse kinetic term))",
    );
}

/// (g) a failure planted in the part of the gauge factor `X` of N3 (`X = -m b(Q10[gh_X src_X])` after the plant
/// `P`): refused, naming N3's part of `X` with its leg class (before the change: only "N3").
#[test]
fn a_failure_planted_in_n3_names_its_gauge_factor() {
    let (model, ctx) = toy();
    planted_refusals(
        model,
        &ctx,
        &plant_n3,
        "N3",
        "gauge factor X (leg class gh_X src_X: no gauge-source ghost two-point term rhotilde.d omega of X)",
    );
}
