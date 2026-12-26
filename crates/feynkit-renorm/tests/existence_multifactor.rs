//! The parts of N2 and N3 ([`Condition::rows_by_part`], [`ConditionPart`]) and the failing part of a refusal
//! ([`NoSolution::failing_part`]) on a model with SEVERAL gauge factors: one non-abelian factor and two abelian
//! factors with kinetic mixing (`W`: SU(2), `A`, `B`: U(1), declared in this order; complex scalars `chi` charged
//! under `A` only and `phi` under `B` only, both neutral under `W`; bases computed by the crate). A matter field
//! per abelian factor: without one the coupling of a free factor has no loop weight and the order context refuses
//! the model. Two scalars, not one charged under both: with one, `b` of the mixed ghost-source term `src_A. d
//! gh_B` is proportional to that of `src_B. d gh_B`, and the relaxed solve of (2'') with the fallback (N3 and N4
//! relaxed) is not unique and fails its reconstruction (a grading refusal naming `Q[gh_B src_A]`; step 2b's
//! development run `dev2`).
//!
//! (1) The parts of N2 (`W`, `A`, `B`, the mixing `A B`) and of N3 (the ghost-source two-point terms of `W`, `A`,
//! `B`, then the antisymmetric vertex of `W`) with their labels and their exact rows: each part's rows of the
//! stacked matrix are the rows of its own condition (`Group` offsets > 0 included). (2) A failure planted in a
//! factor that is NOT the first (`B`) of N2 and of N3, and in the mixing part of N2, names only that part
//! (through the solve, fallback off and on). (3) A child of a `Group` without parts of its own is one part with
//! no factor named (a child without rows is left out); a child's part naming a row the child does not have is
//! refused, also through the solve.
//!
//! The plants are those of `tests/existence_typed.rs` (f) and (g), moved to the factor `B`: `X = -m b(Q_k)`
//! (`m` a monomial of `Q_k`'s support; `DeltaS = m Q_k` solves `b DeltaS = -X` when `Q_k` is allowed), and a
//! planted condition `P` between N1 and N2 removes the other elements whose images reach `b(Q_k)`.

mod orders_support;

use feynkit_renorm::{
    bases::counterterm_basis,
    brst::Brst,
    exact::PrimeField,
    fields::FieldKind,
    fingerprint::{Fingerprinter, ISign},
    functional::LocalFunctional,
    matching::{Basis, FunctionalData, MatchingError, OrderContext},
    params::{GaussianRational, ParametricMatrix},
    spec::Model,
    st_solve::{
        ClassCondition, Condition, ConditionPart, ElementCondition, ExistenceOutcome, FailingPart,
        Group, Labelled, Mode, NoSolution, Normalisation, PartRows, RestoringResult, StError,
        antisymmetric_vertex, solve_restoring, standard_normalisation, transverse_two_point,
    },
};

/// One non-abelian and two abelian factors (kinetic mixing of `A` and `B` allowed), a scalar charged under each
/// abelian factor.
const MODEL: &str = r#"
name = "three_factors"
generations = 1

[gauge]
W = { group = "SU(2)", coupling = "g" }
A = { group = "U(1)", coupling = "ga" }
B = { group = "U(1)", coupling = "gb" }

[scalars]
chi = { complex = true, A = "1" }
phi = { complex = true, B = "1" }

[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
"#;

fn three() -> (&'static Model, OrderContext<'static>) {
    let model: &'static Model = Box::leak(Box::new(Model::from_toml(MODEL).unwrap()));
    let fp = Fingerprinter::new(model, PrimeField::standard(), 4).unwrap();
    let q = Basis::from_operator_basis(&counterterm_basis(model, &fp, 1).unwrap());
    let ctx = OrderContext::new(model, 1, q, None, None).unwrap();
    (model, ctx)
}

fn s(v: &[&str]) -> Vec<String> {
    v.iter().map(|x| (*x).to_owned()).collect()
}

fn part(factors: &[&str], leg_class: &[&str], description: &str) -> ConditionPart {
    ConditionPart {
        factors: s(factors),
        leg_class: s(leg_class),
        description: description.to_owned(),
    }
}

/// Two points of the parameters (none when the space is empty).
fn points(ctx: &OrderContext) -> Vec<Vec<u64>> {
    if ctx.space.is_empty() {
        vec![Vec::new()]
    } else {
        ctx.space.random_points(&ctx.prime(0).expect("the first prime at the admitted offset 0"), 2, 4242)
    }
}

/// The indices of the elements of `Q` living in `class`.
fn in_class(ctx: &OrderContext, class: &[String]) -> Vec<usize> {
    ctx.q()
        .elements
        .iter()
        .enumerate()
        .filter(|(_, e)| e.classes.iter().any(|c| c.as_slice() == class))
        .map(|(k, _)| k)
        .collect()
}

/// Unit rows on the given elements.
fn unit_rows(n: usize, elements: &[usize]) -> Vec<Vec<u64>> {
    elements
        .iter()
        .map(|k| {
            let mut r = vec![0; n];
            r[*k] = 1;
            r
        })
        .collect()
}

fn ranges(rows: &[usize]) -> String {
    match (rows.first(), rows.last()) {
        (Some(a), Some(b)) => format!("{a}..={b} ({} rows)", rows.len()),
        _ => "none".to_owned(),
    }
}

/// (1) The parts of N2 and N3 of three factors: labels, rows (exact), and the rows of the stack equal to those
/// of each part's own condition. Every mismatch is collected and printed before the assertion.
#[test]
fn the_parts_of_n2_and_n3_of_three_factors_have_their_labels_and_exact_rows() {
    let (model, ctx) = three();
    let factors: Vec<&str> = model.group().factors().iter().map(|f| f.name()).collect();
    assert_eq!(factors, ["W", "A", "B"], "the factors in declaration order");
    let fp = ctx.fingerprinter(&ctx.prime(0).expect("the first prime at the admitted offset 0"), 4, ISign::Plus).unwrap();
    let q = ctx.q();
    let nv = ctx.space.len();
    let pts = points(&ctx);
    let norm = standard_normalisation(model, Mode::Full, false).unwrap();
    let mut bad: Vec<String> = Vec::new();
    let at = |m: &ParametricMatrix, rows: &[usize]| -> Vec<Vec<Vec<u64>>> {
        let sub = m.rows(rows).padded(nv);
        pts.iter().map(|p| sub.at(p)).collect()
    };
    // ---- N2: per factor, then the mixing of the two abelian factors
    let n2 = &norm.conditions[1];
    assert_eq!(n2.name(), "N2");
    let (m2, p2) = n2.rows_by_part(&ctx, q, &fp).unwrap();
    for p in &p2 {
        eprintln!(
            "EVIDENCE multi N2 part: factors {:?}, leg_class {:?}, rows {}, description {:?}",
            p.part.factors,
            p.part.leg_class,
            ranges(&p.rows),
            p.part.description
        );
    }
    let kinetic =
        |a: &str| format!("two-point {a} part of DeltaS longitudinal (no transverse kinetic term)");
    let want2: Vec<(ConditionPart, &str, Option<&str>)> = vec![
        (part(&["W"], &["W", "W"], &kinetic("W")), "W", None),
        (part(&["A"], &["A", "A"], &kinetic("A")), "A", None),
        (part(&["B"], &["B", "B"], &kinetic("B")), "B", None),
        (
            part(
                &["A", "B"],
                &["A", "B"],
                "two-point A B part of DeltaS longitudinal (no transverse kinetic mixing)",
            ),
            "A",
            Some("B"),
        ),
    ];
    if p2.len() != want2.len() {
        bad.push(format!("N2: {} parts, expected {}", p2.len(), want2.len()));
    }
    let mut offset = 0;
    for (k, (want, f, other)) in want2.iter().enumerate() {
        let own = transverse_two_point(model, f, *other).unwrap();
        let own_m = own.rows(&ctx, q, &fp).unwrap();
        // independent count: the elements of the class with at least one derivative, plus the margin
        let count = q
            .elements
            .iter()
            .filter(|e| e.classes.contains(&want.leg_class) && e.degree.is_none_or(|d| d >= 1))
            .count()
            + ctx.margin;
        assert!(
            count > ctx.margin,
            "N2 {:?}: no element of the class",
            want.leg_class
        );
        if own_m.shape().0 != count {
            bad.push(format!(
                "N2 {:?}: own rows {} != {count}",
                want.leg_class,
                own_m.shape().0
            ));
        }
        let expected = PartRows {
            part: want.clone(),
            rows: (offset..offset + count).collect(),
        };
        match p2.get(k) {
            Some(got) if *got == expected => {
                let all: Vec<usize> = (0..own_m.shape().0).collect();
                if at(&m2, &got.rows) != at(&own_m, &all) {
                    bad.push(format!(
                        "N2 {:?}: the stacked rows differ from the part's own",
                        want.leg_class
                    ));
                }
            }
            got => bad.push(format!(
                "N2 part {k}: got {:?}, expected {:?} rows {}",
                got.map(|g| (&g.part, ranges(&g.rows))),
                expected.part,
                ranges(&expected.rows)
            )),
        }
        offset += count;
    }
    if offset != m2.shape().0 {
        bad.push(format!(
            "N2: the parts cover {offset} rows of {}",
            m2.shape().0
        ));
    }
    if p2
        .get(2)
        .is_none_or(|p| p.rows.first().is_none_or(|r| *r == 0))
    {
        bad.push("N2: the part of B does not start at an offset > 0".into());
    }
    // ---- N3: the ghost-source two-point terms per factor (one class condition), then the vertex of W
    let n3 = &norm.conditions[2];
    assert_eq!(n3.name(), "N3");
    let (m3, p3) = n3.rows_by_part(&ctx, q, &fp).unwrap();
    for p in &p3 {
        eprintln!(
            "EVIDENCE multi N3 part: factors {:?}, leg_class {:?}, rows {}, description {:?}",
            p.part.factors,
            p.part.leg_class,
            ranges(&p.rows),
            p.part.description
        );
    }
    let two_point: Vec<Vec<String>> = ["W", "A", "B"]
        .iter()
        .map(|f| vec![format!("gh_{f}"), format!("src_{f}")])
        .collect();
    // the class condition's rows: one unit row per element living in one of the classes, in basis order
    let sel: Vec<usize> = q
        .elements
        .iter()
        .enumerate()
        .filter(|(_, e)| e.classes.iter().any(|c| two_point.contains(c)))
        .map(|(k, _)| k)
        .collect();
    let mut covered = 0;
    for (k, (f, cls)) in ["W", "A", "B"].iter().zip(&two_point).enumerate() {
        let elements = in_class(&ctx, cls);
        assert!(!elements.is_empty(), "N3: no element in {cls:?}");
        let rows: Vec<usize> = (0..sel.len())
            .filter(|r| elements.contains(&sel[*r]))
            .collect();
        covered += rows.len();
        let expected = PartRows {
            part: ConditionPart {
                factors: s(&[*f]),
                leg_class: cls.clone(),
                description: format!(
                    "no gauge-source ghost two-point term rhotilde.d omega of {f}"
                ),
            },
            rows: rows.clone(),
        };
        match p3.get(k) {
            Some(got) if *got == expected => {
                let want_rows: Vec<Vec<Vec<u64>>> =
                    pts.iter().map(|_| unit_rows(q.len(), &elements)).collect();
                if at(&m3, &got.rows) != want_rows {
                    bad.push(format!(
                        "N3 {cls:?}: the rows are not the unit rows of its elements"
                    ));
                }
            }
            got => bad.push(format!(
                "N3 part {k}: got {:?}, expected {:?} rows {:?}",
                got.map(|g| (&g.part, &g.rows)),
                expected.part,
                expected.rows
            )),
        }
    }
    if covered != sel.len() {
        bad.push(format!(
            "N3: the two-point parts cover {covered} of {} rows",
            sel.len()
        ));
    }
    let vertex = antisymmetric_vertex(model, "W").unwrap();
    let vertex_m = vertex.rows(&ctx, q, &fp).unwrap();
    let vcls = s(&["W", "gh_W", "src_W"]);
    let vcount = in_class(&ctx, &vcls).len() + ctx.margin;
    assert!(vcount > ctx.margin, "N3: no element in {vcls:?}");
    if vertex_m.shape().0 != vcount {
        bad.push(format!(
            "N3 vertex: own rows {} != {vcount}",
            vertex_m.shape().0
        ));
    }
    let expected = PartRows {
        part: part(
            &["W"],
            &["W", "gh_W", "src_W"],
            "no (src_W, W, gh_W) term antisymmetric in the adjoint indices",
        ),
        rows: (sel.len()..sel.len() + vcount).collect(),
    };
    match p3.get(3) {
        Some(got) if *got == expected => {
            let all: Vec<usize> = (0..vertex_m.shape().0).collect();
            if at(&m3, &got.rows) != at(&vertex_m, &all) {
                bad.push("N3 vertex: the stacked rows differ from the part's own".into());
            }
        }
        got => bad.push(format!(
            "N3 part 3: got {:?}, expected {:?} rows {}",
            got.map(|g| (&g.part, ranges(&g.rows))),
            expected.part,
            ranges(&expected.rows)
        )),
    }
    if p3.len() != 4 {
        bad.push(format!("N3: {} parts, expected 4", p3.len()));
    }
    if sel.len() + vcount != m3.shape().0 {
        bad.push(format!(
            "N3: the parts cover {} rows of {}",
            sel.len() + vcount,
            m3.shape().0
        ));
    }
    assert!(!sel.is_empty(), "the vertex part starts at an offset > 0");
    assert!(bad.is_empty(), "MISMATCHES:\n{}", bad.join("\n"));
}

/// `-m b(Q_k)`, `m` the first monomial of `Q_k`'s support.
fn minus_b(model: &Model, ctx: &OrderContext, name: &str) -> LocalFunctional {
    let qe = ctx.q().elements.iter().find(|e| e.name == name).unwrap();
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

/// (N1)-(N4) with a planted condition `P` between N1 and N2.
fn planted(model: &Model, p: Box<dyn Condition>, fallback: bool) -> Normalisation {
    let mut norm = standard_normalisation(model, Mode::Full, fallback).unwrap();
    norm.conditions.insert(1, p);
    norm
}

fn remove(name: &str, elements: Vec<String>) -> Box<dyn Condition> {
    Box::new(ElementCondition {
        name: name.into(),
        description: format!("planted: no {elements:?}"),
        elements,
    })
}

/// The typed refusal, fallback off (`StError::NoSolution`) and on (`OnlyRelaxed`'s `stated`): the same failing
/// condition and part. Before it, the reference: (N1)-(N4) without the plant admit a solution (the plant is
/// what makes the test fail).
fn refusals(
    model: &Model,
    ctx: &OrderContext,
    x: &LocalFunctional,
    norm: &dyn Fn(bool) -> Normalisation,
) -> NoSolution {
    let strict = standard_normalisation(model, Mode::Full, false).unwrap();
    let reference = solve(model, ctx, x.clone(), Some(&strict)).unwrap();
    assert!(
        matches!(reference.outcome, ExistenceOutcome::Exists(_)),
        "without the plant a solution exists"
    );
    let off = match solve(model, ctx, x.clone(), Some(&norm(false))) {
        Err(StError::NoSolution(e)) => *e,
        other => panic!("fallback off: {other:?}"),
    };
    let on = solve(model, ctx, x.clone(), Some(&norm(true))).unwrap();
    let ExistenceOutcome::OnlyRelaxed { stated, .. } = on.outcome else {
        panic!("fallback on: not OnlyRelaxed");
    };
    assert_eq!(stated.failing, off.failing);
    assert_eq!(
        stated.failing_part, off.failing_part,
        "the same part with and without the fallback"
    );
    assert!(!off.test.exists() && !stated.test.exists());
    off
}

/// The degree-2 elements of a two-gauge-field class, and among them the one(s) that the class's own N2
/// condition constrains (a non-zero column of its rows: a transverse part).
fn degree_two(
    model: &Model,
    ctx: &OrderContext,
    a: &str,
    b: Option<&str>,
) -> (Vec<String>, Vec<String>) {
    let fp = ctx.fingerprinter(&ctx.prime(0).expect("the first prime at the admitted offset 0"), 4, ISign::Plus).unwrap();
    let own = transverse_two_point(model, a, b).unwrap();
    let class = own.leg_class.clone();
    let deg2: Vec<usize> = ctx
        .q()
        .elements
        .iter()
        .enumerate()
        .filter(|(_, e)| e.classes == vec![class.clone()] && e.degree == Some(2))
        .map(|(k, _)| k)
        .collect();
    let m = own.rows(ctx, ctx.q(), &fp).unwrap().padded(ctx.space.len());
    let rows: Vec<Vec<Vec<u64>>> = points(ctx).iter().map(|p| m.at(p)).collect();
    let names = |ks: &[usize]| -> Vec<String> {
        ks.iter()
            .map(|k| ctx.q().elements[*k].name.clone())
            .collect()
    };
    let seen: Vec<usize> = deg2
        .iter()
        .copied()
        .filter(|k| rows.iter().any(|r| r.iter().any(|row| row[*k] != 0)))
        .collect();
    (names(&deg2), names(&seen))
}

/// (2) N2, factor `B` (the third factor): `P` = no degree-2 `B B` element other than the one N2's part of `B`
/// constrains; `X = -m b(that element)`. Fails at N2's part of `B` alone, named alone (fallback off and on).
#[test]
fn a_failure_planted_in_n2_at_factor_b_names_only_b() {
    let (model, ctx) = three();
    let (deg2, seen) = degree_two(model, &ctx, "B", None);
    eprintln!(
        "EVIDENCE multi N2 at B: degree-2 B B elements {deg2:?}, constrained by N2's part of B {seen:?}"
    );
    assert_eq!(seen.len(), 1, "one transverse degree-2 B B element");
    let keep = seen[0].clone();
    let others: Vec<String> = deg2.iter().filter(|n| **n != keep).cloned().collect();
    assert!(
        !others.is_empty(),
        "a longitudinal degree-2 B B element to remove"
    );
    let x = minus_b(model, &ctx, &keep);
    let off = refusals(model, &ctx, &x, &|fb| {
        planted(model, remove("P", others.clone()), fb)
    });
    eprintln!(
        "EVIDENCE multi N2 at B: failing {}, failing_part {:?}",
        off.failing, off.failing_part
    );
    eprintln!("EVIDENCE multi N2 at B text: {off}");
    assert_eq!(off.failing, "N2");
    assert_eq!(
        off.failing_part,
        FailingPart::One(part(
            &["B"],
            &["B", "B"],
            "two-point B part of DeltaS longitudinal (no transverse kinetic term)"
        ))
    );
    assert_eq!(off.failing_part.factors(), ["B"]);
    let text = off.to_string();
    assert!(
        text.contains("fails from N2 on, at its part of gauge factor B (leg class B B: two-point B part of DeltaS longitudinal (no transverse kinetic term)) (the test fails with that part alone after the conditions before N2)"),
        "{text}"
    );
}

/// (2') N2, the mixing part of `A` and `B`: `P` = no degree-2 `A B` element other than the one the mixing part
/// constrains; `X = -m b(that element)`. Fails at the mixing part alone: both factors named, nothing else.
#[test]
fn a_failure_planted_in_the_mixing_part_of_n2_names_a_and_b() {
    let (model, ctx) = three();
    let (deg2, seen) = degree_two(model, &ctx, "A", Some("B"));
    eprintln!(
        "EVIDENCE multi N2 at A B: degree-2 A B elements {deg2:?}, constrained by the mixing part {seen:?}"
    );
    assert_eq!(seen.len(), 1, "one transverse degree-2 A B element");
    let keep = seen[0].clone();
    let others: Vec<String> = deg2.iter().filter(|n| **n != keep).cloned().collect();
    assert!(
        !others.is_empty(),
        "a longitudinal degree-2 A B element to remove"
    );
    let x = minus_b(model, &ctx, &keep);
    let off = refusals(model, &ctx, &x, &|fb| {
        planted(model, remove("P", others.clone()), fb)
    });
    eprintln!(
        "EVIDENCE multi N2 at A B: failing {}, failing_part {:?}",
        off.failing, off.failing_part
    );
    eprintln!("EVIDENCE multi N2 at A B text: {off}");
    assert_eq!(off.failing, "N2");
    assert_eq!(
        off.failing_part,
        FailingPart::One(part(
            &["A", "B"],
            &["A", "B"],
            "two-point A B part of DeltaS longitudinal (no transverse kinetic mixing)"
        ))
    );
    assert_eq!(off.failing_part.factors(), ["A", "B"]);
    let text = off.to_string();
    assert!(
        text.contains("fails from N2 on, at its part of gauge factors A and B (leg class A B: two-point A B part of DeltaS longitudinal (no transverse kinetic mixing))"),
        "{text}"
    );
}

/// (2'') N3, factor `B`: `P` = no class with a matter field; `X = -m b(Q_k)` with `Q_k` the ghost-source
/// two-point term of `B` (its image lives in classes with `phi`, reached by no other allowed element). Fails at
/// N3's two-point part of `B` alone, named alone (not `W`, `A`, nor the vertex of `W`).
#[test]
fn a_failure_planted_in_n3_at_factor_b_names_only_b() {
    let (model, ctx) = three();
    let cls = s(&["gh_B", "src_B"]);
    let candidates: Vec<String> = in_class(&ctx, &cls)
        .iter()
        .map(|k| ctx.q().elements[*k].clone())
        .filter(|e| e.classes == vec![cls.clone()])
        .filter(|e| !ctx.image("b", &e.name, &e.functional).unwrap().is_zero())
        .map(|e| e.name)
        .collect();
    eprintln!("EVIDENCE multi N3 at B: elements of {cls:?} with a non-zero image {candidates:?}");
    assert_eq!(
        candidates.len(),
        1,
        "one ghost-source two-point term of B with an image"
    );
    let x = minus_b(model, &ctx, &candidates[0]);
    let matter = || -> Box<dyn Condition> {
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
    };
    let off = refusals(model, &ctx, &x, &|fb| planted(model, matter(), fb));
    eprintln!(
        "EVIDENCE multi N3 at B: failing {}, failing_part {:?}",
        off.failing, off.failing_part
    );
    eprintln!("EVIDENCE multi N3 at B text: {off}");
    assert_eq!(off.failing, "N3");
    assert_eq!(
        off.failing_part,
        FailingPart::One(part(
            &["B"],
            &["gh_B", "src_B"],
            "no gauge-source ghost two-point term rhotilde.d omega of B"
        ))
    );
    assert_eq!(off.failing_part.factors(), ["B"]);
    let text = off.to_string();
    assert!(
        text.contains("fails from N3 on, at its part of gauge factor B (leg class gh_B src_B: no gauge-source ghost two-point term rhotilde.d omega of B) (the test fails with that part alone after the conditions before N3)"),
        "{text}"
    );
}

/// (3) A `Group` with a labelled child, a child without rows and a child without parts of its own: the
/// labelled child's part with its rows, the empty child left out, the unlabelled child one part with no factor
/// and no leg class named (its own description), its rows shifted after the labelled child's.
#[test]
fn an_unlabelled_child_of_a_group_is_one_part_without_a_factor() {
    let (_, ctx) = three();
    let fp = ctx.fingerprinter(&ctx.prime(0).expect("the first prime at the admitted offset 0"), 4, ISign::Plus).unwrap();
    let q = ctx.q();
    let e: Vec<String> = q.elements.iter().take(3).map(|e| e.name.clone()).collect();
    let labelled = part(&["A"], &["A", "A"], "a labelled child");
    let g = Group {
        name: "G".into(),
        description: "planted: three children".into(),
        parts: vec![
            Box::new(Labelled {
                part: labelled.clone(),
                condition: remove("G1", vec![e[0].clone(), e[1].clone()]),
            }),
            remove("G2", Vec::new()),
            remove("G3", vec![e[2].clone()]),
        ],
    };
    let (m, parts) = g.rows_by_part(&ctx, q, &fp).unwrap();
    eprintln!("EVIDENCE multi group: {parts:?}");
    assert_eq!(
        parts,
        vec![
            PartRows {
                part: labelled,
                rows: vec![0, 1],
            },
            PartRows {
                part: ConditionPart {
                    factors: Vec::new(),
                    leg_class: Vec::new(),
                    description: format!("planted: no {:?}", vec![e[2].clone()]),
                },
                rows: vec![2],
            },
        ]
    );
    assert_eq!(m.shape(), (3, q.len()));
    let idx: Vec<usize> = e.iter().map(|n| q.index(n).unwrap()).collect();
    for p in points(&ctx) {
        assert_eq!(m.padded(ctx.space.len()).at(&p), unit_rows(q.len(), &idx));
    }
}

/// A child whose part names a row it does not have (row 2 of a two-row child).
struct Misnumbered(ElementCondition);

impl Condition for Misnumbered {
    fn name(&self) -> &str {
        "M"
    }
    fn description(&self) -> &str {
        "planted: a part naming row 2 of a two-row child"
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        self.0.rows(ctx, basis, fp)
    }
    fn rows_by_part(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<(ParametricMatrix, Vec<PartRows>), StError> {
        let m = self.0.rows(ctx, basis, fp)?;
        Ok((
            m,
            vec![PartRows {
                part: part(&["A"], &[], "misnumbered"),
                rows: vec![0, 2],
            }],
        ))
    }
}

/// (3') a child's part naming a row the child does not have is refused by the group (an internal error), not
/// shifted into the next child's rows, both by `rows_by_part` and `rows`, and through the solve (a refusal of
/// the matching layer, never a report).
#[test]
fn a_child_part_naming_a_row_the_child_lacks_is_refused() {
    let (model, ctx) = three();
    let fp = ctx.fingerprinter(&ctx.prime(0).expect("the first prime at the admitted offset 0"), 4, ISign::Plus).unwrap();
    let q = ctx.q();
    let e: Vec<String> = q.elements.iter().take(3).map(|e| e.name.clone()).collect();
    let group = || Group {
        name: "G".into(),
        description: "planted: a misnumbered child, then another".into(),
        parts: vec![
            Box::new(Misnumbered(ElementCondition {
                name: "M".into(),
                description: "two rows".into(),
                elements: vec![e[0].clone(), e[1].clone()],
            })),
            remove("G2", vec![e[2].clone()]),
        ],
    };
    let want = "the parts of G: a part of its child M names a row the child does not have";
    match group().rows_by_part(&ctx, q, &fp) {
        Err(StError::Matching(MatchingError::Layer(m))) => {
            eprintln!("EVIDENCE multi misnumbered: {m}");
            assert!(m.contains(want), "{m}");
        }
        other => panic!("refused expected: {other:?}"),
    }
    assert!(matches!(
        group().rows(&ctx, q, &fp),
        Err(StError::Matching(MatchingError::Layer(m))) if m.contains(want)
    ));
    // through the solve: X = -m b(Q_k) of an element with an image and a parameter monomial; the group in
    // place of N2
    let k = q
        .elements
        .iter()
        .find(|el| {
            !ctx.support(&el.functional).unwrap().is_empty()
                && !ctx.image("b", &el.name, &el.functional).unwrap().is_zero()
        })
        .unwrap()
        .name
        .clone();
    let x = minus_b(model, &ctx, &k);
    for fb in [false, true] {
        let mut norm = standard_normalisation(model, Mode::Full, fb).unwrap();
        norm.conditions[1] = Box::new(group());
        match solve(model, &ctx, x.clone(), Some(&norm)) {
            Err(StError::Matching(m)) => assert!(m.to_string().contains(want), "{m}"),
            other => panic!("fallback {fb}: a refusal of the matching layer expected: {other:?}"),
        }
    }
}
