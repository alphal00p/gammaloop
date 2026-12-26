//! The minimiser of vertex rules ([`feynkit_renorm::rules_min`]): the vertex of
//! the breaking, vector-like and chiral couplings, evanescent rules, the
//! Levi-Civita convention, and a planted wrong replacement caught by both
//! checks.

use feynkit_renorm::exact::PrimeField;
use feynkit_renorm::fingerprint::Representation;
use feynkit_renorm::rules_min::{
    check_equal, check_samples,
    lorentz::{FILE_EPSILON_SIGN, Shape, split_structure},
    minimise_document, poly,
};
use feynkit_renorm::store::json::Json;

fn lorentz(name: &str, spins: &[i64], s: &str) -> Json {
    Json::Object(vec![
        ("name".into(), Json::str(name)),
        (
            "spins".into(),
            Json::Array(spins.iter().map(|x| Json::Int(*x)).collect()),
        ),
        ("structure".into(), Json::str(s)),
    ])
}

fn coupling(name: &str, e: &str) -> Json {
    Json::Object(vec![
        ("name".into(), Json::str(name)),
        ("expression".into(), Json::str(e)),
        (
            "orders".into(),
            Json::Array(vec![Json::Array(vec![Json::str("GB"), Json::Int(1)])]),
        ),
        ("value".into(), Json::Null),
    ])
}

fn rule(name: &str, parts: &[&str], ls: &[&str], cs: &[Option<&str>]) -> Json {
    Json::Object(vec![
        ("name".into(), Json::str(name)),
        (
            "particles".into(),
            Json::Array(parts.iter().map(|p| Json::str(*p)).collect()),
        ),
        ("color_structures".into(), Json::Array(vec![Json::str("1")])),
        (
            "lorentz_structures".into(),
            Json::Array(ls.iter().map(|l| Json::str(*l)).collect()),
        ),
        (
            "couplings".into(),
            Json::Array(vec![Json::Array(
                cs.iter()
                    .map(|c| c.map(Json::str).unwrap_or(Json::Null))
                    .collect(),
            )]),
        ),
        ("loop_order".into(), Json::Int(0)),
        ("role".into(), Json::str("breaking")),
        ("operator".into(), Json::str("Delta1")),
    ])
}

fn doc(ls: Vec<Json>, cs: Vec<Json>, rs: Vec<Json>) -> Json {
    Json::Object(vec![
        ("schema_version".into(), Json::Int(2)),
        ("lorentz_structures".into(), Json::Array(ls)),
        ("couplings".into(), Json::Array(cs)),
        ("vertex_rules".into(), Json::Array(rs)),
    ])
}

/// (structure texts, coupling expressions) of the single rule of a minimised document.
fn single(d: &Json) -> (Vec<String>, Vec<String>) {
    let m = minimise_document(d).expect("minimised");
    assert!(m.kept.is_empty(), "kept: {:?}", m.kept);
    assert!(m.rules.iter().all(|r| r.exact && r.explicit));
    let Some(Json::Array(rs)) = m.document.get("vertex_rules") else {
        panic!()
    };
    let Some(Json::Array(ls)) = m.document.get("lorentz_structures") else {
        panic!()
    };
    let Some(Json::Array(cs)) = m.document.get("couplings") else {
        panic!()
    };
    let text = |tab: &Vec<Json>, n: &str, k: &str| -> String {
        let r = tab
            .iter()
            .find(|x| x.get("name") == Some(&Json::str(n)))
            .unwrap();
        match r.get(k) {
            Some(Json::Str(s)) => s.clone(),
            _ => panic!(),
        }
    };
    let Some(Json::Array(names)) = rs[0].get("lorentz_structures") else {
        panic!()
    };
    let structures = names
        .iter()
        .map(|n| {
            if let Json::Str(n) = n {
                text(ls, n, "structure")
            } else {
                panic!()
            }
        })
        .collect();
    let mut couplings: Vec<String> = Vec::new();
    if let Some(Json::Array(rows)) = rs[0].get("couplings") {
        for row in rows {
            if let Json::Array(row) = row {
                for c in row {
                    if let Json::Str(c) = c {
                        let e = text(cs, c, "expression");
                        if !couplings.contains(&e) {
                            couplings.push(e);
                        }
                    }
                }
            }
        }
    }
    (structures, couplings)
}

const SPINS: &[i64] = &[-1, 2, 2];

#[test]
fn the_breaking_vertex_of_the_pi_is_two_terms_and_one_coupling() {
    // Delta1_gh_B_L1_L1bar of an order-2 model, as written there
    let d = doc(
        vec![
            lorentz(
                "L28",
                SPINS,
                "ProjM(dummy(1),idx(1,2))*Gamma(dummy(2),idx(1,3),dummy(1))*P(dummy(2),1)",
            ),
            lorentz(
                "L29",
                SPINS,
                "ProjM(dummy(1),idx(1,2))*Gamma(dummy(2),idx(1,3),dummy(1))*P(dummy(2),2)",
            ),
            lorentz(
                "L30",
                SPINS,
                "ProjM(dummy(1),idx(1,2))*Gamma(Bar(dummy(2)),idx(1,3),dummy(1))*P(Bar(dummy(2)),1)",
            ),
            lorentz(
                "L31",
                SPINS,
                "ProjM(dummy(1),idx(1,2))*Gamma(Bar(dummy(2)),idx(1,3),dummy(1))*P(Bar(dummy(2)),2)",
            ),
            lorentz(
                "L32",
                SPINS,
                "ProjP(dummy(1),idx(1,2))*Gamma(Hat(dummy(2)),idx(1,3),dummy(1))*P(Hat(dummy(2)),2)",
            ),
        ],
        vec![
            coupling("GC_60", "(1/2)*gp"),
            coupling("GC_61", "(-1/2)*gp"),
        ],
        vec![rule(
            "Delta1_gh_B_L1_L1bar",
            &["gh_B", "L1", "L1~"],
            &["L30", "L31", "L32", "L28", "L29"],
            &[
                Some("GC_60"),
                Some("GC_60"),
                Some("GC_60"),
                Some("GC_61"),
                Some("GC_61"),
            ],
        )],
    );
    let (ls, cs) = single(&d);
    assert_eq!(ls.len(), 1, "{ls:?}");
    assert_eq!(cs.len(), 1, "{cs:?}");
    let terms = feynkit_renorm::rules_min::lorentz::split_top(&ls[0], '+');
    assert_eq!(terms.len(), 2, "{ls:?}");
    // evanescent at sight: only hatted Lorentz objects
    assert!(!ls[0].contains("Bar("), "{ls:?}");
    assert_eq!(ls[0].matches("Hat(").count(), 4, "{ls:?}");
    // gp/2 (-gammahat.p1 PL + gammahat.p2 gamma5) up to the sign shared by coupling and structure
    assert!(cs[0] == "(-1/2)*gp" || cs[0] == "(1/2)*gp", "{cs:?}");
    assert!(
        ls[0].contains("ProjM") && ls[0].contains("Gamma5") && !ls[0].contains("ProjP"),
        "{ls:?}"
    );
}

#[test]
fn a_vector_like_coupling_has_no_projector() {
    let d = doc(
        vec![
            lorentz(
                "A",
                &[3, 2, 2],
                "ProjM(dummy(1),idx(1,2))*Gamma(idx(1,1),idx(1,3),dummy(1))",
            ),
            lorentz(
                "B",
                &[3, 2, 2],
                "ProjP(dummy(1),idx(1,2))*Gamma(idx(1,1),idx(1,3),dummy(1))",
            ),
        ],
        vec![coupling("G1", "(1/3)*1\u{1d456}*gp")],
        vec![rule(
            "V",
            &["B", "E", "E~"],
            &["A", "B"],
            &[Some("G1"), Some("G1")],
        )],
    );
    let (ls, cs) = single(&d);
    assert_eq!((ls.len(), cs.len()), (1, 1));
    assert_eq!(ls[0], "Gamma(idx(1,1),idx(1,3),idx(1,2))");
}

#[test]
fn a_chiral_coupling_keeps_exactly_one_projector() {
    let d = doc(
        vec![lorentz(
            "A",
            &[3, 2, 2],
            "ProjM(dummy(1),idx(1,2))*Gamma(Bar(idx(1,1)),idx(1,3),dummy(1))",
        )],
        vec![coupling("G1", "(-1/2)*1\u{1d456}*g")],
        vec![rule("W", &["W1", "L1", "L2~"], &["A"], &[Some("G1")])],
    );
    let (ls, _) = single(&d);
    assert_eq!(ls.len(), 1);
    assert_eq!(ls[0].matches("Proj").count(), 1, "{ls:?}");
    assert!(!ls[0].contains('+'), "{ls:?}");
    // a split of the chiral pair PL + PR with different couplings keeps both chiralities in one structure only when needed
    let d2 = doc(
        vec![
            lorentz(
                "A",
                &[3, 2, 2],
                "ProjM(dummy(1),idx(1,2))*Gamma(idx(1,1),idx(1,3),dummy(1))",
            ),
            lorentz(
                "B",
                &[3, 2, 2],
                "ProjP(dummy(1),idx(1,2))*Gamma(idx(1,1),idx(1,3),dummy(1))",
            ),
        ],
        vec![coupling("G1", "gp"), coupling("G2", "(2)*gp")],
        vec![rule(
            "Z",
            &["B", "E", "E~"],
            &["A", "B"],
            &[Some("G1"), Some("G2")],
        )],
    );
    let (ls, cs) = single(&d2);
    assert_eq!((ls.len(), cs.len()), (1, 1), "{ls:?} {cs:?}");
    assert_eq!(
        feynkit_renorm::rules_min::lorentz::split_top(&ls[0], '+').len(),
        2,
        "{ls:?}"
    );
}

#[test]
fn an_evanescent_rule_is_evanescent_at_sight() {
    // A rule whose value lies in the hatted part has a hatted object in every
    // term (the vertex of the breaking above: hatted objects only). A product
    // of a hatted and a barred or full factor is evanescent too: writing it
    // with hatted objects alone would cost terms (ghat p^2 is two hatted terms
    // and a barred one), so the barred and full factors stay, never a "full
    // minus barred" pair. Here: full minus barred of g p3.p3.
    let d = doc(
        vec![
            lorentz(
                "F",
                &[3, 3, -1],
                "Metric(idx(1,1),idx(1,2))*P(dummy(1),3)*P(dummy(1),3)",
            ),
            lorentz(
                "B",
                &[3, 3, -1],
                "Metric(Bar(idx(1,1)),Bar(idx(1,2)))*P(Bar(dummy(1)),3)*P(Bar(dummy(1)),3)",
            ),
        ],
        vec![coupling("G1", "g"), coupling("G2", "(-1)*g")],
        vec![rule(
            "E",
            &["W1", "W1", "gh_W1"],
            &["F", "B"],
            &[Some("G1"), Some("G2")],
        )],
    );
    let (ls, cs) = single(&d);
    assert_eq!((ls.len(), cs.len()), (1, 1));
    for t in feynkit_renorm::rules_min::lorentz::split_top(&ls[0], '+') {
        assert!(t.contains("Hat("), "a term without a hatted object: {t}");
    }
    // ghat (pbar^2 + phat^2) + gbar phat^2: two terms, every one with a hatted object, no full-minus-barred pair
    assert_eq!(
        feynkit_renorm::rules_min::lorentz::split_top(&ls[0], '+').len(),
        2,
        "{ls:?}"
    );
}

#[test]
fn the_levi_civita_tensor_keeps_its_value_in_the_plus_one_convention() {
    // the file's Epsilon is -eps with eps^{0123} = +1 (UFO: epsilon_{0123} = +1)
    assert_eq!(FILE_EPSILON_SIGN, -1);
    let s = split_structure("Epsilon(idx(1,2),idx(1,1),idx(1,3),dummy(1))*P(dummy(1),2)").unwrap();
    assert_eq!(s.len(), 1);
    let (m, c) = s.iter().next().unwrap();
    assert!(matches!(m.atoms[0].shape, Shape::Eps(_)));
    // one transposition (2,1) -> (1,2) and the file sign: +1
    assert_eq!(c.re, symbolica::domains::rational::Rational::new(1, 1));
    // the explicit representation pins eps^{0123} = +1 and tr[g0 g1 g2 g3 g5] = -4 i
    let rep = Representation::new(PrimeField::standard(), 4).unwrap();
    let f = rep.field().clone();
    assert_eq!(rep.eps().get(&[0, 1, 2, 3]), 1);
    let g = rep.gamma();
    let n = rep.spinor_dim();
    let mat = |mu: usize| -> Vec<Vec<u64>> {
        (0..n)
            .map(|a| (0..n).map(|b| g.get(&[mu, a, b])).collect())
            .collect()
    };
    let g5: Vec<Vec<u64>> = (0..n)
        .map(|a| (0..n).map(|b| rep.gamma5().get(&[a, b])).collect())
        .collect();
    let mm = |x: &Vec<Vec<u64>>, y: &Vec<Vec<u64>>| -> Vec<Vec<u64>> {
        (0..n)
            .map(|a| {
                (0..n)
                    .map(|b| (0..n).fold(0, |acc, k| f.add(acc, f.mul(x[a][k], y[k][b]))))
                    .collect()
            })
            .collect()
    };
    let prod = mm(&mm(&mm(&mm(&mat(0), &mat(1)), &mat(2)), &mat(3)), &g5);
    let tr = (0..n).fold(0, |acc, a| f.add(acc, prod[a][a]));
    let minus_4i = f.mul(f.neg(4), rep.i());
    assert_eq!(f.mul(tr, rep.trace_norm()), minus_4i);
    // a rule with a Levi-Civita tensor: minimised and equal by both checks
    let d = doc(
        vec![
            lorentz(
                "E1",
                &[3, 3, 3],
                "Epsilon(idx(1,1),idx(1,2),idx(1,3),dummy(1))*P(dummy(1),1)",
            ),
            lorentz(
                "E2",
                &[3, 3, 3],
                "Epsilon(idx(1,2),idx(1,1),idx(1,3),dummy(1))*P(dummy(1),2)",
            ),
        ],
        vec![coupling("G1", "g"), coupling("G2", "(-1)*g")],
        vec![rule(
            "LC",
            &["W1", "W2", "W3"],
            &["E1", "E2"],
            &[Some("G1"), Some("G2")],
        )],
    );
    let (ls, cs) = single(&d);
    assert_eq!((ls.len(), cs.len()), (1, 1), "{ls:?}");
    assert!(ls[0].contains("Epsilon(Bar("), "{ls:?}");
}

#[test]
fn a_planted_unequal_replacement_is_caught_by_both_checks() {
    let smp = check_samples(3).unwrap();
    let gp = poly::parse("(1/2)*gp").unwrap();
    let old_t = vec![
        "ProjM(dummy(1),idx(1,2))*Gamma(Hat(dummy(2)),idx(1,3),dummy(1))*P(Hat(dummy(2)),1)"
            .to_owned(),
        "Gamma5(dummy(1),idx(1,2))*Gamma(Hat(dummy(2)),idx(1,3),dummy(1))*P(Hat(dummy(2)),2)"
            .to_owned(),
    ];
    let old_c = vec![vec![Some(gp.clone()), Some(gp.clone())]];
    // the same, written as one structure: equal
    let good = vec![format!("{}+{}", old_t[0], old_t[1])];
    let new_c = vec![vec![Some(gp.clone())]];
    let (e, x) = check_equal(&smp, (&old_c, &old_t), (&new_c, &good));
    assert!(e && x == Ok(true));
    // planted: gamma5 moved to the left of a hatted gamma with a wrong sign is a different object;
    // here: ProjP for ProjM (a different chirality)
    let bad = vec![format!(
        "{}+{}",
        old_t[0].replace("ProjM", "ProjP"),
        old_t[1]
    )];
    let (e, x) = check_equal(&smp, (&old_c, &old_t), (&new_c, &bad));
    assert!(!e, "the exact check must refuse");
    assert_eq!(x, Ok(false), "the explicit check must refuse");
    // planted: a barred gamma for a hatted one
    let bad2 = vec![good[0].replacen("Hat(dummy(2))", "Bar(dummy(2))", 2)];
    let (e, x) = check_equal(&smp, (&old_c, &old_t), (&new_c, &bad2));
    assert!(!e && x == Ok(false));
}

/// The explicit check evaluates in every field of `exact::decision_fields`; a coupling that differs by a multiple
/// of p1 p2 (equal in the standard pair, not in the independent fields) is refused by name, never "equal" and never
/// a silent "not equal".
#[test]
fn a_difference_by_a_multiple_of_the_standard_primes_is_refused_by_name() {
    use feynkit_renorm::rules_min::ExplicitError;
    let smp = check_samples(3).unwrap();
    let t = vec![
        "ProjM(dummy(1),idx(1,2))*Gamma(Hat(dummy(2)),idx(1,3),dummy(1))*P(Hat(dummy(2)),1)"
            .to_owned(),
    ];
    let p = u128::from(PrimeField::standard().p()) * u128::from(PrimeField::second().p());
    let gp = poly::parse("(1/2)*gp").unwrap();
    let shifted = poly::parse(&format!("({})*(1/2)*gp", p + 1)).unwrap();
    let old_c = vec![vec![Some(gp.clone())]];
    let (_, x) = check_equal(&smp, (&old_c, &t), (&old_c, &t));
    assert_eq!(x, Ok(true), "control: equal to itself");
    let (e, x) = check_equal(&smp, (&old_c, &t), (&[vec![Some(shifted)]], &t));
    assert!(!e, "the exact check sees the difference");
    match x {
        Err(ExplicitError::Fields(r)) => {
            assert!(r.to_string().starts_with("FieldsDisagree:"), "{r}")
        }
        other => panic!("a difference by a multiple of p1 p2 was not refused by name: {other:?}"),
    }
}

#[test]
fn a_rule_that_fails_a_check_is_kept_and_listed() {
    // an unreadable structure head: the rule is kept as it is and named
    let d = doc(
        vec![lorentz("X", &[1, 1], "Unknown(idx(1,1))")],
        vec![coupling("G1", "g")],
        vec![rule("K", &["H1", "H1~"], &["X"], &[Some("G1")])],
    );
    let m = minimise_document(&d).unwrap();
    assert_eq!(m.kept.len(), 1);
    assert_eq!(m.kept[0].0, "K");
}

#[test]
fn the_record_of_decisions_is_the_minimisers_own() {
    let d = doc(
        vec![
            lorentz(
                "A",
                &[3, 2, 2],
                "ProjM(dummy(1),idx(1,2))*Gamma(idx(1,1),idx(1,3),dummy(1))",
            ),
            lorentz(
                "B",
                &[3, 2, 2],
                "ProjP(dummy(1),idx(1,2))*Gamma(idx(1,1),idx(1,3),dummy(1))",
            ),
        ],
        vec![coupling("G1", "gp")],
        vec![rule(
            "S0_B_E_Ebar",
            &["B", "E", "E~"],
            &["A", "B"],
            &[Some("G1"), Some("G1")],
        )],
    );
    let m = minimise_document(&d).unwrap();
    let (r, md, map) =
        feynkit_renorm::rules_min::review::review(&d.to_serde(), &m, "in", "out", "abc123");
    assert!(md.starts_with("Output of the Rust pass feynkit-renorm rules_min (command feynkit-rules-min) at commit abc123"));
    assert_eq!(r["totals"]["now_lorentz_structures"], 2);
    assert_eq!(r["totals"]["min_lorentz_structures"], 1);
    assert_eq!(r["by_family"]["S0"]["rules"], 1);
    assert_eq!(
        r["rules"][0]["minimal"]["expression"],
        "((1)*gp)*(1)*(Gamma(idx(1,1),idx(1,3),idx(1,2)))"
    );
    assert_eq!(r["rules"][0]["check"]["exact_difference_zero"], true);
    assert_eq!(map["rules"][0]["new"]["lorentz_structures"][0], "L1");
}

/// A field of `exact::decision_fields` without a sample is refused, also where the first field alone decides
/// (unequal inputs) and where all four would decide (equal inputs).
#[test]
fn a_field_without_a_sample_is_refused_also_on_unequal_inputs() {
    use feynkit_renorm::rules_min::ExplicitError;
    let third = feynkit_renorm::exact::decision_fields()
        .get(2)
        .unwrap()
        .field
        .clone();
    let some: Vec<_> = check_samples(3)
        .unwrap()
        .into_iter()
        .filter(|s| *s.field() != third)
        .collect();
    let t = vec![
        "ProjM(dummy(1),idx(1,2))*Gamma(Hat(dummy(2)),idx(1,3),dummy(1))*P(Hat(dummy(2)),1)"
            .to_owned(),
    ];
    let gp = vec![vec![Some(poly::parse("(1/2)*gp").unwrap())]];
    let other = vec![vec![Some(poly::parse("(1/3)*gp").unwrap())]];
    for new in [&other, &gp] {
        let (_, x) = check_equal(&some, (&gp, &t), (new, &t));
        assert!(
            matches!(&x, Err(ExplicitError::Structure(m)) if m.contains("no sample in the field") && m.contains(&third.p().to_string())),
            "{x:?}"
        );
    }
    // control: with every field's samples, unequal is "not equal" and equal is "equal"
    let all = check_samples(3).unwrap();
    assert_eq!(check_equal(&all, (&gp, &t), (&other, &t)).1, Ok(false));
    assert_eq!(check_equal(&all, (&gp, &t), (&gp, &t)).1, Ok(true));
}
