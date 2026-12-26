//! The run checks with flavour matrices: spurion
//! covariance, the family sums on diagonal matrices and the tree model in the
//! mass basis ([`feynkit_renorm::flavour_checks`]), each with its planted
//! violation and its refusals; on the committed three-family results with the
//! oracle's counts (`matching/sm_run.json.gz`, read, never typed) and, with a
//! forest run, on the run's own outputs.

mod flavour_support;
mod matching_support;
mod store_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    brst::Brst,
    exact::PrimeField,
    fingerprint::{Fingerprinter, Value},
    flavour::flavour_role,
    flavour_checks::{
        Bosonic, FamilyPoint, FlavourCheckError, Reference, RunOptions, checked_classes,
        covariance, diagonal_reduction, family_points, mass_basis_equivalence, random_rotations,
        rotated_samples, run_checks,
    },
    functional::{Density, LocalFunctional},
    spec::Model,
    store::{OrderStore, to_oracle_text},
    writer::mass_basis,
};
use flavour_support::*;
use symbolica::atom::{Atom, AtomCore};

fn sm() -> Model {
    Model::builtin("sm").unwrap()
}

fn sm1() -> Model {
    Model::builtin("sm_one_family").unwrap()
}

/// The committed three-family (one-family) results: store and `X_1`.
fn frozen(model: &Model) -> (OrderStore, LocalFunctional) {
    let store = store_support::frozen_store(model);
    let rel = if model.name() == "sm" {
        "golden/sm_order_data.json.gz"
    } else {
        "golden/sm_one_family_order_data.json.gz"
    };
    let (_, x) = matching_support::order_data(model, rel);
    (store, x)
}

/// The coefficient of an entry without its loop factor.
fn unit(model: &Model, store: &OrderStore, name: &str) -> LocalFunctional {
    let e = store.entry(name).unwrap();
    let key = *e.laurent.keys().next().unwrap();
    feynkit_renorm::brst::without_loop_factor(model.fields(), &e.coefficient(key), e.loop_order)
        .unwrap()
}

/// The part of `f` on the classes `keep` selects.
fn on_classes(f: &LocalFunctional, keep: impl Fn(&[String]) -> bool) -> LocalFunctional {
    let mut d = Density::zero();
    for (c, part) in f.by_class().unwrap() {
        if keep(&c) {
            d = &d + part.density();
        }
    }
    LocalFunctional::integrate(d).unwrap()
}

/// The oracle text of a functional.
fn text(f: &LocalFunctional) -> String {
    to_oracle_text(&f.density().expression().to_canonical_string())
}

/// `f` with the two indices of the FIRST entry of the flavour matrix `name`
/// in its text exchanged (`y(i, j) -> y(j, i)` in one factor of one term):
/// the planted "Yukawa index transposed". (Transposing every occurrence of a
/// trace `y(a, b) conj(y)(a, b)` would leave it invariant.)
fn transposed(model: &Model, f: &LocalFunctional, name: &str) -> LocalFunctional {
    let t = text(f);
    let pat = format!("::{name}(");
    let mut out = String::new();
    let mut rest = t.as_str();
    let mut swapped = 0;
    if let Some(at) = rest.find(&pat) {
        let open = at + pat.len();
        out.push_str(&rest[..open]);
        let tail = &rest[open..];
        let (mut depth, mut comma, mut close) = (0i32, None, None);
        for (k, ch) in tail.char_indices() {
            match ch {
                '(' => depth += 1,
                ')' if depth == 0 => {
                    close = Some(k);
                    break;
                }
                ')' => depth -= 1,
                ',' if depth == 0 => comma = Some(k),
                _ => {}
            }
        }
        let (c, e) = (comma.unwrap(), close.unwrap());
        out.push_str(&tail[c + 1..e]);
        out.push(',');
        out.push_str(&tail[..c]);
        swapped += 1;
        rest = &tail[e..];
    }
    out.push_str(rest);
    assert!(swapped > 0, "no entry of {name} to transpose");
    LocalFunctional::from_oracle(model.fields(), &out).unwrap()
}

/// `f` with its part on the classes `keep` selects multiplied by `factor`.
fn scaled(
    model: &Model,
    f: &LocalFunctional,
    keep: impl Fn(&[String]) -> bool,
    factor: i64,
) -> LocalFunctional {
    let mut d = Density::zero();
    for (c, part) in f.by_class().unwrap() {
        let p = if keep(&c) {
            part.density()
                .scale(model.fields(), &Atom::num(factor))
                .unwrap()
        } else {
            part.density().clone()
        };
        d = &d + &p;
    }
    LocalFunctional::integrate(d).unwrap()
}

/// Classes as sorted field lists, sorted (independent of the field order).
fn same_classes(classes: &[Vec<String>]) -> Vec<Vec<String>> {
    let mut out: Vec<Vec<String>> = classes
        .iter()
        .map(|c| {
            let mut v = c.clone();
            v.sort();
            v
        })
        .collect();
    out.sort();
    out
}

fn flavoured(model: &Model, c: &[String]) -> bool {
    c.iter().any(|n| flavour_role(model, n).is_some())
}

/// The first `n` classes of `f` (checked classes) that `keep` selects.
fn first_classes(
    model: &Model,
    f: &LocalFunctional,
    n: usize,
    keep: impl Fn(&[String], &LocalFunctional) -> bool,
) -> Vec<Vec<String>> {
    // the classes as `by_class` names them (its own field order), restricted to the checked ones
    let sorted = |c: &[String]| {
        let mut v = c.to_vec();
        v.sort();
        v
    };
    let checked: Vec<Vec<String>> = checked_classes(model, &[f])
        .unwrap()
        .iter()
        .map(|c| sorted(c))
        .collect();
    f.by_class()
        .unwrap()
        .into_iter()
        .filter(|(c, p)| checked.contains(&sorted(c)) && keep(c, p))
        .map(|(c, _)| c)
        .take(n)
        .collect()
}

#[test]
fn samples_rebuilt_without_rotation_give_the_same_values_and_a_rotation_changes_them() {
    let model = sm();
    let s0 = Brst::new(&model).action().unwrap().clone();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)
        .unwrap()
        .with_seed(3)
        .unwrap();
    let classes = first_classes(&model, &s0, 2, |c, _| {
        flavoured(&model, c) && c.iter().any(|n| n == "H" || n == "Hdag")
    });
    assert!(!classes.is_empty());
    let identity: BTreeMap<String, Vec<Vec<u64>>> = model
        .flavoured_multiplets()
        .into_iter()
        .map(|m| {
            let n = model.generations();
            (
                m.to_owned(),
                (0..n)
                    .map(|i| (0..n).map(|j| u64::from(i == j)).collect())
                    .collect(),
            )
        })
        .collect();
    let rotations = random_rotations(&model, fp.field(), 3);
    for c in &classes {
        let smp = fp.samples(c, 3, 5).unwrap();
        let a = fp.functional(&s0, &smp).unwrap();
        assert!(a.iter().any(|x| *x != 0), "{c:?}");
        let same = rotated_samples(&fp, &smp, &identity).unwrap();
        assert_eq!(fp.functional(&s0, &same).unwrap(), a, "{c:?}");
        // control: the rotation changes the data (and the matrices), not the value
        let rot = rotated_samples(&fp, &smp, &rotations).unwrap();
        assert_ne!(rot.parameters(), smp.parameters());
        assert_eq!(fp.functional(&s0, &rot).unwrap(), a, "{c:?}");
    }
}

#[test]
fn the_tree_action_is_spurion_covariant() {
    let model = sm();
    let s0 = Brst::new(&model).action().unwrap().clone();
    let yukawa = on_classes(&s0, |c| {
        flavoured(&model, c) && c.iter().any(|n| n == "H" || n == "Hdag")
    });
    for d in [4, 6] {
        let c = covariance(&model, &yukawa, d, 2, 3, 5).unwrap();
        assert!(
            c.passed() && c.nonzero > 0 && c.nonzero == c.classes,
            "{c:?}"
        );
    }
}

/// Planted: a Yukawa index transposed in one counterterm (`deltaS1` of the
/// committed three-family store, one class) is caught, in that class only.
#[test]
fn a_transposed_yukawa_index_in_one_counterterm_is_caught() {
    let model = sm();
    let (store, _) = frozen(&model);
    let ds = unit(&model, &store, "deltaS1");
    let parts = ds.by_class().unwrap();
    let classes = first_classes(&model, &ds, 2, |c, p| {
        flavoured(&model, c) && text(p).contains("::y_d(")
    });
    assert_eq!(classes.len(), 2);
    let target = classes[0].clone();
    let good = on_classes(&ds, |c| classes.iter().any(|k| k == c));
    let c = covariance(&model, &good, 4, 2, 3, 5).unwrap();
    assert!(c.passed() && c.nonzero == 2, "{c:?}");
    let bad_part = transposed(&model, &parts[&target], "y_d");
    let other = on_classes(&ds, |c| c == classes[1].as_slice());
    let planted = LocalFunctional::integrate(bad_part.density() + other.density()).unwrap();
    let c = covariance(&model, &planted, 4, 2, 3, 5).unwrap();
    assert_eq!(same_classes(&c.failed), same_classes(&[target]), "{c:?}");
}

/// Planted: the same in the breaking `X_1` (committed three-family order data).
#[test]
fn a_transposed_index_in_the_breaking_is_caught() {
    let model = sm();
    let (_, x) = frozen(&model);
    let classes = first_classes(&model, &x, 1, |c, p| {
        flavoured(&model, c) && text(p).contains("::y_u(")
    });
    let part = on_classes(&x, |c| c == classes[0].as_slice());
    let c = covariance(&model, &part, 4, 2, 3, 5).unwrap();
    assert!(c.passed() && c.nonzero == 1, "{c:?}");
    let c = covariance(&model, &transposed(&model, &part, "y_u"), 4, 2, 3, 5).unwrap();
    assert_eq!(same_classes(&c.failed), same_classes(&classes), "{c:?}");
}

fn points(model: &Model) -> Vec<(String, FamilyPoint)> {
    family_points(model, 11).unwrap()
}

/// The family sum on the committed results: `X_1` (three families) against
/// `X_1` (one family) on a class without flavoured legs (closed fermion
/// loops, in full) and one with; planted: the closed fermion loops counted
/// twice, an open line's contribution doubled; both covariant (covariance
/// passes on them), both caught by the family sum.
#[test]
fn the_family_sum_of_the_breaking_and_two_planted_miscounts() {
    let (model, model1) = (sm(), sm1());
    let (_, x) = frozen(&model);
    let (_, x1) = frozen(&model1);
    let bosonic = first_classes(&model, &x, 1, |c, _| !flavoured(&model, c));
    let fermionic = first_classes(&model, &x, 1, |c, p| {
        flavoured(&model, c) && text(p).contains("::y_")
    });
    let pick = |f: &LocalFunctional| {
        on_classes(f, |c| {
            bosonic.iter().chain(&fermionic).any(|k| k.as_slice() == c)
        })
    };
    let (xs, x1s) = (pick(&x), pick(&x1));
    for (_, point) in points(&model) {
        let r = diagonal_reduction(&model, &model1, &xs, &x1s, &point, Bosonic::Sum, 4, 2, 0, 9)
            .unwrap();
        assert!(r.passed() && r.classes == 2 && r.nonzero == 2, "{r:?}");
    }
    let twice = scaled(&model, &xs, |c| !flavoured(&model, c), 2);
    let open = scaled(&model, &xs, |c| flavoured(&model, c), 2);
    for (planted, class) in [(&twice, &bosonic), (&open, &fermionic)] {
        assert!(covariance(&model, planted, 4, 2, 3, 5).unwrap().passed());
        for (what, point) in points(&model) {
            let r = diagonal_reduction(
                &model,
                &model1,
                planted,
                &x1s,
                &point,
                Bosonic::Sum,
                4,
                2,
                0,
                9,
            )
            .unwrap();
            assert_eq!(
                same_classes(&r.failed),
                same_classes(class),
                "{what}: {r:?}"
            );
        }
    }
}

/// The two modes on the tree action: the gauge kinetic terms do not scale
/// with the number of families, so `S_0` of a class without flavoured legs
/// is a family sum in its flavour-dependent part only (the full sum fails,
/// the flavour part passes); the Higgs kinetic class carries the traces.
#[test]
fn the_tree_action_is_a_family_sum_in_its_flavour_part_only() {
    let (model, model1) = (sm(), sm1());
    let s0 = Brst::new(&model).action().unwrap().clone();
    let s01 = Brst::new(&model1).action().unwrap().clone();
    let keep = |c: &[String]| {
        let c = same_classes(&[c.to_vec()]).remove(0);
        c == ["B", "B"] || c == ["H", "Hdag"]
    };
    let (a, b) = (on_classes(&s0, keep), on_classes(&s01, keep));
    let point = &points(&model)[1].1;
    let r = diagonal_reduction(
        &model,
        &model1,
        &a,
        &b,
        point,
        Bosonic::FlavourPart,
        4,
        2,
        0,
        9,
    )
    .unwrap();
    assert!(r.passed() && r.classes == 2, "{r:?}");
    let r = diagonal_reduction(&model, &model1, &a, &b, point, Bosonic::Sum, 4, 2, 0, 9).unwrap();
    assert!(!r.passed(), "{r:?}");
}

#[test]
fn every_check_refuses_a_missing_input() {
    let (model, model1) = (sm(), sm1());
    let (store, x) = frozen(&model);
    let (store1, x1) = frozen(&model1);
    let s0 = Brst::new(&model).action().unwrap().clone();
    let empty = LocalFunctional::integrate(Density::zero()).unwrap();
    let point = points(&model)[1].1.clone();
    let opts = RunOptions::default();
    // no flavour matrices
    assert!(matches!(
        covariance(&model1, &s0, 4, 1, 0, 0),
        Err(FlavourCheckError::NotApplicable { .. })
    ));
    // no class, no sample
    assert!(matches!(
        covariance(&model, &empty, 4, 1, 0, 0),
        Err(FlavourCheckError::Missing(_))
    ));
    assert!(matches!(
        covariance(&model, &s0, 4, 0, 0, 0),
        Err(FlavourCheckError::Missing(_))
    ));
    // a matrix fixed by a value cannot be rotated
    let n = model.generations();
    let fixed = Fingerprinter::new(&model, PrimeField::standard(), 4)
        .unwrap()
        .with_values([(
            "y_u",
            Value::Matrix(vec![
                vec![symbolica::domains::rational::Rational::from(1); n];
                n
            ]),
        )])
        .unwrap();
    let smp = fixed.samples(&["Qbar", "U", "H"], 1, 0).unwrap();
    assert!(matches!(
        rotated_samples(&fixed, &smp, &random_rotations(&model, fixed.field(), 1)),
        Err(FlavourCheckError::Missing(_))
    ));
    // the reference is not the one-generation model
    assert!(matches!(
        diagonal_reduction(&model, &model, &s0, &s0, &point, Bosonic::Sum, 4, 1, 0, 0),
        Err(FlavourCheckError::Reference { .. })
    ));
    // a parameter without a value; a family without a matrix; the number of families
    let mut p = point.clone();
    p.scalars.remove("g");
    assert!(matches!(
        diagonal_reduction(&model, &model1, &s0, &s0, &p, Bosonic::Sum, 4, 1, 0, 0),
        Err(FlavourCheckError::Missing(m)) if m.contains("g")
    ));
    let mut p = point.clone();
    p.families[2].remove("y_e");
    assert!(matches!(
        diagonal_reduction(&model, &model1, &s0, &s0, &p, Bosonic::Sum, 4, 1, 0, 0),
        Err(FlavourCheckError::Missing(m)) if m.contains("y_e")
    ));
    let mut p = point.clone();
    p.families.pop();
    assert!(matches!(
        diagonal_reduction(&model, &model1, &s0, &s0, &p, Bosonic::Sum, 4, 1, 0, 0),
        Err(FlavourCheckError::Missing(_))
    ));
    // the run checks: an empty X, no entry of the order, an unnamed skip, a wrong reference,
    // a reference store without an entry of the run's
    let skip = Reference::Skip("no one-generation run");
    let refuse = |r: Result<_, FlavourCheckError>| matches!(r, Err(FlavourCheckError::Missing(_)));
    assert!(refuse(run_checks(&model, &store, 1, &empty, skip, &opts)));
    assert!(refuse(run_checks(&model, &store, 2, &x, skip, &opts)));
    assert!(refuse(run_checks(&model, &store, 0, &x, skip, &opts)));
    assert!(refuse(run_checks(
        &model,
        &store,
        1,
        &x,
        Reference::Skip(" "),
        &opts
    )));
    assert!(refuse(run_checks(
        &model,
        &store,
        1,
        &x,
        skip,
        &RunOptions {
            seed: 0,
            dimensions: vec![]
        }
    )));
    assert!(matches!(
        run_checks(
            &model,
            &store,
            1,
            &x,
            Reference::Run {
                model: &model,
                store: &store,
                breaking: &x
            },
            &opts
        ),
        Err(FlavourCheckError::Reference { .. })
    ));
    assert!(refuse(run_checks(
        &model,
        &store,
        1,
        &x,
        Reference::Run {
            model: &model1,
            store: &store1,
            breaking: &empty
        },
        &opts
    )));
    let mut short = OrderStore::new(model1.name(), 1).unwrap();
    for e in store1.entries().iter().filter(|e| e.name != "DeltaS1") {
        short.add(e.clone()).unwrap();
    }
    assert!(matches!(
        run_checks(
            &model,
            &store,
            1,
            &x,
            Reference::Run { model: &model1, store: &short, breaking: &x1 },
            &opts
        ),
        Err(FlavourCheckError::Missing(m)) if m.contains("DeltaS1")
    ));
}

/// The tree model in the mass basis from the committed three-family store:
/// equal to the flavour-basis tree model at the mass-basis point; planted:
/// the CKM rotation applied to `y_d` but not to `conj(y_d)` (one side of the
/// Yukawa term only), and a non-zero rule dropped; both caught.
#[test]
#[ignore = "over 60 s in the debug profile (166 s alone): the three-family store in the mass basis"]
fn the_tree_model_in_the_mass_basis_and_a_one_sided_rotation() {
    let model = sm();
    let (store, _) = frozen(&model);
    let (flavour, mass) = tree_models(&model, &store);
    let basis = mass_basis(&model, "CKM").unwrap();
    let eq = mass_basis_equivalence(&flavour, &mass, &basis).unwrap();
    assert!(eq.passed() && eq.vanishing > 0, "{eq:?}");
    let check = tree_mass_basis_check(&model, &flavour, &mass);
    assert!(check.passed, "{}", check.detail);
    // conj(y_d) unrotated: complexconjugate(CKM_i_j) -> delta_ij in every coupling
    let mut one_sided = mass.clone();
    let mut planted = 0;
    for c in one_sided["couplings"].as_array_mut().unwrap() {
        let mut e = c["expression"].as_str().unwrap().to_owned();
        for i in 1..=3 {
            for j in 1..=3 {
                let from = format!("complexconjugate(CKM_{i}_{j})");
                if e.contains(&from) {
                    planted += 1;
                    e = e.replace(&from, if i == j { "1" } else { "0" });
                }
            }
        }
        c["expression"] = serde_json::Value::String(e);
    }
    assert!(planted > 0);
    let eq = mass_basis_equivalence(&flavour, &one_sided, &basis).unwrap();
    assert!(!eq.failed.is_empty(), "{eq:?}");
    // a non-zero rule dropped from the mass basis
    let mut dropped = mass.clone();
    let rules = dropped["vertex_rules"].as_array_mut().unwrap();
    let k = rules
        .iter()
        .position(|r| r["name"].as_str().unwrap().contains("_D_"))
        .unwrap();
    let name = rules.remove(k)["name"].as_str().unwrap().to_owned();
    let eq = mass_basis_equivalence(&flavour, &dropped, &basis).unwrap();
    assert!(eq.failed.iter().any(|f| f.starts_with(&name)), "{eq:?}");
}

/// The 12 checks of the committed three-family results against the
/// committed one-family results, and the tree model in the mass basis: every
/// check passes, with the oracle's numbers of classes and non-zero classes
/// per dimension and parameter point, and its number of vertex rules
/// (`matching/sm_run.json.gz`).
#[test]
#[ignore = "slow: every flavour check of the committed three-family results"]
fn the_committed_three_family_results_pass_every_flavour_check() {
    let (model, model1) = (sm(), sm1());
    let (store, x) = frozen(&model);
    let (store1, x1) = frozen(&model1);
    let t = std::time::Instant::now();
    let checks = run_flavour_checks(
        &model,
        &store,
        &x,
        Reference::Run {
            model: &model1,
            store: &store1,
            breaking: &x1,
        },
    );
    eprintln!(
        "{} checks in {:.1} s",
        checks.len(),
        t.elapsed().as_secs_f64()
    );
    for c in &checks {
        eprintln!("{} | {} | {}", c.name, c.passed, c.detail);
    }
    assert_eq!(checks.len(), 13);
    let bad = against_the_oracle(&checks);
    assert!(bad.is_empty(), "{bad:#?}");
}

