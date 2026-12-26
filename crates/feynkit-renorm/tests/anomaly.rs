//! The anomaly traces `D^{abc} = Tr(T^a {T^b, T^c})` (report eq:Dabc) per
//! multiplet against a computation by hand, their cancellation in the Standard
//! Model, and models in which they do not cancel.
//!
//! The computation by hand: for a multiplet with colour dimension `c` (1 or 3),
//! isospin dimension `w` (1 or 2) and hypercharge `y` (report tab:fields), at
//! unit couplings,
//!
//! - `D^{abc} = w d^{abc}/2` for three gluon indices of a colour triplet (from
//!   `{T^b, T^c} = delta^{bc}/3 + d^{bcd} T^d` and `Tr(T^a T^d) = delta/2`);
//! - `D^{abB} = D^{aBb} = D^{Bab} = 2 y Tr(T^a T^b) = y w delta^{ab}` for two
//!   gluons, `y c delta^{ij}` for two W bosons;
//! - `D^{BBB} = 2 y^3 c w`;
//! - zero otherwise: SU(2) has no `d` symbol, and every other combination has
//!   a trace of a single generator of some factor.
//!
//! The `d` symbols are the cited textbook table of `support::textbook`. The
//! anomaly of a model weights each multiplet with `+1` (left-handed) or `-1`
//! (right-handed) times its number of generations.

mod support;

use feynkit_renorm::{
    exact::{ExactError, FieldArray, PrimeField},
    fields::Chirality,
    groups::{GaugeFactor, GaugeGroup, GroupError, MAX_RECONSTRUCTION_PRIMES, Rep},
    spec::{Model, ModelSpec, SpecError},
};
use symbolica::domains::{integer::Integer, rational::Rational};

/// (colour dimension, isospin dimension, hypercharge) of the one-family
/// Standard Model, report tab:fields.
fn content() -> Vec<(&'static str, usize, usize, Rational, Chirality)> {
    vec![
        ("Q", 3, 2, Rational::new(1, 6), Chirality::Left),
        ("U", 3, 1, Rational::new(2, 3), Chirality::Right),
        ("D", 3, 1, Rational::new(-1, 3), Chirality::Right),
        ("L", 1, 2, Rational::new(-1, 2), Chirality::Left),
        ("E", 1, 1, Rational::new(-1, 1), Chirality::Right),
    ]
}

fn by_hand(f: &PrimeField, c: usize, w: usize, y: &Rational) -> FieldArray {
    let d = support::textbook::su3_d(f);
    let y = f.rational(y).unwrap();
    let half = f.inv(2).unwrap();
    let (gluon, weak, b) = (0..8, 8..11, 11);
    FieldArray::from_fn(&[12, 12, 12], |x| {
        let (a, bb, cc) = (x[0], x[1], x[2]);
        let in_g = |i: usize| gluon.contains(&i);
        let in_w = |i: usize| weak.contains(&i);
        if in_g(a) && in_g(bb) && in_g(cc) {
            return if c == 3 {
                f.mul(f.mul(w as u64, half), d.get(&[a, bb, cc]))
            } else {
                0
            };
        }
        if a == b && bb == b && cc == b {
            return f.mul(2, f.mul(f.pow(y, 3), (c * w) as u64));
        }
        // exactly one B and two indices of one non-abelian factor
        let idx = [a, bb, cc];
        if idx.iter().filter(|&&i| i == b).count() == 1 {
            let rest: Vec<usize> = idx.into_iter().filter(|&i| i != b).collect();
            if rest[0] == rest[1] {
                if in_g(rest[0]) && c == 3 {
                    return f.mul(y, w as u64);
                }
                if in_w(rest[0]) && w == 2 {
                    return f.mul(y, c as u64);
                }
            }
        }
        0
    })
}

fn weighted_sum(f: &PrimeField, parts: &[(i64, FieldArray)]) -> FieldArray {
    parts
        .iter()
        .fold(FieldArray::zeros(&[12, 12, 12]), |acc, (weight, t)| {
            let w = f.int(*weight);
            acc.zip_with(t, |x, y| f.add(x, f.mul(w, y))).unwrap()
        })
}

/// The one-family Standard Model without one multiplet (and without the Yukawa
/// terms and parameters that need it): anomalous.
fn without(multiplet: &str) -> Model {
    let mut spec = ModelSpec::from_toml(Model::builtin_text("sm_one_family").unwrap()).unwrap();
    spec.name = format!("sm_one_family_without_{multiplet}");
    spec.fermions.retain(|m| m.name != multiplet);
    let dropped: Vec<String> = spec
        .yukawas
        .iter()
        .filter(|y| y.fermion == multiplet || y.fermion_bar == multiplet)
        .map(|y| y.coupling.clone())
        .collect();
    spec.yukawas.retain(|y| !dropped.contains(&y.coupling));
    spec.parameters.retain(|p| !dropped.contains(&p.name));
    Model::new(spec).unwrap()
}

#[test]
fn per_multiplet_traces_equal_the_computation_by_hand() {
    let f = PrimeField::standard();
    let model = Model::builtin("sm_one_family").unwrap();
    let parts = model.anomaly_contributions(&f).unwrap();
    let mut hand = Vec::new();
    let mut nonzero = 0;
    for ((name, c, w, y, chirality), part) in content().into_iter().zip(&parts) {
        assert_eq!(part.multiplet, name);
        assert_eq!(
            part.weight,
            if chirality == Chirality::Left { 1 } else { -1 }
        );
        let expected = by_hand(&f, c, w, &y);
        assert_eq!(part.trace, expected, "{name}");
        // the coefficients of the invariant tensors, by hand: G G G: w/2 (of d^{abc}), G G B: y w,
        // W W B: y c, B B B: 2 y^3 c w (of delta and 1); every other combination 0
        let (cq, wq) = (Rational::from(c as i64), Rational::from(w as i64));
        let coefficient = |combination: &str| -> Rational {
            match combination {
                "G G G" if c == 3 => wq.clone() / Rational::from(2),
                "G G B" if c == 3 => y.clone() * wq.clone(),
                "W W B" if w == 2 => y.clone() * cq.clone(),
                "B B B" => {
                    Rational::from(2) * y.clone() * y.clone() * y.clone() * cq.clone() * wq.clone()
                }
                _ => Rational::from(0),
            }
        };
        let reps = model.multiplet_reps(name).unwrap();
        let coefficients = model
            .group()
            .anomaly_coefficients(|g| model.group().anomaly_trace(&reps, g), &f)
            .unwrap();
        assert_eq!(coefficients.len(), 10);
        for k in coefficients {
            let combination = k.factors.join(" ");
            assert_eq!(k.value, coefficient(&combination), "{name} {combination}");
        }
        let residues = model
            .group()
            .anomaly_coefficient_residues(&part.trace, &f)
            .unwrap();
        assert_eq!(residues.len(), 10);
        for k in residues {
            let combination = k.factors.join(" ");
            assert_eq!(
                k.value,
                f.rational(&coefficient(&combination)).unwrap(),
                "{name} {combination}"
            );
        }
        nonzero += expected.data().iter().filter(|&&x| x != 0).count();
        hand.push((part.weight, expected));
    }
    // the traces are not trivially zero: the comparison sees every block
    assert!(nonzero > 100, "{nonzero}");
    // report eq:Dabc: the one-family Standard Model is anomaly free
    assert!(weighted_sum(&f, &hand).is_zero());
    assert!(model.anomaly_tensor(&f).unwrap().is_zero());
}

#[test]
fn cancellation_in_every_shipped_model() {
    let f = PrimeField::standard();
    for name in ["sm_one_family", "sm", "toy_flavour"] {
        let model = Model::builtin(name).unwrap();
        let parts = model.anomaly_contributions(&f).unwrap();
        assert!(parts.iter().any(|p| !p.trace.is_zero()), "{name}");
        assert!(model.anomaly_tensor(&f).unwrap().is_zero(), "{name}");
    }
    let sm = Model::builtin("sm").unwrap();
    let weights: Vec<i64> = sm
        .anomaly_contributions(&f)
        .unwrap()
        .iter()
        .map(|p| p.weight)
        .collect();
    assert_eq!(weights, vec![3, -3, -3, 3, -3]);
}

/// The oracle's control: without leptons `D^{BBB} = 2 [6 (1/6)^3] - 2 [3 (2/3)^3 + 3 (-1/3)^3] =
/// -3/2`, `D^{IJB} = 2 (1/6) (1/2) 3 delta = delta/2` with its permutations, all else zero; `sum
/// (D^{abc})^2 = 9/4 + 9 (1/4) = 9/2`.
#[test]
fn the_standard_model_without_leptons_is_anomalous() {
    let f = PrimeField::standard();
    let mut spec = ModelSpec::from_toml(Model::builtin_text("sm_one_family").unwrap()).unwrap();
    spec.fermions.retain(|m| m.name != "L" && m.name != "E");
    spec.yukawas.retain(|y| y.coupling != "y_e");
    spec.parameters.retain(|p| p.name != "y_e");
    let d = Model::new(spec).unwrap().anomaly_tensor(&f).unwrap();
    assert_eq!(
        d.get(&[11, 11, 11]),
        f.rational(&Rational::new(-3, 2)).unwrap()
    );
    let half = f.inv(2).unwrap();
    for i in 8..11 {
        for j in 8..11 {
            for idx in [[i, j, 11], [i, 11, j], [11, i, j]] {
                assert_eq!(d.get(&idx), if i == j { half } else { 0 });
            }
        }
    }
    let squares = d.data().iter().fold(0, |acc, &x| f.add(acc, f.mul(x, x)));
    assert_eq!(f.reconstruct(squares).unwrap(), Rational::new(9, 2));
    let nonzero = d.data().iter().filter(|&&x| x != 0).count();
    assert_eq!(nonzero, 1 + 3 * 3);
}

#[test]
fn removing_any_one_multiplet_leaves_minus_its_contribution() {
    let f = PrimeField::standard();
    for (name, c, w, y, chirality) in content() {
        let model = without(name);
        let d = model.anomaly_tensor(&f).unwrap();
        assert!(!d.is_zero(), "without {name}");
        let weight = if chirality == Chirality::Left { 1 } else { -1 };
        assert_eq!(
            d,
            weighted_sum(&f, &[(-weight, by_hand(&f, c, w, &y))]),
            "without {name}"
        );
    }
    // without E only D^{BBB} survives: -(-2 (-1)^3) = -2
    let d = without("E").anomaly_tensor(&f).unwrap();
    assert_eq!(d.data().iter().filter(|&&x| x != 0).count(), 1);
    assert_eq!(d.get(&[11, 11, 11]), f.int(-2));
}

/// The other direction: the per-multiplet traces of the shipped models and of
/// the five anomalous variants are written for the Python oracle, which reads
/// them back and compares them with its own `Model.anomaly_tensor` term by term
/// (an oracle script run in the gate).
#[test]
fn anomaly_traces_are_written_for_the_oracle() {
    let f = PrimeField::standard();
    let mut models: Vec<(String, Model)> = ["sm_one_family", "sm", "toy_flavour"]
        .iter()
        .map(|n| (n.to_string(), Model::builtin(n).unwrap()))
        .collect();
    for (name, ..) in content() {
        models.push((format!("sm_one_family_without_{name}"), without(name)));
    }
    let mut out = serde_json::Map::new();
    for (name, model) in &models {
        let parts: Vec<serde_json::Value> = model
            .anomaly_contributions(&f)
            .unwrap()
            .into_iter()
            .map(|p| {
                serde_json::json!({
                    "multiplet": p.multiplet,
                    "weight": p.weight,
                    "shape": p.trace.shape(),
                    "trace": p.trace.data(),
                })
            })
            .collect();
        let total = model.anomaly_tensor(&f).unwrap();
        out.insert(
            name.clone(),
            serde_json::json!({"prime": f.p(), "contributions": parts, "total": total.data()}),
        );
    }
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("feynkit-renorm-anomaly");
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("anomaly.json");
    std::fs::write(
        &path,
        serde_json::to_string(&serde_json::Value::Object(out)).unwrap(),
    )
    .unwrap();
    println!("anomaly traces written to {}", path.display());
}

/// The oracle's anomaly fixtures (`tests/fixtures/anomaly`, exported from the
/// frozen oracle): per multiplet (sign and copies included) and for the sum,
/// the full tensor and the coefficient of every combination of factors, for the
/// three shipped models and five anomalous ones.
#[test]
fn anomaly_fixtures_of_the_oracle() {
    let f = PrimeField::standard();
    let (mut compared, mut nonzero, mut anomalous) = (0, 0, 0);
    let mut names: Vec<String> = std::fs::read_dir(support::fixtures().join("anomaly"))
        .unwrap()
        .map(|e| {
            e.unwrap()
                .path()
                .file_stem()
                .unwrap()
                .to_str()
                .unwrap()
                .to_owned()
        })
        .collect();
    names.sort();
    assert_eq!(names.len(), 8);
    for name in &names {
        let d = support::json(&format!("anomaly/{name}.json"));
        assert_eq!(d["prime"].as_u64(), Some(f.p()));
        let spec =
            std::fs::read_to_string(support::fixtures().join(d["spec"].as_str().unwrap())).unwrap();
        let model = Model::from_toml(&spec).unwrap();
        let n = model.group().dim_adjoint();
        assert_eq!(d["size"].as_u64(), Some(n as u64));
        let dense = |entries: &serde_json::Value| {
            let mut out = FieldArray::zeros(&[n, n, n]);
            for e in entries.as_array().unwrap() {
                let e: Vec<u64> = e
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_u64().unwrap())
                    .collect();
                out.set(&[e[0] as usize, e[1] as usize, e[2] as usize], e[3]);
            }
            out
        };
        let check = |tensor: &FieldArray, theirs: &serde_json::Value, label: &str| {
            assert_eq!(tensor, &dense(&theirs["tensor"]), "{name} {label}");
            let coefficients = model
                .group()
                .anomaly_coefficient_residues(tensor, &f)
                .unwrap();
            let table = theirs["coefficients"].as_object().unwrap();
            assert_eq!(coefficients.len(), table.len(), "{name} {label}");
            for k in coefficients {
                let combination = k.factors.join(" ");
                assert_eq!(
                    k.value,
                    f.rational(&support::rational(&table[&combination]))
                        .unwrap(),
                    "{name} {label} {combination}"
                );
            }
        };
        let parts = model.anomaly_contributions(&f).unwrap();
        assert_eq!(parts.len(), d["multiplets"].as_object().unwrap().len());
        for part in &parts {
            let theirs = &d["multiplets"][&part.multiplet];
            let copies = theirs["copies"].as_i64().unwrap();
            let sign = if theirs["chirality"].as_str() == Some("L") {
                1
            } else {
                -1
            };
            assert_eq!(part.weight, sign * copies, "{name} {}", part.multiplet);
            let w = f.int(part.weight);
            check(&part.trace.map(|x| f.mul(w, x)), theirs, &part.multiplet);
            compared += part.trace.data().len();
            nonzero += part.trace.data().iter().filter(|&&x| x != 0).count();
        }
        let total = model.anomaly_tensor(&f).unwrap();
        check(&total, &d["sum"], "sum");
        // the certified rationals of the sum equal the oracle's
        let table = d["sum"]["coefficients"].as_object().unwrap();
        for k in model.anomaly_coefficients(&f).unwrap() {
            let combination = k.factors.join(" ");
            assert_eq!(
                k.value,
                support::rational(&table[&combination]),
                "{name} {combination}"
            );
        }
        assert_eq!(d["vanishes"].as_bool(), Some(total.is_zero()), "{name}");
        anomalous += !total.is_zero() as usize;
        compared += total.data().len();
    }
    assert_eq!(anomalous, 5);
    assert!(nonzero > 1_000, "{nonzero}");
    println!(
        "anomaly fixtures: {compared} values compared ({nonzero} non-zero per-multiplet entries), {anomalous} anomalous models"
    );
}

fn lone_u1() -> GaugeGroup {
    GaugeGroup::new(vec![GaugeFactor::new("B", "U(1)", "gp").unwrap()]).unwrap()
}

/// A single Weyl fermion of charge `1/41` has `B B B = 2 q^3 = 2/68921` (one-prime reconstruction
/// gave `-31143/14249` without an error); the same through a specification.
#[test]
fn anomaly_coefficient_of_a_small_charge_is_exact() {
    let f = PrimeField::standard();
    let group = lone_u1();
    let q = [Rep::Charge(Rational::new(1, 41))];
    let bbb = group
        .anomaly_coefficients(|g| group.anomaly_trace(&q, g), &f)
        .unwrap();
    assert_eq!(bbb.len(), 1);
    assert_eq!(bbb[0].value, Rational::new(2, 68_921));
    let spec = r#"
name = "one_charge"
generations = 1
[gauge]
B = { group = "U(1)", coupling = "gp" }
[fermions]
X = { chirality = "L", B = "1/41" }
[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
"#;
    let model = Model::from_toml(spec).unwrap();
    let coefficients = model.anomaly_coefficients(&f).unwrap();
    assert_eq!(coefficients[0].value, Rational::new(2, 68_921));
}

/// Anomaly coefficients `n/d` with numerators and denominators just below, at and above the
/// one-prime bound `32760` (and far beyond it) are right or refused by name, never wrong.
#[test]
fn anomaly_coefficients_around_the_one_prime_bound_are_right_or_refused() {
    let f = PrimeField::standard();
    let group = lone_u1();
    let mut huge = Integer::one();
    for _ in 0..300 {
        huge = &huge * &Integer::from(2);
    }
    let parts: Vec<Integer> = [1i64, 2, 32_759, 32_760, 32_761, 32_762, 65_521, 1 << 20]
        .into_iter()
        .map(Integer::from)
        .chain([Integer::from((1i64 << 31) - 1), &huge + &Integer::one()])
        .collect();
    let (mut right, mut refused) = (0, 0);
    for n in &parts {
        for d in &parts {
            for sign in [1i64, -1] {
                let value = Rational::from((n * &Integer::from(sign), d.clone()));
                let got = group.anomaly_coefficients(
                    |g| {
                        Ok::<_, GroupError>(FieldArray::from_fn(&[1, 1, 1], |_| {
                            g.rational(&value).unwrap()
                        }))
                    },
                    &f,
                );
                match got {
                    Ok(c) => {
                        assert_eq!(c[0].value, value, "{value}");
                        right += 1;
                    }
                    Err(GroupError::Exact(ExactError::Unstable(k))) => {
                        assert_eq!(k, MAX_RECONSTRUCTION_PRIMES);
                        refused += 1;
                    }
                    Err(other) => panic!("{value}: {other}"),
                }
            }
        }
    }
    // everything within the primes comes back; refused: exactly the values with 2^300 + 1 on one side
    assert_eq!(refused, 4 * (parts.len() - 1));
    assert_eq!(right + refused, 2 * parts.len() * parts.len());
}

/// The decomposition refuses a tensor that is not totally symmetric, and a symmetric one whose
/// block is not a multiple of the invariant of its combination.
#[test]
fn anomaly_decomposition_refuses_tensors_that_are_not_anomaly_tensors() {
    let f = PrimeField::standard();
    let group = GaugeGroup::new(vec![
        GaugeFactor::new("W", "SU(2)", "g").unwrap(),
        GaugeFactor::new("B", "U(1)", "gp").unwrap(),
    ])
    .unwrap();
    let doublet = group
        .anomaly_trace(&[Rep::Fundamental, Rep::Charge(Rational::new(1, 2))], &f)
        .unwrap();
    assert!(group.anomaly_coefficient_residues(&doublet, &f).is_ok());
    let set_symmetric = |t: &mut FieldArray, [a, b, c]: [usize; 3], value: u64| {
        for x in [
            [a, b, c],
            [a, c, b],
            [b, a, c],
            [b, c, a],
            [c, a, b],
            [c, b, a],
        ] {
            t.set(&x, value);
        }
    };
    // not symmetric: one entry changed alone
    let mut skew = doublet.clone();
    skew.set(&[0, 1, 3], 5);
    assert!(matches!(
        group.anomaly_coefficient_residues(&skew, &f),
        Err(GroupError::NotSymmetric(_))
    ));
    // symmetric, but W W W of SU(2) has no invariant: the block must vanish
    let mut www = doublet.clone();
    set_symmetric(&mut www, [0, 1, 2], 1);
    assert!(matches!(
        group.anomaly_coefficient_residues(&www, &f),
        Err(GroupError::NotProportional(_))
    ));
    // symmetric, W W B not a multiple of delta: an off-diagonal entry
    let mut wwb = doublet.clone();
    set_symmetric(&mut wwb, [0, 1, 3], 7);
    assert!(matches!(
        group.anomaly_coefficient_residues(&wwb, &f),
        Err(GroupError::NotProportional(_))
    ));
    // symmetric, W W B with unequal diagonal entries
    let mut diagonal = doublet.clone();
    let shifted = f.add(diagonal.get(&[2, 2, 3]), 1);
    set_symmetric(&mut diagonal, [2, 2, 3], shifted);
    assert!(matches!(
        group.anomaly_coefficient_residues(&diagonal, &f),
        Err(GroupError::NotProportional(_))
    ));
    // W B B has no invariant either
    let mut wbb = doublet.clone();
    set_symmetric(&mut wbb, [1, 3, 3], 2);
    assert!(matches!(
        group.anomaly_coefficient_residues(&wbb, &f),
        Err(GroupError::NotProportional(_))
    ));
    // the certified route refuses the same way, with the caller's error type
    let refused: Result<_, SpecError> = group.anomaly_coefficients(|_| Ok(www.clone()), &f);
    assert!(matches!(
        refused,
        Err(SpecError::GroupEvaluation(GroupError::NotProportional(_)))
    ));
}
