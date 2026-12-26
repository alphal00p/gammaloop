//! The group module against textbook tables, against the oracle's exported
//! tables, and the cases of the oracle's `test_groups.py` (of the Python
//! oracle).
//!
//! Cited tables (typed in, with their source): the Gell-Mann matrices
//! `lambda_1 .. lambda_8` and the Pauli matrices, with `T^a = lambda^a / 2`
//! (`sigma^a / 2`) (M. Gell-Mann, Phys. Rev. 125 (1962) 1067; H. Georgi, Lie
//! Algebras in Particle Physics, 2nd ed., section 7.1); the SU(3) `f` and `d`
//! tables of `support::textbook`. The image of `sqrt(3)` is the one the
//! generators fix: `T^8 = diag(1, 1, -2)/sqrt(12)` with the field's root of 12,
//! so `sqrt(3) = sqrt(12)/2`.

mod support;

use feynkit_renorm::{
    exact::{ExactError, FieldArray, PrimeField},
    groups::{GaugeFactor, GaugeGroup, GroupError, MAX_RECONSTRUCTION_PRIMES, Rep, SpecialUnitary},
};
use symbolica::domains::{integer::Integer, rational::Rational};

fn field() -> PrimeField {
    PrimeField::standard()
}

/// `(sum_j a[i, j] b[j, k])` of two square matrices given as `[n, n]` arrays.
fn matmul(f: &PrimeField, a: &[Vec<u64>], b: &[Vec<u64>]) -> Vec<Vec<u64>> {
    let n = a.len();
    (0..n)
        .map(|i| {
            (0..n)
                .map(|k| (0..n).fold(0, |acc, j| f.add(acc, f.mul(a[i][j], b[j][k]))))
                .collect()
        })
        .collect()
}

fn matrix(t: &FieldArray, a: usize) -> Vec<Vec<u64>> {
    let n = t.shape()[1];
    (0..n)
        .map(|i| (0..n).map(|j| t.get(&[a, i, j])).collect())
        .collect()
}

fn trace(f: &PrimeField, m: &[Vec<u64>]) -> u64 {
    (0..m.len()).fold(0, |acc, i| f.add(acc, m[i][i]))
}

/// The textbook Gell-Mann matrices divided by two, in the field (entries as
/// `(real, imaginary)` multiples of `1` and of `1/sqrt(3)`).
fn gell_mann(f: &PrimeField) -> Vec<Vec<Vec<u64>>> {
    let i = f.i().unwrap();
    let half = f.inv(2).unwrap();
    let s3 = f.mul(f.sqrt(12).unwrap(), half);
    let (one, mi) = (1, f.neg(i));
    let z = 0;
    let lambdas: Vec<Vec<Vec<u64>>> = vec![
        vec![vec![z, one, z], vec![one, z, z], vec![z, z, z]],
        vec![vec![z, mi, z], vec![i, z, z], vec![z, z, z]],
        vec![vec![one, z, z], vec![z, f.int(-1), z], vec![z, z, z]],
        vec![vec![z, z, one], vec![z, z, z], vec![one, z, z]],
        vec![vec![z, z, mi], vec![z, z, z], vec![i, z, z]],
        vec![vec![z, z, z], vec![z, z, one], vec![z, one, z]],
        vec![vec![z, z, z], vec![z, z, mi], vec![z, i, z]],
        {
            let r = f.inv(s3).unwrap();
            vec![
                vec![r, z, z],
                vec![z, r, z],
                vec![z, z, f.mul(f.int(-2), r)],
            ]
        },
    ];
    lambdas
        .into_iter()
        .map(|l| {
            l.into_iter()
                .map(|row| row.into_iter().map(|x| f.mul(x, half)).collect())
                .collect()
        })
        .collect()
}

fn pauli_halves(f: &PrimeField) -> Vec<Vec<Vec<u64>>> {
    let i = f.i().unwrap();
    let half = f.inv(2).unwrap();
    let sigmas = vec![
        vec![vec![0, 1], vec![1, 0]],
        vec![vec![0, f.neg(i)], vec![i, 0]],
        vec![vec![1, 0], vec![0, f.int(-1)]],
    ];
    sigmas
        .into_iter()
        .map(|s: Vec<Vec<u64>>| {
            s.into_iter()
                .map(|row| row.into_iter().map(|x| f.mul(x, half)).collect())
                .collect()
        })
        .collect()
}

#[test]
fn su3_generators_and_tables_equal_the_textbook() {
    let f = field();
    let half = f.inv(2).unwrap();
    let s3 = support::textbook::sqrt3(&f);
    assert_eq!(f.mul(s3, s3), 3);
    let su3 = SpecialUnitary::new(3);
    let t = su3.generators(&f).unwrap();
    let textbook = gell_mann(&f);
    let mut compared = 0;
    for (a, m) in textbook.iter().enumerate() {
        assert_eq!(&matrix(&t, a), m, "T^{}", a + 1);
        compared += 9;
    }
    let f_table = support::textbook::su3_f(&f);
    let d_table = support::textbook::su3_d(&f);
    assert_eq!(su3.structure_constants(&f).unwrap(), f_table);
    assert_eq!(su3.d_tensor(&f).unwrap(), d_table);
    compared += 2 * 512;
    assert_eq!(compared, 1096);
    // the other root of 3 is not the embedding the generators fix
    assert_ne!(matrix(&t, 7)[0][0], f.mul(f.inv(f.neg(s3)).unwrap(), half));
}

#[test]
fn su2_generators_and_tables_equal_the_textbook() {
    let f = field();
    let su2 = SpecialUnitary::new(2);
    let t = su2.generators(&f).unwrap();
    for (a, m) in pauli_halves(&f).iter().enumerate() {
        assert_eq!(&matrix(&t, a), m, "sigma_{} / 2", a + 1);
    }
    let epsilon = support::textbook::from_table(&f, 3, &[([1, 2, 3], 1)], true);
    assert_eq!(su2.structure_constants(&f).unwrap(), epsilon);
    assert!(su2.d_tensor(&f).unwrap().is_zero());
    let e = su2.levi_civita(&f);
    assert_eq!(
        (e.get(&[0, 1]), e.get(&[1, 0]), e.get(&[0, 0])),
        (1, f.int(-1), 0)
    );
}

#[test]
fn tables_equal_the_exported_tables_of_the_oracle() {
    let f = field();
    let samples = support::json("samples/sm.json.gz");
    let mut compared = 0;
    for dim in ["4", "6"] {
        let groups = &samples["dimensions"][dim]["groups"];
        for (name, n) in [("G", 3), ("W", 2)] {
            let g = &groups[name];
            assert_eq!(g["n"].as_u64().unwrap() as usize, n);
            let su = SpecialUnitary::new(n);
            for (key, ours) in [
                ("generators", su.generators(&f).unwrap()),
                ("structure_constants", su.structure_constants(&f).unwrap()),
                ("d_tensor", su.d_tensor(&f).unwrap()),
            ] {
                let shape: Vec<usize> = g[key]["shape"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_u64().unwrap() as usize)
                    .collect();
                let data: Vec<u64> = g[key]["data"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_u64().unwrap())
                    .collect();
                compared += data.len();
                assert_eq!(
                    FieldArray::from_data(&shape, data).unwrap(),
                    ours,
                    "{dim} {name} {key}"
                );
            }
        }
    }
    assert_eq!(compared, 2 * (72 + 512 + 512 + 12 + 27 + 27));
}

#[test]
fn lie_algebra_normalisation_and_completeness() {
    let f = field();
    for n in 2..=5 {
        let su = SpecialUnitary::new(n);
        let (t, fabc, dabc) = (
            su.generators(&f).unwrap(),
            su.structure_constants(&f).unwrap(),
            su.d_tensor(&f).unwrap(),
        );
        let na = n * n - 1;
        let i = f.i().unwrap();
        let ninv = f.inv(n as u64).unwrap();
        let half = f.inv(2).unwrap();
        for a in 0..na {
            for b in 0..na {
                let ab = matmul(&f, &matrix(&t, a), &matrix(&t, b));
                let ba = matmul(&f, &matrix(&t, b), &matrix(&t, a));
                // [T^a, T^b] = i f^{abc} T^c and {T^a, T^b} = delta/N + d^{abc} T^c
                for x in 0..n {
                    for y in 0..n {
                        let (mut comm, mut anti) = (0, if a == b && x == y { ninv } else { 0 });
                        for c in 0..na {
                            comm = f.add(
                                comm,
                                f.mul(f.mul(i, fabc.get(&[a, b, c])), t.get(&[c, x, y])),
                            );
                            anti = f.add(anti, f.mul(dabc.get(&[a, b, c]), t.get(&[c, x, y])));
                        }
                        assert_eq!(f.sub(ab[x][y], ba[x][y]), comm, "SU({n}) [T{a},T{b}]");
                        assert_eq!(f.add(ab[x][y], ba[x][y]), anti, "SU({n}) {{T{a},T{b}}}");
                    }
                }
                assert_eq!(trace(&f, &ab), if a == b { half } else { 0 });
                // total antisymmetry of f
                for c in 0..na {
                    assert_eq!(fabc.get(&[a, b, c]), f.neg(fabc.get(&[b, a, c])));
                    assert_eq!(fabc.get(&[a, b, c]), fabc.get(&[b, c, a]));
                    assert_eq!(dabc.get(&[a, b, c]), dabc.get(&[b, a, c]));
                }
            }
        }
        // completeness: sum_a T^a_ij T^a_kl = (delta_il delta_kj - delta_ij delta_kl / N) / 2
        for idx in 0..n.pow(4) {
            let (i1, j1, k1, l1) = (idx / n.pow(3), (idx / n.pow(2)) % n, (idx / n) % n, idx % n);
            let sum = (0..na).fold(0, |acc, a| {
                f.add(acc, f.mul(t.get(&[a, i1, j1]), t.get(&[a, k1, l1])))
            });
            let delta = |x: usize, y: usize| (x == y) as u64;
            let expected = f.mul(
                half,
                f.sub(
                    delta(i1, l1) * delta(k1, j1),
                    f.mul(delta(i1, j1) * delta(k1, l1), ninv),
                ),
            );
            assert_eq!(sum, expected, "SU({n}) completeness");
        }
        // d^{abc} d^{abc} = (N^2 - 4)(N^2 - 1)/N
        let dd = dabc
            .data()
            .iter()
            .fold(0, |acc, &x| f.add(acc, f.mul(x, x)));
        let n2 = (n * n) as i64;
        assert_eq!(
            f.reconstruct(dd).unwrap(),
            Rational::new((n2 - 4) * (n2 - 1), n as i64)
        );
        let factor = GaugeFactor::new("X", &format!("SU({n})"), "gx").unwrap();
        assert_eq!(
            factor.dynkin_index(&Rep::Fundamental, &f).unwrap(),
            Rational::new(1, 2)
        );
        assert_eq!(
            factor.dynkin_index(&Rep::Antifundamental, &f).unwrap(),
            Rational::new(1, 2)
        );
        assert_eq!(
            factor.dynkin_index(&Rep::Adjoint, &f).unwrap(),
            Rational::from(n as i64)
        );
        let cf = Rational::new(n2 - 1, 2 * n as i64);
        assert_eq!(factor.casimir(&Rep::Fundamental, &f).unwrap(), cf);
        assert_eq!(factor.casimir(&Rep::Antifundamental, &f).unwrap(), cf);
        assert_eq!(
            factor.casimir(&Rep::Adjoint, &f).unwrap(),
            Rational::from(n as i64)
        );
        assert_eq!(
            factor.casimir(&Rep::Singlet, &f).unwrap(),
            Rational::from(0)
        );
    }
}

#[test]
fn su3_conventions() {
    // Gell-Mann ordering: f^{123} = 1, f^{458} = sqrt(3)/2, d^{118} = 1/sqrt(3), f^{147} = 1/2
    let f = field();
    let su3 = SpecialUnitary::new(3);
    let (fabc, d) = (
        su3.structure_constants(&f).unwrap(),
        su3.d_tensor(&f).unwrap(),
    );
    assert_eq!(fabc.get(&[0, 1, 2]), 1);
    assert_eq!(
        f.reconstruct(fabc.get(&[0, 3, 6])).unwrap(),
        Rational::new(1, 2)
    );
    let x = f.mul(2, fabc.get(&[3, 4, 7]));
    assert_eq!(f.mul(x, x), 3);
    assert_eq!(f.mul(3, f.mul(d.get(&[0, 0, 7]), d.get(&[0, 0, 7]))), 1);
    let dd = d.data().iter().fold(0, |acc, &v| f.add(acc, f.mul(v, v)));
    assert_eq!(dd, f.rational(&Rational::new(40, 3)).unwrap());
}

#[test]
fn representations() {
    let f = field();
    let su3 = GaugeFactor::new("G", "SU(3)", "g_s").unwrap();
    let t = su3.generators(&Rep::Fundamental, &f).unwrap();
    let tb = su3.generators(&Rep::Antifundamental, &f).unwrap();
    let ta = su3.generators(&Rep::Adjoint, &f).unwrap();
    for a in 0..8 {
        for i in 0..3 {
            for j in 0..3 {
                assert_eq!(tb.get(&[a, i, j]), f.neg(t.get(&[a, j, i])));
            }
        }
    }
    // the adjoint generators satisfy the algebra with the same f
    let fabc = SpecialUnitary::new(3).structure_constants(&f).unwrap();
    let i = f.i().unwrap();
    for a in 0..8 {
        for b in 0..8 {
            let comm: Vec<Vec<u64>> = matmul(&f, &matrix(&ta, a), &matrix(&ta, b))
                .into_iter()
                .zip(matmul(&f, &matrix(&ta, b), &matrix(&ta, a)))
                .map(|(r1, r2)| r1.into_iter().zip(r2).map(|(x, y)| f.sub(x, y)).collect())
                .collect();
            for (x, row) in comm.iter().enumerate() {
                for (y, &entry) in row.iter().enumerate() {
                    let rhs = (0..8).fold(0, |acc, c| {
                        f.add(
                            acc,
                            f.mul(f.mul(i, fabc.get(&[a, b, c])), ta.get(&[c, x, y])),
                        )
                    });
                    assert_eq!(entry, rhs);
                }
            }
        }
    }
    let u1 = GaugeFactor::new("B", "U(1)", "gp").unwrap();
    let q = Rep::Charge(Rational::new(-1, 3));
    assert_eq!(
        u1.generators(&q, &f).unwrap().get(&[0, 0, 0]),
        f.rational(&Rational::new(-1, 3)).unwrap()
    );
    assert_eq!(u1.dynkin_index(&q, &f).unwrap(), Rational::new(1, 9));
    assert_eq!(u1.casimir(&q, &f).unwrap(), Rational::new(1, 9));
    for bad in [
        "SO(3)", "SU(1)", "SU(x)", "SU()", "SU(3", "U(2)", "su(3)", "E8",
    ] {
        assert!(
            matches!(
                GaugeFactor::new("X", bad, "g"),
                Err(GroupError::UnsupportedGroup(_))
            ),
            "{bad}"
        );
    }
    for bad in ["6", "S", "Abar", "", "3", "f"] {
        assert!(
            matches!(
                su3.parse_rep(bad),
                Err(GroupError::UnsupportedRepresentation { .. })
            ),
            "{bad}"
        );
    }
    assert!(u1.parse_rep("F").is_err() && u1.check_rep(&Rep::Fundamental).is_err());
    assert!(su3.check_rep(&Rep::Charge(Rational::from(1))).is_err());
}

#[test]
fn invariant_tensor_spaces() {
    let f = field();
    let su3 = GaugeFactor::new("G", "SU(3)", "g_s").unwrap();
    let su2 = GaugeFactor::new("W", "SU(2)", "g").unwrap();
    use Rep::{Adjoint as A, Antifundamental as Fb, Fundamental as F};
    assert_eq!(su3.invariant_tensors(&[A, A, A], &f).unwrap().len(), 2); // f and d
    assert_eq!(su2.invariant_tensors(&[A, A, A], &f).unwrap().len(), 1); // epsilon
    assert_eq!(su3.invariant_tensors(&[Fb, F], &f).unwrap().len(), 1);
    assert_eq!(su3.invariant_tensors(&[F, F], &f).unwrap().len(), 0);
    assert_eq!(su3.invariant_tensors(&[F, F, F], &f).unwrap().len(), 1);
    let eps2 = su2.invariant_tensors(&[F, F], &f).unwrap();
    assert_eq!(eps2.len(), 1);
    assert_eq!(eps2[0].get(&[0, 0]), 0);
    assert_eq!(f.add(eps2[0].get(&[0, 1]), eps2[0].get(&[1, 0])), 0);
    assert_eq!(su3.invariant_tensors(&[Fb, A, F], &f).unwrap().len(), 1); // the generator itself
}

#[test]
fn product_generators_close() {
    let f = field();
    let group = GaugeGroup::new(vec![
        GaugeFactor::new("G", "SU(3)", "g_s").unwrap(),
        GaugeFactor::new("W", "SU(2)", "g").unwrap(),
        GaugeFactor::new("B", "U(1)", "gp").unwrap(),
    ])
    .unwrap();
    let reps = [
        Rep::Fundamental,
        Rep::Fundamental,
        Rep::Charge(Rational::new(1, 6)),
    ];
    let t = group.multiplet_generators(&reps, &f, None).unwrap();
    assert_eq!(t.shape(), &[12, 6, 6]);
    // generators of different factors commute
    let (g0, w0) = (matrix(&t, 0), matrix(&t, 8));
    assert_eq!(matmul(&f, &g0, &w0), matmul(&f, &w0, &g0));
    // couplings multiply the blocks of their factor
    let c = group
        .multiplet_generators(&reps, &f, Some(&[2, 3, 5]))
        .unwrap();
    for (a, scale) in [(0, 2), (9, 3), (11, 5)] {
        for x in 0..6 {
            for y in 0..6 {
                assert_eq!(c.get(&[a, x, y]), f.mul(scale, t.get(&[a, x, y])));
            }
        }
    }
    assert!(matches!(
        group.multiplet_generators(&reps[..2], &f, None),
        Err(GroupError::RepresentationCount {
            reps: 2,
            factors: 3
        })
    ));
}

/// `isqrt(p/2)` of the standard prime: one-prime reconstruction certifies only
/// `|n|, d <= 32,760`.
const ONE_PRIME_BOUND: i64 = 32_760;

fn beyond_one_prime(q: &Rational) -> bool {
    let bound = Integer::from(ONE_PRIME_BOUND);
    q.numerator().abs() > bound || q.denominator() > bound
}

/// A certified value is right; a refusal is named (too many primes, or a
/// denominator that one of the primes divides); never a wrong value.
fn right_or_refused(got: Result<Rational, GroupError>, expected: &Rational, label: &str) -> bool {
    match got {
        Ok(value) => {
            assert_eq!(&value, expected, "{label}");
            true
        }
        Err(GroupError::Exact(
            ExactError::Unstable(_) | ExactError::DenominatorVanishes { .. },
        )) => false,
        Err(other) => panic!("{label}: {other}"),
    }
}

/// The Dynkin index and the Casimir of a U(1) charge `1/256` are `1/65536` (one-prime
/// reconstruction gave `-32752/129` without an error).
#[test]
fn invariants_of_a_small_charge_are_exact() {
    let f = field();
    let u1 = GaugeFactor::new("B", "U(1)", "gp").unwrap();
    let q = Rep::Charge(Rational::new(1, 256));
    assert_eq!(u1.casimir(&q, &f).unwrap(), Rational::new(1, 65_536));
    assert_eq!(u1.dynkin_index(&q, &f).unwrap(), Rational::new(1, 65_536));
    // the same in a product group: S^(B) = q^2 dim(F of SU(3)) = 3/65536, C^(B) = q^2
    let group = GaugeGroup::new(vec![
        GaugeFactor::new("G", "SU(3)", "g_s").unwrap(),
        u1.clone(),
    ])
    .unwrap();
    let inv = group.invariants(&[Rep::Fundamental, q], &f).unwrap();
    assert_eq!(
        inv.dynkin,
        vec![Rational::new(1, 2), Rational::new(3, 65_536)]
    );
    assert_eq!(
        inv.casimir,
        vec![Rational::new(4, 3), Rational::new(1, 65_536)]
    );
}

/// A family of charges whose squares lie just below and just above the
/// one-prime bound (`180^2 = 32400 < 32760 < 181^2 = 32761`), with numerators
/// and denominators on both sides: every value is right or refused by name,
/// never wrong; values too large for [`MAX_RECONSTRUCTION_PRIMES`] primes are
/// refused.
#[test]
fn values_around_the_one_prime_bound_are_right_or_refused() {
    let f = field();
    let u1 = GaugeFactor::new("B", "U(1)", "gp").unwrap();
    let group = GaugeGroup::new(vec![
        GaugeFactor::new("W", "SU(2)", "g").unwrap(),
        u1.clone(),
    ])
    .unwrap();
    let near = [
        1i64, 2, 3, 179, 180, 181, 182, 255, 256, 257, 32_759, 32_761,
    ];
    let (mut checked, mut beyond, mut right) = (0, 0, 0);
    for &a in &near {
        for &b in &near {
            for sign in [1, -1] {
                let charge = Rational::new(sign * a, b);
                let square = charge.clone() * charge.clone();
                let rep = Rep::Charge(charge.clone());
                let label = format!("q = {charge}");
                right += right_or_refused(u1.casimir(&rep, &f), &square, &label) as usize;
                right += right_or_refused(u1.dynkin_index(&rep, &f), &square, &label) as usize;
                // the doublet of charge q: S^(B) = 2 q^2, C = (3/4, q^2)
                match group.invariants(&[Rep::Fundamental, rep], &f) {
                    Ok(inv) => {
                        assert_eq!(inv.dynkin[1], Rational::from(2) * square.clone(), "{label}");
                        assert_eq!(
                            inv.casimir,
                            vec![Rational::new(3, 4), square.clone()],
                            "{label}"
                        );
                        right += 1;
                    }
                    Err(GroupError::Exact(ExactError::Unstable(_))) => {}
                    Err(other) => panic!("{label}: {other}"),
                }
                checked += 3;
                beyond += beyond_one_prime(&square) as usize;
            }
        }
    }
    // most of the family (196 of 288 squares) lies beyond one prime's bound, the rest within it;
    // every value came back right
    assert!(
        beyond > 150 && beyond < 2 * near.len() * near.len(),
        "{beyond}"
    );
    assert_eq!(right, checked);
    // a charge of about 2^130: its square needs more than MAX_RECONSTRUCTION_PRIMES primes
    let mut huge = Integer::one();
    for _ in 0..130 {
        huge = &huge * &Integer::from(2);
    }
    let charge = Rational::from((&huge + &Integer::one(), huge.clone()));
    assert!(matches!(
        u1.casimir(&Rep::Charge(charge), &f),
        Err(GroupError::Exact(ExactError::Unstable(n))) if n == MAX_RECONSTRUCTION_PRIMES
    ));
}

/// SU(N) beyond the roots of the standard primes: the certifying primes carry
/// the roots `sqrt(2 k (k + 1)) = 2 sqrt(k (k + 1) / 2)` the generators need
/// (SU(6) and SU(7) add `sqrt(15)` and `sqrt(21)`).
#[test]
fn invariants_of_larger_unitary_groups() {
    for n in [6usize, 7] {
        let su = GaugeFactor::new("X", &format!("SU({n})"), "g").unwrap();
        let roots = SpecialUnitary::new(n);
        // a field in which the generators exist: k (k + 1) / 2 for k < n, and -1
        let squares: Vec<i64> = std::iter::once(-1)
            .chain((1..n as i64).map(|k| k * (k + 1) / 2))
            .collect();
        let f = PrimeField::find((1 << 31) - (1 << 20), &squares);
        assert_eq!(roots.generators(&f).unwrap().shape()[0], n * n - 1);
        let n_q = Rational::from(n as i64);
        assert_eq!(
            su.dynkin_index(&Rep::Fundamental, &f).unwrap(),
            Rational::new(1, 2)
        );
        assert_eq!(
            su.casimir(&Rep::Fundamental, &f).unwrap(),
            (n_q.clone() * n_q.clone() - Rational::from(1)) / (Rational::from(2) * n_q.clone())
        );
        assert_eq!(su.casimir(&Rep::Adjoint, &f).unwrap(), n_q);
    }
}
