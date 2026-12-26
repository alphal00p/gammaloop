//! Exact arithmetic: the cases of the Python oracle's `test_exact.py`,
//! `test_linalg.py` and the linear-algebra half of
//! `test_independent_groups_linalg.py` (of the Python oracle), ported as
//! behaviour, plus the cases where this port deliberately differs.

mod support;

use std::time::Instant;

use feynkit_renorm::exact::{
    ExactError, FieldMatrix, Interpolation, PrimeField, PrimeSequence, Residue, parse_rational,
    reconstruct_rationals_over,
};
use support::Words;
use symbolica::{
    domains::{finite_field::Zp64, integer::Integer, rational::Rational},
    tensors::matrix::Matrix,
};

fn q(n: i64, d: i64) -> Rational {
    Rational::new(n, d)
}

fn random_rows(field: &PrimeField, words: &mut Words, rows: usize, cols: usize) -> Vec<Vec<u64>> {
    (0..rows)
        .map(|_| (0..cols).map(|_| words.element(field)).collect())
        .collect()
}

fn product(field: &PrimeField, a: &[Vec<u64>], b: &[Vec<u64>]) -> Vec<Vec<u64>> {
    a.iter()
        .map(|row| {
            (0..b[0].len())
                .map(|j| {
                    row.iter()
                        .zip(b)
                        .fold(0, |acc, (&x, brow)| field.add(acc, field.mul(x, brow[j])))
                })
                .collect()
        })
        .collect()
}

fn entries(field: &PrimeField, m: &Matrix<Zp64>) -> Vec<Vec<u64>> {
    field.entries(m)
}

// ------------------------------------------------------------------------------------------ test_exact.py

#[test]
fn primality_and_prime_search_are_deterministic() {
    let small: Vec<u64> = (0..30).filter(|&n| PrimeField::is_prime(n)).collect();
    assert_eq!(small, vec![2, 3, 5, 7, 11, 13, 17, 19, 23, 29]);
    assert!(PrimeField::is_prime((1 << 61) - 1) && !PrimeField::is_prime((1 << 61) + 1));
    let p = PrimeField::find(1_000_000, &[-1, 3]);
    assert_eq!(p, PrimeField::find(1_000_000, &[-1, 3]));
    assert_eq!(p.p() % 12, 1);
    // the prime of the frozen oracle's fixtures (fields/*.json "prime")
    let fixture = support::json("fields/sm_one_family.json");
    assert_eq!(
        PrimeField::standard().p(),
        fixture["prime"].as_u64().unwrap()
    );
    assert!(
        PrimeField::new(1).is_err() && PrimeField::new(9).is_err() && PrimeField::new(2).is_err()
    );
}

#[test]
fn roots_and_reconstruction() {
    let field = PrimeField::standard();
    let i = field.i().unwrap();
    assert_eq!(field.mul(i, i), field.p() - 1);
    for n in [2, 3, 5, 6, 7, 10] {
        let r = field.sqrt(field.int(n)).unwrap();
        assert_eq!(field.mul(r, r), field.int(n));
        assert!(r <= field.p() - r);
    }
    for x in [q(-95, 162), q(11, 216), q(0, 1), q(-7, 1)] {
        assert_eq!(field.reconstruct(field.rational(&x).unwrap()).unwrap(), x);
    }
    // sqrt(3) is not a small rational
    let root3 = field.sqrt(3).unwrap();
    assert!(matches!(
        field.reconstruct(root3),
        Err(ExactError::NoReconstruction { .. })
    ));
    assert_ne!(PrimeField::standard().p(), PrimeField::second().p());
    // the image of i agrees with the exported samples of the oracle (same root choice)
    let samples = support::json("samples/sm.json.gz");
    for dim in ["4", "6"] {
        let s = &samples["dimensions"][dim];
        assert_eq!(s["prime"].as_u64().unwrap(), field.p());
        assert_eq!(s["i"].as_u64().unwrap(), i);
    }
}

#[test]
fn linear_algebra_over_a_small_field() {
    let field = PrimeField::new(101).unwrap();
    let m = field
        .matrix(&[vec![1, 2, 3], vec![2, 4, 6], vec![1, 0, 1]])
        .unwrap();
    assert_eq!(m.rank(), 2);
    let kernel = m.nullspace();
    assert_eq!(kernel.nrows(), 1);
    let v: Vec<Vec<u64>> = entries(&field, &kernel)[0]
        .iter()
        .map(|&x| vec![x])
        .collect();
    assert!(
        product(&field, &entries(&field, &m), &v)
            .iter()
            .flatten()
            .all(|&x| x == 0)
    );
    assert_eq!(field.int(-1), 100);
}

// ------------------------------------------------------------------------------------------ test_linalg.py

#[test]
fn rank_nullspace_solve_small() {
    let field = PrimeField::standard();
    let m = field
        .matrix(&[vec![1, 2, 3], vec![2, 4, 6], vec![1, 0, 1]])
        .unwrap();
    assert_eq!(m.rank(), 2);
    assert_eq!(m.independent_columns(), vec![0, 1]);
    let kernel = m.nullspace();
    assert_eq!((kernel.nrows(), kernel.ncols()), (1, 3));
    // the reduced kernel vector is (-1, -1, 1): rational reconstruction recovers it
    let reconstructed: Vec<Rational> = entries(&field, &kernel)[0]
        .iter()
        .map(|&x| field.reconstruct(x).unwrap())
        .collect();
    assert_eq!(reconstructed, vec![q(-1, 1), q(-1, 1), q(1, 1)]);
    let x = m
        .solve_exact(&field.matrix(&[vec![6], vec![12], vec![2]]).unwrap())
        .unwrap();
    assert_eq!(
        entries(&field, &(&m * &x)),
        vec![vec![6], vec![12], vec![2]]
    );
    let two = field
        .matrix(&[vec![6, 1], vec![12, 0], vec![2, 0]])
        .unwrap();
    assert_eq!(
        m.solve_exact(&two).unwrap_err(),
        ExactError::InconsistentSystem(vec![1])
    );
    assert!(!m.column_space_contains(&field.matrix(&[vec![1], vec![0], vec![0]]).unwrap()));
    let b = field.matrix(&[vec![6], vec![12], vec![2]]).unwrap();
    assert_eq!(m.solve_unique(&b).unwrap_err(), ExactError::NotUnique(1));
}

#[test]
fn random_low_rank() {
    let field = PrimeField::standard();
    let mut words = Words::new(1);
    let a = random_rows(&field, &mut words, 300, 17);
    let b = random_rows(&field, &mut words, 17, 40);
    let m = field.matrix(&product(&field, &a, &b)).unwrap();
    assert_eq!(m.rank(), 17);
    let kernel = m.nullspace();
    assert_eq!((kernel.nrows(), kernel.ncols()), (23, 40));
    assert!((&m * &kernel.transpose()).is_zero());
    assert_eq!(kernel.rank(), 23);
}

#[test]
fn performance_hundred_unknowns() {
    // about a hundred unknowns against a few thousand rows (the size of the Slavnov-Taylor systems)
    let field = PrimeField::standard();
    let mut words = Words::new(3);
    let small = |w: &mut Words, r, c| -> Vec<Vec<u64>> {
        (0..r)
            .map(|_| (0..c).map(|_| w.below(1 << 15)).collect())
            .collect()
    };
    let a = small(&mut words, 3000, 90);
    let b = small(&mut words, 90, 110);
    let x_true = small(&mut words, 110, 1);
    let m = field.matrix(&product(&field, &a, &b)).unwrap();
    let rhs = product(&field, &entries(&field, &m), &x_true);
    let start = Instant::now();
    assert_eq!(m.rank(), 90);
    let x = m.solve_exact(&field.matrix(&rhs).unwrap()).unwrap();
    assert_eq!(entries(&field, &(&m * &x)), rhs);
    // a generous bound: other programs may load the host heavily
    assert!(
        start.elapsed().as_secs_f64() < 60.0,
        "{:?}",
        start.elapsed()
    );
}

#[test]
fn rational_reconstruction_and_crt() {
    let field = PrimeField::standard();
    for x in [q(0, 1), q(-3, 7), q(8, 3), q(-1201, 1999)] {
        assert_eq!(field.reconstruct(field.rational(&x).unwrap()).unwrap(), x);
    }
    let second = PrimeField::second();
    let combined = Residue::new(3.into(), field.p().into())
        .combine(&Residue::new(5.into(), second.p().into()));
    assert_eq!(field.integer(combined.value()), 3);
    assert_eq!(second.integer(combined.value()), 5);
    assert_eq!(
        combined.modulus(),
        &(&Integer::from(field.p()) * &Integer::from(second.p()))
    );
}

#[test]
fn reconstruct_rationals_over_several_primes() {
    // rationals far beyond the single-prime bound sqrt(p/2) need several primes and are confirmed
    let targets = vec![
        Rational::from((
            Integer::from(123_456_789_011_i64),
            Integer::from(98_765_432),
        )),
        q(-7, 3),
        q(0, 1),
        Rational::from((Integer::from(1_000_000_000_039_i64), Integer::from(17))),
    ];
    let images = |field: &PrimeField| {
        targets
            .iter()
            .map(|t| field.rational(t))
            .collect::<Result<Vec<_>, _>>()
    };
    let mut calls = Vec::new();
    let out = PrimeSequence::standard()
        .reconstruct_rationals(8, |field| {
            calls.push(field.p());
            images(field)
        })
        .unwrap();
    assert_eq!(out, targets);
    assert!(calls.len() >= 3);
    let mut sorted = calls.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), calls.len());
    let half = PrimeSequence::standard()
        .reconstruct_rationals(8, |f| Ok(vec![f.rational(&q(5, 2))?]))
        .unwrap();
    assert_eq!(half, vec![q(5, 2)]);
    // never confirmed by a second prime
    assert_eq!(
        PrimeSequence::standard()
            .reconstruct_rationals(1, images)
            .unwrap_err(),
        ExactError::Unstable(1)
    );
}

#[test]
fn split_gaussian() {
    let field = PrimeField::standard();
    let (re, im) = (q(2, 3), q(-5, 7));
    let i = field.i().unwrap();
    let (r, m) = (field.rational(&re).unwrap(), field.rational(&im).unwrap());
    let plus = field.add(r, field.mul(m, i));
    let minus = field.sub(r, field.mul(m, i));
    let (a, b) = field.split_gaussian(plus, minus).unwrap();
    assert_eq!(
        (field.reconstruct(a).unwrap(), field.reconstruct(b).unwrap()),
        (re, im)
    );
}

#[test]
fn interpolation_and_polynomial_reconstruction() {
    // f0 = 3/4 g^2 h - 2 h^3 + 1/3,  f1 = g h / 5
    let evaluate = |f: &PrimeField, pt: &[u64]| -> Result<Vec<u64>, ExactError> {
        let (g, h) = (pt[0], pt[1]);
        let f0 = f.add(
            f.sub(
                f.mul(f.rational(&q(3, 4))?, f.mul(f.mul(g, g), h)),
                f.mul(2, f.pow(h, 3)),
            ),
            f.rational(&q(1, 3))?,
        );
        let f1 = f.mul(f.mul(g, h), f.rational(&q(1, 5))?);
        Ok(vec![f0, f1])
    };
    let polys = Interpolation::new(2, 3)
        .reconstruct(PrimeSequence::standard(), 8, evaluate)
        .unwrap();
    assert_eq!(polys.len(), 2);
    let f0: Vec<(Vec<u32>, Rational)> = polys[0].clone().into_iter().collect();
    let mut expected0 = vec![
        (vec![2, 1], q(3, 4)),
        (vec![0, 3], q(-2, 1)),
        (vec![0, 0], q(1, 3)),
    ];
    expected0.sort();
    assert_eq!(f0, expected0);
    assert_eq!(
        polys[1].clone().into_iter().collect::<Vec<_>>(),
        vec![(vec![1, 1], q(1, 5))]
    );
    assert_eq!(
        Interpolation::new(2, 2).homogeneous().monomials(),
        vec![vec![2, 0], vec![1, 1], vec![0, 2]]
    );
    // a degree bound that is too small is detected
    assert!(matches!(
        Interpolation::new(2, 2).interpolate(&PrimeField::standard(), evaluate),
        Err(ExactError::InconsistentSystem(_))
    ));
}

// ------------------------------------------------------------------------- test_independent_groups_linalg.py

#[test]
fn rank_deficient_systems() {
    let field = PrimeField::standard();
    let mut words = Words::new(71);
    let u = random_rows(&field, &mut words, 20, 3);
    let v = random_rows(&field, &mut words, 3, 15);
    let a_rows = product(&field, &u, &v);
    let a = field.matrix(&a_rows).unwrap();
    assert_eq!(a.rank(), 3);
    let kernel = a.nullspace();
    assert_eq!((kernel.nrows(), kernel.ncols()), (12, 15));
    assert!((&a * &kernel.transpose()).is_zero());
    assert_eq!(kernel.rank(), 12);
    let x0 = random_rows(&field, &mut words, 15, 1);
    let b = product(&field, &a_rows, &x0);
    let x = a.solve_exact(&field.matrix(&b).unwrap()).unwrap();
    assert_eq!(entries(&field, &(&a * &x)), b);
    assert_eq!(
        a.solve_unique(&field.matrix(&b).unwrap()).unwrap_err(),
        ExactError::NotUnique(12)
    );
    // duplicated columns, zero rows and a zero matrix
    let dup: Vec<Vec<u64>> = a_rows
        .iter()
        .map(|r| [r.as_slice(), &r[..2]].concat())
        .collect();
    let dup = field.matrix(&dup).unwrap();
    assert_eq!(dup.rank(), 3);
    assert_eq!(dup.independent_columns(), a.independent_columns());
    assert_eq!(field.matrix(&vec![vec![0; 5]; 4]).unwrap().rank(), 0);
    let empty = Matrix::new(0, 4, field.ring().clone());
    let full = empty.nullspace();
    assert_eq!(
        entries(&field, &full),
        (0..4)
            .map(|i| (0..4).map(|j| (i == j) as u64).collect())
            .collect::<Vec<Vec<u64>>>()
    );
    // entries far beyond 2^63 are reduced exactly
    let big = |e: u64| field.integer(&Integer::from(2).pow(e));
    let rows = vec![
        vec![field.add(big(80), 1), big(70)],
        vec![field.mul(3, field.add(big(80), 1)), field.mul(3, big(70))],
    ];
    assert_eq!(field.matrix(&rows).unwrap().rank(), 1);
}

#[test]
fn system_without_solution() {
    let field = PrimeField::standard();
    let mut words = Words::new(72);
    let a_rows = product(
        &field,
        &random_rows(&field, &mut words, 6, 2),
        &random_rows(&field, &mut words, 2, 4),
    );
    let a = field.matrix(&a_rows).unwrap();
    let good = product(&field, &a_rows, &random_rows(&field, &mut words, 4, 1));
    let mut bad = good.clone();
    bad[0][0] = field.add(bad[0][0], 1); // leaves the 2-dimensional column space
    assert_eq!(
        a.solve_exact(&field.matrix(&bad).unwrap()).unwrap_err(),
        ExactError::InconsistentSystem(vec![0])
    );
    let both: Vec<Vec<u64>> = (0..6)
        .map(|r| vec![good[r][0], bad[r][0], good[r][0]])
        .collect();
    assert_eq!(
        a.solve_exact(&field.matrix(&both).unwrap()).unwrap_err(),
        ExactError::InconsistentSystem(vec![1])
    );
    assert!(a.column_space_contains(&field.matrix(&good).unwrap()));
    assert!(!a.column_space_contains(&field.matrix(&bad).unwrap()));
}

/// A deliberate difference from the oracle: `linalg.solve` row-reduces the
/// right-hand sides together with the matrix and reports only the right-hand
/// sides that become pivots, so a second inconsistent right-hand side that
/// depends on the first one modulo the column space is not named. This port
/// names every inconsistent right-hand side.
#[test]
fn every_inconsistent_right_hand_side_is_named() {
    let field = PrimeField::standard();
    let a = field.matrix(&[vec![1, 0], vec![0, 1], vec![0, 0]]).unwrap();
    // columns: inconsistent, consistent, inconsistent (= 2 x the first plus a consistent one)
    let b = field
        .matrix(&[vec![0, 1, 3], vec![0, 2, 5], vec![1, 0, 2]])
        .unwrap();
    assert_eq!(
        a.solve_exact(&b).unwrap_err(),
        ExactError::InconsistentSystem(vec![0, 2])
    );
}

#[test]
fn large_denominators_need_several_primes() {
    // x = A^-1 b with numerators and denominators of about 10^25: exact by CRT over several primes,
    // and two primes are not enough
    let mut words = Words::new(73);
    let n = 4;
    let a: Vec<Vec<i64>> = (0..n)
        .map(|_| (0..n).map(|_| words.below(101) as i64 - 50).collect())
        .collect();
    let big = |w: &mut Words| {
        &(&Integer::from(10).pow(24) * &Integer::from(1 + w.below(9) as i64))
            + &Integer::from(w.next_word())
    };
    let x: Vec<Rational> = (0..n)
        .map(|k| {
            let num = big(&mut words);
            let num = if k % 2 == 1 { -num } else { num };
            Rational::from((num, big(&mut words)))
        })
        .collect();
    let b: Vec<Rational> = a
        .iter()
        .map(|row| {
            row.iter().zip(&x).fold(Rational::from(0), |acc, (&c, xj)| {
                acc + Rational::from(c) * xj.clone()
            })
        })
        .collect();
    let compute = |field: &PrimeField| -> Result<Vec<u64>, ExactError> {
        let am: Vec<Vec<u64>> = a
            .iter()
            .map(|r| r.iter().map(|&c| field.int(c)).collect())
            .collect();
        let bm: Vec<Vec<u64>> = b
            .iter()
            .map(|v| Ok(vec![field.rational(v)?]))
            .collect::<Result<_, ExactError>>()?;
        let solution = field.matrix(&am)?.solve_unique(&field.matrix(&bm)?)?;
        Ok(field.entries(&solution).into_iter().flatten().collect())
    };
    assert_eq!(
        PrimeSequence::standard()
            .reconstruct_rationals(8, compute)
            .unwrap(),
        x
    );
    assert_eq!(
        PrimeSequence::standard()
            .reconstruct_rationals(2, compute)
            .unwrap_err(),
        ExactError::Unstable(2)
    );
}

#[test]
fn rational_reconstruction_edges() {
    let field = PrimeField::standard();
    let m = &Integer::from(field.p()) * &Integer::from(PrimeField::second().p());
    for x in [
        q(-7, 3),
        q(0, 1),
        Rational::from((Integer::from(1), Integer::from(1_000_000_007))),
        Rational::from((Integer::from(-1_000_000_000), Integer::from(3))),
    ] {
        let residue = &(&x.numerator() * &x.denominator().mod_inverse(&m)) % &m;
        assert_eq!(Residue::new(residue, m.clone()).reconstruct().unwrap(), x);
    }
    // the bound isqrt(p/2) itself is certified
    let mut bound = 0u64;
    while (bound + 1) * (bound + 1) <= field.p() / 2 {
        bound += 1;
    }
    for x in [
        q(-7, 3),
        q(12345, 678),
        Rational::from((
            Integer::from(-(bound as i64)),
            Integer::from(bound as i64 - 1),
        )),
        Rational::from((Integer::from(bound as i64 - 1), Integer::from(bound as i64))),
    ] {
        assert_eq!(field.reconstruct(field.rational(&x).unwrap()).unwrap(), x);
    }
    // beyond the bound one prime cannot certify: another small rational or a refusal
    let big = Rational::from((Integer::from((1 << 30) + 1), Integer::from((1 << 30) + 3)));
    if let Ok(other) = field.reconstruct(field.rational(&big).unwrap()) {
        assert_ne!(other, big);
    }
}

#[test]
fn interpolation_degree_bound_is_checked() {
    let field = PrimeField::standard();
    let cubic = |f: &PrimeField, pt: &[u64]| -> Result<Vec<u64>, ExactError> {
        let (x, y) = (pt[0], pt[1]);
        Ok(vec![f.add(
            f.add(f.mul(3, f.pow(x, 3)), f.mul(5, f.mul(x, y))),
            7,
        )])
    };
    assert!(matches!(
        Interpolation::new(2, 2).interpolate(&field, cubic),
        Err(ExactError::InconsistentSystem(_))
    ));
    let values = |f: &PrimeField, pt: &[u64]| -> Result<Vec<u64>, ExactError> {
        let (x, y) = (pt[0], pt[1]);
        Ok(vec![f.add(
            f.add(
                f.mul(f.rational(&q(1, 3))?, f.pow(x, 3)),
                f.mul(5, f.mul(x, y)),
            ),
            7,
        )])
    };
    let polys = Interpolation::new(2, 3)
        .reconstruct(PrimeSequence::standard(), 8, values)
        .unwrap();
    let mut got: Vec<(Vec<u32>, Rational)> = polys[0].clone().into_iter().collect();
    got.sort();
    let mut expected = vec![
        (vec![3, 0], q(1, 3)),
        (vec![1, 1], q(5, 1)),
        (vec![0, 0], q(7, 1)),
    ];
    expected.sort();
    assert_eq!(got, expected);
}

#[test]
fn rationals_are_read_exactly() {
    assert_eq!(parse_rational("1/6").unwrap(), q(1, 6));
    assert_eq!(parse_rational(" -2/4 ").unwrap(), q(-1, 2));
    assert_eq!(parse_rational("-0.125").unwrap(), q(-1, 8));
    assert_eq!(parse_rational("+3").unwrap(), q(3, 1));
    for bad in ["", "x", "1/0", "1.", ".5x", "1/2/3", "--1", "F"] {
        assert!(parse_rational(bad).is_err(), "{bad:?}");
    }
}

/// Wang's condition `gcd(n, d) = 1` matters for a composite modulus (a product
/// of primes from the Chinese remainder theorem). Over unbalanced two-prime
/// moduli, a pair within the bound with a common factor of the modulus exists
/// (`26 = 9/12 (mod 303)`, but `3/4` is not `26`): every accepted
/// reconstruction is congruent to the residue, with a denominator prime to the
/// modulus, and those pairs are refused.
#[test]
fn reconstruction_modulo_a_product_of_two_primes_is_congruent_or_refused() {
    let refused_pair = Residue::new(Integer::from(26), Integer::from(303)).reconstruct();
    assert!(matches!(
        refused_pair,
        Err(ExactError::NoReconstruction { .. })
    ));
    for (p, q) in [(3i64, 101i64), (5, 1009), (7, 10_007)] {
        let m = Integer::from(p * q);
        let (mut accepted, mut refused) = (0, 0);
        for x in 0..p * q {
            match Residue::new(Integer::from(x), m.clone()).reconstruct() {
                Ok(r) => {
                    let (n, d) = (r.numerator(), r.denominator());
                    assert!(d.gcd(&m).is_one(), "{x} mod {m}: {r}");
                    let diff = &n - &(&Integer::from(x) * &d);
                    assert!((&diff % &m).is_zero(), "{x} mod {m}: {r}");
                    accepted += 1;
                }
                Err(ExactError::NoReconstruction { .. }) => refused += 1,
                Err(other) => panic!("{other}"),
            }
        }
        assert!(accepted > 0 && refused > 0, "{m}: {accepted} {refused}");
    }
}

/// A system with zero equations keeps its unknowns.
#[test]
fn zero_equations_keep_their_unknowns() {
    let field = PrimeField::new(101).unwrap();
    let m = field.matrix_with_columns(&[], 4).unwrap();
    assert_eq!((m.nrows(), m.ncols()), (0, 4));
    assert_eq!(m.rank(), 0);
    let kernel = field.entries(&m.nullspace());
    assert_eq!(kernel.len(), 4);
    for (j, v) in kernel.iter().enumerate() {
        assert_eq!(v.iter().filter(|&&x| x != 0).count(), 1);
        assert_eq!(v[j], 1);
    }
    let rows = vec![vec![1, 2, 3, 4]];
    assert_eq!(
        field.entries(&field.matrix_with_columns(&rows, 4).unwrap()),
        field.entries(&field.matrix(&rows).unwrap())
    );
    assert!(matches!(
        field.matrix_with_columns(&rows, 3),
        Err(ExactError::ShapeMismatch(_))
    ));
}

/// The reconstruction over a caller's first field followed by a sequence: values beyond one prime's
/// bound come back exactly; repeated primes are used once; the caller's error type passes through.
#[test]
fn reconstruction_over_a_first_field_and_a_sequence() {
    let values = [q(1, 65_536), q(-32_752, 129), q(123_456_789, 987_654_321)];
    let first = PrimeField::standard();
    let fields = std::iter::once(first.clone()).chain(PrimeSequence::standard());
    let mut primes = Vec::new();
    let got = reconstruct_rationals_over(fields, 8, |f| {
        primes.push(f.p());
        values
            .iter()
            .map(|v| f.rational(v))
            .collect::<Result<Vec<_>, ExactError>>()
    })
    .unwrap();
    assert_eq!(got, values);
    // the standard prime is first and is not used twice
    assert_eq!(primes[0], first.p());
    assert!(
        primes.len() >= 3 && primes[1..].iter().all(|&p| p != first.p()),
        "{primes:?}"
    );
    // one prime alone is wrong for 1/65536, as documented
    assert_eq!(
        first
            .reconstruct(first.rational(&q(1, 65_536)).unwrap())
            .unwrap(),
        q(-32_752, 129)
    );
    #[derive(Debug, PartialEq)]
    enum Mine {
        Exact(ExactError),
        Stop,
    }
    impl From<ExactError> for Mine {
        fn from(e: ExactError) -> Self {
            Mine::Exact(e)
        }
    }
    let stop = reconstruct_rationals_over(PrimeSequence::standard(), 4, |_| {
        Err::<Vec<u64>, _>(Mine::Stop)
    });
    assert_eq!(stop.unwrap_err(), Mine::Stop);
    let unstable = reconstruct_rationals_over(PrimeSequence::standard(), 2, |f| {
        Ok::<_, Mine>(vec![f.rational(&values[2])?])
    });
    assert_eq!(unstable.unwrap_err(), Mine::Exact(ExactError::Unstable(2)));
}
