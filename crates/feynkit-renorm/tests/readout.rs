//! The readouts of the order-`l` recipe and the constants a readout may contain
//! (port of the oracle's `test_readout.py`, the parts without loop graphs).
//!
//! * Lemma 1 (report sec:m-K): for `F(eta, eps) = sum c[r, k] eta^r eps^-k` the
//!   pole part of `F(eps, eps)` at `eps^-j` is `pole(j)` and its `eps^n`
//!   coefficient `at_eta_eps(n)`; checked on 200 random exact data against an
//!   independent expansion (the substitution `eta = eps` done term by term on
//!   exponent maps, no shared code with the readouts).
//! * The read-offs on synthetic data with two pole orders, with the negative
//!   control of a read-off that forgets the `eta^2 / eps^2` term.
//! * The transcendental channel: `logM` is never admitted; `zeta3` only where
//!   THE class rule admits it (by scheme, ghost number and key), checked per
//!   key before the keys are summed.
//! * Order units: `(-i)^(l - L)`.

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    constants::{ClassAdmission, ConstantError, Ghost, Scheme},
    exact::PrimeField,
    readout::{BREAKING, Channel, Kind, Laurent, POLE, RATIONAL, Readout, ReadoutError},
};
use symbolica::domains::rational::Rational;

fn f() -> PrimeField {
    PrimeField::standard()
}

fn img(q: &Rational) -> u64 {
    f().rational(q).unwrap()
}

fn lau(
    coeffs: &[((i32, i32), Rational)],
    exact: bool,
    trans: &[(&str, (i32, i32), Rational)],
) -> Laurent {
    lau_at(2, coeffs, exact, trans)
}

/// [`lau`] at `loops` loops (a readout's class rule is bound to the data's order).
fn lau_at(
    loops: u32,
    coeffs: &[((i32, i32), Rational)],
    exact: bool,
    trans: &[(&str, (i32, i32), Rational)],
) -> Laurent {
    let c: Channel = coeffs.iter().map(|(k, q)| (*k, vec![img(q)])).collect();
    let mut t: BTreeMap<String, Channel> = BTreeMap::new();
    for (name, k, q) in trans {
        t.entry((*name).to_owned())
            .or_default()
            .insert(*k, vec![img(q)]);
    }
    Laurent::with_transcendental(loops, f(), 1, c, t, exact).unwrap()
}

/// THE class rule of tagged ghost-number-0 data of order `order`.
fn tagged0(order: u32) -> ClassAdmission {
    ClassAdmission {
        order,
        scheme: Scheme::Tagged,
        ghost: Ghost::Zero,
    }
}

fn value(r: &Readout, l: &Laurent) -> u64 {
    r.value(l, &tagged0(2)).unwrap()[0]
}

/// A small deterministic generator (no dependence on the crate's streams).
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + (self.next() % ((hi - lo + 1) as u64)) as i64
    }
}

#[test]
fn lemma_one_against_an_independent_expansion() {
    let mut rng = Lcg(20261130);
    for _ in 0..200 {
        let mut coeffs: BTreeMap<(i32, i32), Rational> = BTreeMap::new();
        for _ in 0..rng.range(1, 9) {
            let rk = (rng.range(0, 4) as i32, rng.range(-2, 4) as i32);
            coeffs.insert(rk, Rational::new(rng.range(-40, 40), rng.range(1, 12)));
        }
        let pairs: Vec<_> = coeffs.iter().map(|(k, v)| (*k, v.clone())).collect();
        let l = lau(&pairs, true, &[]);
        // independent: F(eps, eps) = sum c eps^(r - k): the coefficient of eps^m
        let diag = |m: i32| -> Rational {
            coeffs
                .iter()
                .filter(|((r, k), _)| r - k == m)
                .fold(Rational::from(0), |acc, (_, c)| &acc + c)
        };
        for j in 1..7 {
            let want = img(&diag(-j));
            assert_eq!(
                value(&Readout::pole(j).unwrap(), &l),
                want,
                "{coeffs:?} {j}"
            );
            assert_eq!(value(&Readout::at_eta_eps(-j), &l), want);
        }
        for n in 0..5 {
            assert_eq!(value(&Readout::at_eta_eps(n), &l), img(&diag(n)));
        }
        for (rk, c) in &coeffs {
            assert_eq!(value(&Readout::kf(rk.0, rk.1).unwrap(), &l), img(c));
        }
    }
}

#[test]
fn synthetic_readouts_and_the_negative_control() {
    let c = [
        ((0, 1), 3),
        ((1, 2), 5),
        ((0, 2), 7),
        ((1, 1), 11),
        ((2, 2), 13),
        ((0, 0), 17),
        ((2, 1), 19),
    ];
    let pairs: Vec<_> = c.iter().map(|(k, v)| (*k, Rational::from(*v))).collect();
    let l = lau(&pairs, true, &[]);
    let fi = |n: i64| f().int(n);
    assert_eq!(value(&Readout::pole(1).unwrap(), &l), fi(3 + 5));
    assert_eq!(value(&Readout::pole(2).unwrap(), &l), fi(7));
    assert_eq!(value(&Readout::finite(), &l), fi(11 + 13));
    assert_eq!(value(&Readout::at_eta_eps(0), &l), fi(17 + 11 + 13));
    assert_eq!(value(&Readout::at_eta_eps(1), &l), fi(19));
    assert_eq!(value(&Readout::kf(1, 2).unwrap(), &l), fi(5));
    // negative control: a finite read-off that keeps only c[1, 1] misses c[2, 2] != 0
    assert_ne!(
        value(&Readout::kf(1, 1).unwrap(), &l),
        value(&Readout::finite(), &l)
    );
    // at_eta_eps(n >= 0) needs complete finite parts; n < 0 is a pole and does not
    let inexact = lau(&pairs, false, &[]);
    assert!(matches!(
        Readout::at_eta_eps(0).value(&inexact, &tagged0(2)),
        Err(ReadoutError::Bookkeeping(_))
    ));
    assert_eq!(
        value(&Readout::at_eta_eps(-1), &inexact),
        value(&Readout::pole(1).unwrap(), &inexact)
    );
    // a key k <= 0: on ultraviolet data its absence is not a zero; a key k >= 1 is
    for (r, k) in [(0, 0), (1, 0), (2, -1)] {
        assert!(matches!(
            Readout::kf(r, k).unwrap().value(&inexact, &tagged0(2)),
            Err(ReadoutError::Bookkeeping(_))
        ));
        let want = c
            .iter()
            .find(|(rk, _)| *rk == (r, k))
            .map_or(0, |(_, v)| *v);
        assert_eq!(value(&Readout::kf(r, k).unwrap(), &l), fi(want));
    }
    assert_eq!(value(&Readout::kf(2, 1).unwrap(), &inexact), fi(19));
    // the named quantities
    assert_eq!(Readout::named("pole").unwrap().kind, POLE);
    assert_eq!(Readout::named("breaking").unwrap().kind, BREAKING);
    assert_eq!(POLE, Kind::Pole(1));
    assert_eq!(BREAKING, Kind::Finite);
    assert!(Readout::named("finite").is_err());
    assert!(Readout::pole(0).is_err() && Readout::kf(-1, 1).is_err());
}

#[test]
fn the_class_rule_and_the_transcendental_channel() {
    // `Constants::allowed` is deleted (its order-4 row was wrong); a readout reads under THE class rule, key by key
    for order in [1, 2] {
        assert!(!tagged0(order).admits("zeta3", 0, 1).unwrap());
    }
    assert!(tagged0(3).admits("zeta3", 0, 1).unwrap());
    assert!(!tagged0(3).admits("zeta3", 1, 1).unwrap() && !tagged0(3).admits("zeta3", 0, 2).unwrap());
    assert!(matches!(
        tagged0(4).admits("zeta3", 0, 1),
        Err(ConstantError::NotStated(4))
    ));
    // Each check reads data of its rule's own order (before m2 every check read the same data of two loops)
    let logm = lau_at(
        3,
        &[((1, 1), Rational::from(1))],
        false,
        &[("logM", (1, 1), Rational::from(2))],
    );
    let err = Readout::finite().apply(&logm, &tagged0(3)).unwrap_err();
    assert!(matches!(&err, ReadoutError::NonLocal { monomial, key, .. } if monomial == "logM" && *key == (1, 1)));
    // the monomial sits at a key the pole does not read
    assert_eq!(value(&Readout::pole(1).unwrap(), &logm), 0);
    let z3_at = |loops: u32| {
        lau_at(
            loops,
            &[((0, 1), Rational::from(1))],
            false,
            &[("zeta3", (0, 1), Rational::from(3))],
        )
    };
    let z3 = z3_at(3);
    assert!(matches!(
        Readout::pole(1).unwrap().apply(&z3_at(2), &tagged0(2)),
        Err(ReadoutError::NonLocal { monomial, .. }) if monomial == "zeta3"
    ));
    // order 4: the class rule is not stated; a non-zero constant is refused by name
    assert!(matches!(
        Readout::pole(1).unwrap().apply(&z3_at(4), &tagged0(4)),
        Err(ReadoutError::NotStated(4))
    ));
    // a rule of another order than the data's is refused before its channels are read (m2)
    assert!(matches!(
        Readout::pole(1).unwrap().apply(&z3_at(2), &tagged0(3)),
        Err(ReadoutError::Invalid(e)) if e.contains("DetachedAdmission")
    ));
    let out = Readout::pole(1).unwrap().apply(&z3, &tagged0(3)).unwrap();
    assert_eq!((out[RATIONAL][0], out["zeta3"][0]), (1, 3));
    assert_eq!(
        Readout::pole(1)
            .unwrap()
            .on("zeta3")
            .value(&z3, &tagged0(3))
            .unwrap()[0],
        3
    );
    // sums keep every channel and are exact only if both terms are
    let s = z3.add(&logm).unwrap();
    assert_eq!(
        s.tagged_channels().unwrap().iter().skip(1).map(|(t, _)| (*t).to_owned()).collect::<BTreeSet<_>>(),
        ["logM", "zeta3"]
            .iter()
            .map(|x| (*x).to_owned())
            .collect::<BTreeSet<_>>()
    );
    assert!(!s.exact);
    let e = lau(&[], true, &[]);
    assert!(e.add(&e).unwrap().exact);
    // "1" is the rational channel, never a monomial
    let bad: BTreeMap<String, Channel> = BTreeMap::from([(RATIONAL.to_owned(), Channel::new())]);
    assert!(Laurent::with_transcendental(1, f(), 1, Channel::new(), bad, false).is_err());
}

#[test]
fn pole_operators_and_one_loop_names() {
    let c = [
        ((0, 1), 3),
        ((1, 1), 5),
        ((0, 2), 7),
        ((1, 2), 11),
        ((2, 1), 13),
        ((0, 0), 17),
    ];
    let pairs: Vec<_> = c.iter().map(|(k, v)| (*k, Rational::from(*v))).collect();
    let l = lau(&pairs, true, &[]);
    let fi = |n: i64| f().int(n);
    // K: eta = eps, poles only (r < k)
    let k = l.k();
    assert_eq!(k.keys().copied().collect::<Vec<_>>(), vec![1, 2]);
    assert_eq!((k[&1][0], k[&2][0]), (fi(3 + 11), fi(7)));
    // K_f keeps eta and every k > 0; K_eta sums by k - r over them
    assert_eq!(l.kf().len(), 5);
    let ke = l.ke();
    assert_eq!(
        (ke[&-1][0], ke[&0][0], ke[&1][0], ke[&2][0]),
        (fi(13), fi(5), fi(3 + 11), fi(7))
    );
    // N0, N1 exist at one loop only
    assert!(l.n0().is_err());
    let one = Laurent::new(
        1,
        f(),
        1,
        [((0, 1), vec![4]), ((1, 1), vec![9])].into(),
        false,
    )
    .unwrap();
    assert_eq!((one.n0().unwrap(), one.n1().unwrap()), (vec![4], vec![9]));
    assert_eq!(value(&Readout::pole(1).unwrap(), &one), 4);
    assert_eq!(value(&Readout::finite(), &one), 9);
}

#[test]
fn order_units_and_incompatible_sums() {
    let field = f();
    let i = field.i().unwrap();
    let one = Laurent::new(1, field.clone(), 2, [((0, 1), vec![2, 3])].into(), false).unwrap();
    // one loop at order 3: (-i)^2 = -1
    let three = one.in_order(3, i).unwrap();
    assert_eq!(three.loops, 3);
    assert_eq!(three.coefficient(0, 1).unwrap(), vec![field.neg(2), field.neg(3)]);
    // at order 2: -i
    let two = one.in_order(2, i).unwrap();
    assert_eq!(two.coefficient(0, 1).unwrap()[0], field.mul(field.neg(i), 2));
    assert_eq!(one.in_order(1, i).unwrap(), one);
    assert!(three.in_order(2, i).is_err());
    assert!(matches!(
        one.add(&three),
        Err(ReadoutError::Incompatible(_))
    ));
    assert!(Laurent::new(1, field, 2, [((0, 1), vec![1])].into(), false).is_err());
}
