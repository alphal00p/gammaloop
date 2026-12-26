//! Grassmann bookkeeping, derivatives, derivations, conjugation, vertex
//! functions and the explicit BMHV split of `feynkit_renorm::functional`.
//!
//! The cases are those of the frozen Python oracle's `test_functional.py` and
//! `test_independent_grassmann.py` (signs derived by hand in their docstrings
//! from the report's conventions: left derivative
//! `F[X + dX] = F + int dX dL F/dX`, right derivative `F + int (dR F/dX) dX`,
//! graded left derivations, vertex function = coefficient of
//! `theta_1 ... theta_n`, `d_mu -> -i p_mu` on incoming momenta, hermitian
//! conjugation reverses the order). Where the oracle compares through its
//! symbolic simplifier, the comparison here is canonical (after absorbing
//! metrics and deltas) or by exact fingerprints.

mod engine_support;

use std::collections::BTreeMap;

use engine_support::{slot_labels, store_functional};
use feynkit_renorm::{
    exact::PrimeField,
    fields::Space,
    fingerprint::Fingerprinter,
    functional::{
        Density, Derivation, FieldImage, LocalFunctional, Occurrence, Side, coupling, fresh, heads,
        standard_legs,
    },
    spec::Model,
};
use symbolica::atom::{Atom, AtomCore};

fn sm() -> Model {
    Model::builtin("sm_one_family").expect("the model")
}

fn mono(model: &Model, coefficient: Atom, occs: Vec<Occurrence>) -> Density {
    Density::monomial(model.fields(), coefficient, occs).expect("a monomial")
}

fn occ(field: &str, slots: &[Atom]) -> Occurrence {
    Occurrence::new(field, slots.to_vec())
}

fn one() -> Atom {
    Atom::num(1)
}

fn adjoint(factor: &str, dim: usize) -> Space {
    Space::Adjoint {
        factor: factor.into(),
        dim,
    }
}

#[test]
fn canonical_order_carries_the_grassmann_sign() {
    let m = sm();
    let (q, qb, h) = (
        slot_labels(&m, "Q"),
        slot_labels(&m, "Qbar"),
        slot_labels(&m, "H"),
    );
    let a = mono(&m, one(), vec![occ("Qbar", &qb), occ("Q", &q)]);
    let b = mono(&m, one(), vec![occ("Q", &q), occ("Qbar", &qb)]);
    assert_eq!(a, -&b);
    assert!(!a.is_zero());
    let c = mono(&m, one(), vec![occ("H", &h), occ("Q", &q)]);
    assert_eq!(c, mono(&m, one(), vec![occ("Q", &q), occ("H", &h)]));
}

#[test]
fn grassmann_antisymmetry_kills_symmetric_ghost_pairs() {
    let m = sm();
    let h = heads();
    let (a, b, c) = (
        fresh(&adjoint("G", 8)),
        fresh(&adjoint("G", 8)),
        fresh(&adjoint("G", 8)),
    );
    let sym = mono(
        &m,
        h.delta.call((&a, &b)),
        vec![
            occ("gh_G", std::slice::from_ref(&a)),
            occ("gh_G", std::slice::from_ref(&b)),
        ],
    );
    assert!(sym.is_zero());
    let anti = mono(
        &m,
        h.f.call((&c, &a, &b)),
        vec![occ("gh_G", &[a]), occ("gh_G", &[b])],
    );
    assert_eq!(anti.len(), 1);
    assert_eq!(anti.free_labels(), vec![c]);
}

#[test]
fn equal_monomials_with_different_dummies_merge() {
    let m = sm();
    let f = m.fields();
    let h = heads();
    let (x, y) = (slot_labels(&m, "H"), slot_labels(&m, "H"));
    let two = mono(
        &m,
        h.delta.call((&x[0], &y[0])),
        vec![occ("Hdag", &x), occ("H", &y)],
    );
    let three = mono(
        &m,
        h.delta.call((&x[0], &y[0])),
        vec![occ("H", &y), occ("Hdag", &x)],
    );
    assert_eq!((&two + &three).len(), 1);
    assert_eq!(
        two.absorbed(f).unwrap(),
        mono(&m, one(), vec![occ("Hdag", &x), occ("H", &x)])
    );
}

#[test]
fn reordering_antisymmetry_and_the_graded_product() {
    let m = sm();
    let f = m.fields();
    let h = heads();
    let (a, b, c) = (
        fresh(&adjoint("G", 8)),
        fresh(&adjoint("G", 8)),
        fresh(&adjoint("G", 8)),
    );
    let ab = mono(
        &m,
        one(),
        vec![
            occ("gh_G", std::slice::from_ref(&a)),
            occ("gh_G", std::slice::from_ref(&b)),
        ],
    );
    let ba = mono(
        &m,
        one(),
        vec![
            occ("gh_G", std::slice::from_ref(&b)),
            occ("gh_G", std::slice::from_ref(&a)),
        ],
    );
    assert_eq!(ab, -&ba);
    assert!(
        !mono(
            &m,
            h.f.call((&a, &b, &c)),
            vec![occ("gh_G", &[b]), occ("gh_G", &[c])]
        )
        .is_zero()
    );
    let (qb, q) = (slot_labels(&m, "Qbar"), slot_labels(&m, "Q"));
    let ones = h.delta.call((&qb[0], &q[0]))
        * h.delta.call((&qb[1], &q[1]))
        * h.delta.call((&qb[2], &q[2]));
    assert_eq!(
        mono(&m, ones.clone(), vec![occ("Qbar", &qb), occ("Q", &q)]),
        -&mono(&m, ones, vec![occ("Q", &q), occ("Qbar", &qb)])
    );
    // odd X, Y with disjoint labels: X * Y = - Y * X; an even factor commutes
    let x = mono(&m, one(), vec![occ("gh_B", &[])]);
    let y = mono(&m, one(), vec![occ("Ebar", &slot_labels(&m, "Ebar"))]);
    let e = mono(&m, one(), vec![occ("H", &slot_labels(&m, "H"))]);
    let xy = x.product(f, &y).unwrap();
    assert_eq!(xy, -&y.product(f, &x).unwrap());
    assert!(!xy.is_zero());
    assert_eq!(x.product(f, &e).unwrap(), e.product(f, &x).unwrap());
}

#[test]
fn left_and_right_derivatives() {
    // F = int Qbar_s PL_st Q_t: dL F/dQbar = PL Q, dR F/dQbar = -PL Q, dL F/dQ = -Qbar PL, dR F/dQ = +Qbar PL
    let m = sm();
    let f = m.fields();
    let h = heads();
    let (qb, q) = (slot_labels(&m, "Qbar"), slot_labels(&m, "Q"));
    let deltas = h.delta.call((&qb[1], &q[1])) * h.delta.call((&qb[2], &q[2]));
    let functional = LocalFunctional::integrate(mono(
        &m,
        h.pl.call((&qb[0], &q[0])) * &deltas,
        vec![occ("Qbar", &qb), occ("Q", &q)],
    ))
    .unwrap();
    let ext = slot_labels(&m, "Qbar");
    let mq = mono(
        &m,
        h.pl.call((&ext[0], &q[0]))
            * h.delta.call((&ext[1], &q[1]))
            * h.delta.call((&ext[2], &q[2])),
        vec![occ("Q", &q)],
    )
    .absorbed(f)
    .unwrap();
    let left = functional
        .functional_derivative(f, "Qbar", &ext, Side::Left)
        .unwrap();
    let right = functional
        .functional_derivative(f, "Qbar", &ext, Side::Right)
        .unwrap();
    assert_eq!(left, mq);
    assert_eq!(right, -&mq);
    let ext = slot_labels(&m, "Q");
    let qbm = mono(
        &m,
        h.pl.call((&qb[0], &ext[0]))
            * h.delta.call((&qb[1], &ext[1]))
            * h.delta.call((&qb[2], &ext[2])),
        vec![occ("Qbar", &qb)],
    )
    .absorbed(f)
    .unwrap();
    assert_eq!(
        functional
            .functional_derivative(f, "Q", &ext, Side::Left)
            .unwrap(),
        -&qbm
    );
    assert_eq!(
        functional
            .functional_derivative(f, "Q", &ext, Side::Right)
            .unwrap(),
        qbm
    );
    // with a derivative: F = int Qbar gamma^mu d_mu Q: dL F/dQ_t = (d_mu Qbar_s) gamma^mu_st
    let mu = fresh(&Space::Lorentz);
    let k = LocalFunctional::integrate(mono(
        &m,
        h.gamma.call((&mu, &qb[0], &q[0])) * &deltas,
        vec![
            occ("Qbar", &qb),
            occ("Q", &q).with_derivatives(vec![mu.clone()]),
        ],
    ))
    .unwrap();
    let ext = slot_labels(&m, "Q");
    let nu = fresh(&Space::Lorentz);
    let expected = mono(
        &m,
        h.gamma.call((&nu, &qb[0], &ext[0]))
            * h.delta.call((&qb[1], &ext[1]))
            * h.delta.call((&qb[2], &ext[2])),
        vec![occ("Qbar", &qb).with_derivatives(vec![nu])],
    )
    .absorbed(f)
    .unwrap();
    assert_eq!(
        k.functional_derivative(f, "Q", &ext, Side::Left).unwrap(),
        expected
    );
}

#[test]
fn functional_derivatives_and_euler_lagrange() {
    let m = sm();
    let f = m.fields();
    let q = slot_labels(&m, "Q");
    let fq =
        LocalFunctional::integrate(mono(&m, one(), vec![occ("Qbar", &q), occ("Q", &q)])).unwrap();
    let l = slot_labels(&m, "Q");
    assert_eq!(
        fq.functional_derivative(f, "Qbar", &l, Side::Left).unwrap(),
        mono(&m, one(), vec![occ("Q", &l)])
    );
    assert_eq!(
        fq.functional_derivative(f, "Q", &l, Side::Left).unwrap(),
        mono(&m, Atom::num(-1), vec![occ("Qbar", &l)])
    );
    assert_eq!(
        fq.functional_derivative(f, "Q", &l, Side::Right).unwrap(),
        mono(&m, one(), vec![occ("Qbar", &l)])
    );
    assert_eq!(
        fq.functional_derivative(f, "Qbar", &l, Side::Right)
            .unwrap(),
        mono(&m, Atom::num(-1), vec![occ("Q", &l)])
    );
    // Euler-Lagrange: d/dH^dag of int d H^dag . d H = - box H
    let hl = slot_labels(&m, "H");
    let mu = fresh(&Space::Lorentz);
    let fh = LocalFunctional::integrate(mono(
        &m,
        one(),
        vec![
            occ("Hdag", &hl).with_derivatives(vec![mu.clone()]),
            occ("H", &hl).with_derivatives(vec![mu]),
        ],
    ))
    .unwrap();
    let lh = slot_labels(&m, "H");
    let nu = fresh(&Space::Lorentz);
    assert_eq!(
        fh.functional_derivative(f, "Hdag", &lh, Side::Left)
            .unwrap(),
        mono(
            &m,
            Atom::num(-1),
            vec![occ("H", &lh).with_derivatives(vec![nu.clone(), nu])]
        )
    );
    // for an even F and an odd field, dR F = - dL F (the odd source sigma = src_Hdag of S_0)
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let ls = slot_labels(&m, "src_Hdag");
    assert!(f.field("src_Hdag").unwrap().odd && f.field("src_Hdag").unwrap().is_source());
    let right = s0
        .functional_derivative(f, "src_Hdag", &ls, Side::Right)
        .unwrap();
    let left = s0
        .functional_derivative(f, "src_Hdag", &ls, Side::Left)
        .unwrap();
    assert!(!left.is_zero());
    assert_eq!(right, -&left);
}

#[test]
fn graded_derivation_is_a_left_derivation() {
    let m = sm();
    let f = m.fields();
    let h = heads();
    let gs = Atom::var(coupling(&m, "G").unwrap());
    let fund = |name: &str| f.field(name).unwrap().slots[1].space.clone();
    let qlab = slot_labels(&m, "Q");
    let (a, j) = (fresh(&adjoint("G", 8)), fresh(&fund("Q")));
    let img_q = mono(
        &m,
        Atom::i() * &gs * h.t.call((&a, &qlab[1], &j)),
        vec![
            occ("gh_G", std::slice::from_ref(&a)),
            occ("Q", &[qlab[0].clone(), j, qlab[2].clone()]),
        ],
    );
    let qblab = slot_labels(&m, "Qbar");
    let (b, k) = (fresh(&adjoint("G", 8)), fresh(&fund("Q")));
    let img_qb = mono(
        &m,
        Atom::i() * &gs * h.t.call((&b, &k, &qblab[1])),
        vec![
            occ("Qbar", &[qblab[0].clone(), k, qblab[2].clone()]),
            occ("gh_G", &[b]),
        ],
    );
    let s = Derivation {
        parity: true,
        images: BTreeMap::from([
            (
                "Q".to_owned(),
                FieldImage {
                    labels: qlab.clone(),
                    density: img_q.clone(),
                },
            ),
            (
                "Qbar".to_owned(),
                FieldImage {
                    labels: qblab,
                    density: img_qb,
                },
            ),
        ]),
    };
    let l = slot_labels(&m, "Q");
    let x = mono(&m, one(), vec![occ("Qbar", &l)]);
    let y = mono(&m, one(), vec![occ("Q", &l)]);
    // s(X Y) = (s X) Y + (-1)^{|X|} X (s Y) with |X| = 1 (on the invariant Qbar Q both sides vanish)
    let lhs = s.apply(f, &x.product(f, &y).unwrap()).unwrap();
    let rhs = &s.apply(f, &x).unwrap().product(f, &y).unwrap()
        - &x.product(f, &s.apply(f, &y).unwrap()).unwrap();
    assert_eq!(lhs, rhs);
    // with independent labels the product is not invariant
    let x2 = mono(&m, one(), vec![occ("Qbar", &slot_labels(&m, "Qbar"))]);
    let lhs = s.apply(f, &x2.product(f, &y).unwrap()).unwrap();
    let rhs = &s.apply(f, &x2).unwrap().product(f, &y).unwrap()
        - &x2.product(f, &s.apply(f, &y).unwrap()).unwrap();
    assert_eq!(lhs, rhs);
    assert!(!lhs.is_zero());
    // the wrong sign (a right derivation) differs
    let wrong = &s.apply(f, &x2).unwrap().product(f, &y).unwrap()
        + &x2.product(f, &s.apply(f, &y).unwrap()).unwrap();
    assert_ne!(lhs, wrong);
    // s commutes with partial derivatives
    let mu = fresh(&Space::Lorentz);
    let dy = mono(
        &m,
        one(),
        vec![occ("Q", &l).with_derivatives(vec![mu.clone()])],
    );
    assert_eq!(
        s.apply(f, &dy).unwrap(),
        s.apply(f, &y).unwrap().total_derivative(f, &mu).unwrap()
    );
    // an image of the wrong parity is refused
    let even = Derivation {
        parity: false,
        images: BTreeMap::from([(
            "Q".to_owned(),
            FieldImage {
                labels: qlab,
                density: img_q,
            },
        )]),
    };
    assert!(even.apply(f, &y).is_err());
    // an even field and an odd derivation: no sign (X = H)
    let hx = mono(&m, one(), vec![occ("H", &slot_labels(&m, "H"))]);
    let lhs = s.apply(f, &hx.product(f, &y).unwrap()).unwrap();
    let rhs = &s.apply(f, &hx).unwrap().product(f, &y).unwrap()
        + &hx.product(f, &s.apply(f, &y).unwrap()).unwrap();
    assert_eq!(lhs, rhs);
}

#[test]
fn integration_by_parts_and_total_derivatives() {
    let m = sm();
    let f = m.fields();
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 4).unwrap();
    let mu = fresh(&Space::Lorentz);
    let a = fresh(&adjoint("G", 8));
    let rho_omega = mono(
        &m,
        one(),
        vec![
            occ("src_G", &[mu.clone(), a.clone()]),
            occ("gh_G", std::slice::from_ref(&a)),
        ],
    );
    assert!(
        fp.vanishes(
            &LocalFunctional::integrate(rho_omega.total_derivative(f, &mu).unwrap()).unwrap(),
            2,
            0
        )
        .unwrap()
    );
    let nonzero = LocalFunctional::integrate(mono(
        &m,
        one(),
        vec![
            occ("src_G", &[mu.clone(), a.clone()]),
            occ("gh_G", &[a]).with_derivatives(vec![mu]),
        ],
    ))
    .unwrap();
    assert!(!fp.vanishes(&nonzero, 2, 0).unwrap());
    let hl = slot_labels(&m, "H");
    let nu = fresh(&Space::Lorentz);
    let kin = LocalFunctional::integrate(mono(
        &m,
        one(),
        vec![
            occ("Hdag", &hl).with_derivatives(vec![nu.clone()]),
            occ("H", &hl).with_derivatives(vec![nu]),
        ],
    ))
    .unwrap();
    let moved = kin.integrate_by_parts(f, "Hdag").unwrap();
    assert!(moved.density().monomials().unwrap().iter().all(|mo| {
        mo.occurrences
            .iter()
            .all(|o| o.field != "Hdag" || o.derivatives.is_empty())
    }));
    assert_ne!(moved, kin);
    assert!(fp.equal(&kin, &moved, 2).unwrap());
}

#[test]
fn conjugation_is_an_involution_and_detects_antihermitian_terms() {
    let m = sm();
    let f = m.fields();
    let h = heads();
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 4).unwrap();
    let q = slot_labels(&m, "Q");
    let mu = fresh(&Space::Lorentz);
    let t = fresh(&Space::Spinor);
    let mut tq = q.clone();
    tq[0] = t.clone();
    let kin = LocalFunctional::integrate(mono(
        &m,
        Atom::i() * h.gamma.call((&mu, &q[0], &t)),
        vec![occ("Qbar", &q), occ("Q", &tq).with_derivatives(vec![mu])],
    ))
    .unwrap();
    let conj = kin.density().conjugate(f).unwrap();
    assert_eq!(&conj.conjugate(f).unwrap(), kin.density());
    // hermitian up to integration by parts
    assert!(
        fp.equal(&kin, &LocalFunctional::integrate(conj).unwrap(), 2)
            .unwrap()
    );
    let anti = kin.density().scale(f, &Atom::i()).unwrap();
    let difference = LocalFunctional::integrate(&anti - &anti.conjugate(f).unwrap()).unwrap();
    assert!(!fp.vanishes(&difference, 2, 0).unwrap());
}

#[test]
fn conjugation_signs_of_the_report() {
    // (Qbar gamma5 Q)^dag = - itself; (i Qbar gamma5 Q)^dag = itself; (Qbar gammabar^mu Q B_mu)^dag = itself;
    // (zeta_a f^{abc} omega^b omega^c)^dag = itself (zeta^dag = -zeta, reversal of omega omega);
    // (omegabar^a b^a)^dag = - itself (omegabar^dag = -omegabar)
    let m = sm();
    let f = m.fields();
    let h = heads();
    let (qb, q) = (slot_labels(&m, "Qbar"), slot_labels(&m, "Q"));
    let d = h.delta.call((&qb[1], &q[1])) * h.delta.call((&qb[2], &q[2]));
    let g5 = mono(
        &m,
        h.gamma5.call((&qb[0], &q[0])) * &d,
        vec![occ("Qbar", &qb), occ("Q", &q)],
    );
    assert_eq!(g5.conjugate(f).unwrap(), -&g5);
    let ig5 = g5.scale(f, &Atom::i()).unwrap();
    assert_eq!(ig5.conjugate(f).unwrap(), ig5);
    let mu = fresh(&Space::Lorentz);
    let cur = mono(
        &m,
        h.gammabar.call((&mu, &qb[0], &q[0])) * &d,
        vec![occ("Qbar", &qb), occ("Q", &q), occ("B", &[mu])],
    );
    assert_eq!(cur.conjugate(f).unwrap(), cur);
    let (a, b, c) = (
        fresh(&adjoint("G", 8)),
        fresh(&adjoint("G", 8)),
        fresh(&adjoint("G", 8)),
    );
    let z = mono(
        &m,
        h.f.call((&a, &b, &c)),
        vec![occ("src_gh_G", &[a]), occ("gh_G", &[b]), occ("gh_G", &[c])],
    );
    assert_eq!(z.conjugate(f).unwrap(), z);
    let ab = fresh(&adjoint("G", 8));
    let ob = mono(
        &m,
        one(),
        vec![occ("agh_G", std::slice::from_ref(&ab)), occ("b_G", &[ab])],
    );
    assert_eq!(ob.conjugate(f).unwrap(), -&ob);
}

/// `i V` of a functional on the standard legs of a class and an expected
/// expression in the leg labels, compared by exact fingerprints.
fn same_rule(
    m: &Model,
    y: &LocalFunctional,
    names: &[&str],
    expected: impl Fn(&[Vec<Atom>]) -> Atom,
) {
    let fp = Fingerprinter::new(m, PrimeField::standard(), 4).unwrap();
    let legs = standard_legs(m.fields(), names).unwrap();
    let labels: Vec<Vec<Atom>> = legs.iter().map(|l| l.labels.clone()).collect();
    let rule = Atom::i() * y.vertex_function(m.fields(), &legs, true).unwrap();
    let samples = fp.samples(names, 3, 0).unwrap();
    let got = fp.evaluate(&rule, &samples).unwrap();
    let want = fp.evaluate(&expected(&labels), &samples).unwrap();
    assert_eq!(got, want, "{names:?}");
    assert!(
        got.iter().any(|&x| x != 0),
        "{names:?}: a vanishing rule tests nothing"
    );
}

#[test]
fn source_vertex_signs() {
    // report eq:V-src-gauge and eq:V-src-matter: Feynman rules of the terms of eq:Lext
    let m = sm();
    let h = heads();
    let gs = Atom::var(coupling(&m, "G").unwrap());
    let g = Atom::var(coupling(&m, "W").unwrap());
    let (a, b, c) = (
        fresh(&adjoint("G", 8)),
        fresh(&adjoint("G", 8)),
        fresh(&adjoint("G", 8)),
    );
    // -1/2 zeta_a fg^{abc} omega^b omega^c -> -i fg^{abc}
    let y = LocalFunctional::integrate(mono(
        &m,
        -&gs * h.f.call((&a, &b, &c)) / Atom::num(2),
        vec![
            occ("src_gh_G", std::slice::from_ref(&a)),
            occ("gh_G", std::slice::from_ref(&b)),
            occ("gh_G", std::slice::from_ref(&c)),
        ],
    ))
    .unwrap();
    same_rule(&m, &y, &["src_gh_G", "gh_G", "gh_G"], |l| {
        -Atom::i() * &gs * h.f.call((&l[0][0], &l[1][0], &l[2][0]))
    });
    // rho^mu_a d_mu omega^a: on legs (rho(p1), omega) the rule is -delta p1; on legs (omega(p1), rho) too
    let mu = fresh(&Space::Lorentz);
    let y = LocalFunctional::integrate(mono(
        &m,
        one(),
        vec![
            occ("src_G", &[mu.clone(), a.clone()]),
            occ("gh_G", std::slice::from_ref(&a)).with_derivatives(vec![mu.clone()]),
        ],
    ))
    .unwrap();
    same_rule(&m, &y, &["src_G", "gh_G"], |l| {
        -h.delta.call((&l[0][1], &l[1][0])) * h.p.call((1, &l[0][0]))
    });
    same_rule(&m, &y, &["gh_G", "src_G"], |l| {
        -h.delta.call((&l[1][1], &l[0][0])) * h.p.call((1, &l[1][0]))
    });
    // src_G^{a,mu} g_s f^{abc} G^b_mu gh_G^c -> i g_s f^{abc} g_mu^nu
    let nu = fresh(&Space::Lorentz);
    let y = LocalFunctional::integrate(mono(
        &m,
        &gs * h.f.call((&a, &b, &c)) * h.g.call((&mu, &nu)),
        vec![
            occ("src_G", &[mu.clone(), a.clone()]),
            occ("G", &[nu, b.clone()]),
            occ("gh_G", std::slice::from_ref(&c)),
        ],
    ))
    .unwrap();
    same_rule(&m, &y, &["src_G", "G", "gh_G"], |l| {
        Atom::i() * &gs * h.f.call((&l[0][1], &l[1][1], &l[2][0])) * h.g.call((&l[0][0], &l[1][0]))
    });
    // i src_Q gh_G^a g_s T^a P_L Q -> -g_s T^a P_L; exchanging the two odd legs flips the sign
    let (s, t) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let qs = &m.fields().field("Q").unwrap().slots;
    let (i, j, w) = (
        fresh(&qs[1].space),
        fresh(&qs[1].space),
        fresh(&qs[2].space),
    );
    let y = LocalFunctional::integrate(mono(
        &m,
        Atom::i() * &gs * h.t.call((&a, &i, &j)) * h.pl.call((&s, &t)),
        vec![
            occ("src_Q", &[s.clone(), i.clone(), w.clone()]),
            occ("gh_G", std::slice::from_ref(&a)),
            occ("Q", &[t.clone(), j.clone(), w.clone()]),
        ],
    ))
    .unwrap();
    let rule = |l: &[Vec<Atom>], rq: usize, gh: usize, qq: usize| {
        -&gs * h.t.call((&l[gh][0], &l[rq][1], &l[qq][1]))
            * h.pl.call((&l[rq][0], &l[qq][0]))
            * h.delta.call((&l[rq][2], &l[qq][2]))
    };
    same_rule(&m, &y, &["src_Q", "gh_G", "Q"], |l| rule(l, 0, 1, 2));
    // src_Q is even: moving it past the ghost changes nothing
    same_rule(&m, &y, &["gh_G", "src_Q", "Q"], |l| rule(l, 1, 0, 2));
    // exchanging the two odd legs flips the sign
    same_rule(&m, &y, &["Q", "gh_G", "src_Q"], |l| -rule(l, 2, 1, 0));
    // i gh_G^a Qbar P_R g_s T^a src_Qbar -> -P_R g_s T^a
    let y = LocalFunctional::integrate(mono(
        &m,
        Atom::i() * &gs * h.pr.call((&s, &t)) * h.t.call((&a, &i, &j)),
        vec![
            occ("gh_G", std::slice::from_ref(&a)),
            occ("Qbar", &[s, i, w.clone()]),
            occ("src_Qbar", &[t, j, w]),
        ],
    ))
    .unwrap();
    same_rule(&m, &y, &["gh_G", "Qbar", "src_Qbar"], |l| {
        -h.pr.call((&l[1][0], &l[2][0]))
            * &gs
            * h.t.call((&l[0][0], &l[1][1], &l[2][1]))
            * h.delta.call((&l[1][2], &l[2][2]))
    });
    // i src_H gh_W^a g T^a H -> -g T^a; -i gh_W^a H^dag g T^a src_Hdag -> +g T^a
    let aw = fresh(&adjoint("W", 3));
    let hs = &m.fields().field("H").unwrap().slots[0].space;
    let (x, z) = (fresh(hs), fresh(hs));
    let y = LocalFunctional::integrate(mono(
        &m,
        Atom::i() * &g * h.t.call((&aw, &x, &z)),
        vec![
            occ("src_H", std::slice::from_ref(&x)),
            occ("gh_W", std::slice::from_ref(&aw)),
            occ("H", std::slice::from_ref(&z)),
        ],
    ))
    .unwrap();
    same_rule(&m, &y, &["src_H", "gh_W", "H"], |l| {
        -&g * h.t.call((&l[1][0], &l[0][0], &l[2][0]))
    });
    let y = LocalFunctional::integrate(mono(
        &m,
        -Atom::i() * &g * h.t.call((&aw, &x, &z)),
        vec![occ("gh_W", &[aw]), occ("Hdag", &[x]), occ("src_Hdag", &[z])],
    ))
    .unwrap();
    same_rule(&m, &y, &["gh_W", "Hdag", "src_Hdag"], |l| {
        &g * h.t.call((&l[0][0], &l[1][0], &l[2][0]))
    });
}

#[test]
fn vertex_function_leg_exchange() {
    // exchanging two odd legs flips V; moving an even leg does not
    let m = sm();
    let f = m.fields();
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 6).unwrap();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let legs = standard_legs(f, &["Qbar", "Q", "G"]).unwrap();
    let samples = fp.samples(&["Qbar", "Q", "G"], 2, 0).unwrap();
    let value = |order: &[usize]| {
        let ls: Vec<_> = order.iter().map(|&k| legs[k].clone()).collect();
        fp.evaluate(&s0.vertex_function(f, &ls, false).unwrap(), &samples)
            .unwrap()
    };
    let v = value(&[0, 1, 2]);
    let neg: Vec<u64> = v.iter().map(|&x| fp.field().neg(x)).collect();
    assert!(v.iter().any(|&x| x != 0));
    assert_eq!(value(&[1, 0, 2]), neg);
    assert_eq!(value(&[0, 2, 1]), v); // the odd order is kept
    assert_eq!(value(&[2, 1, 0]), neg);
    // the symbolic vertex function and the compiled monomials agree
    assert_eq!(fp.functional(&s0, &samples).unwrap(), v);
    let legs = standard_legs(f, &["Hdag", "H", "B"]).unwrap();
    let samples = fp.samples(&["Hdag", "H", "B"], 2, 0).unwrap();
    let v = fp
        .evaluate(&s0.vertex_function(f, &legs, false).unwrap(), &samples)
        .unwrap();
    let reversed: Vec<_> = legs.iter().rev().cloned().collect();
    let w = fp
        .evaluate(&s0.vertex_function(f, &reversed, false).unwrap(), &samples)
        .unwrap();
    assert_eq!(v, w);
    assert!(v.iter().any(|&x| x != 0));
    // with momentum conservation the value is the same on conserved momenta
    let c = fp
        .evaluate(&s0.vertex_function(f, &legs, true).unwrap(), &samples)
        .unwrap();
    assert_eq!(c, v);
}

#[test]
fn a_stored_full_metric_stays_full_and_the_split_is_explicit() {
    // the stored FORM is kept: a full metric is not barred plus hatted
    let m = sm();
    let f = m.fields();
    let h = heads();
    let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let full = mono(
        &m,
        h.g.call((&mu, &nu)),
        vec![
            occ("B", std::slice::from_ref(&mu)),
            occ("B", std::slice::from_ref(&nu)),
        ],
    );
    let barred = mono(
        &m,
        h.gbar.call((&mu, &nu)),
        vec![
            occ("B", std::slice::from_ref(&mu)),
            occ("B", std::slice::from_ref(&nu)),
        ],
    );
    let hatted = mono(
        &m,
        h.ghat.call((&mu, &nu)),
        vec![
            occ("B", std::slice::from_ref(&mu)),
            occ("B", std::slice::from_ref(&nu)),
        ],
    );
    let text = full.expression().to_canonical_string();
    assert!(text.contains("::g(") && !text.contains("::gbar(") && !text.contains("::ghat("));
    // "full minus barred" stays full minus barred: not the hatted form, although it has the hatted value
    let full_minus_barred = &full - &barred;
    assert_ne!(full_minus_barred, hatted);
    assert_eq!(full_minus_barred.len(), 2);
    for d in [4, 6, 8, 10] {
        let fp = Fingerprinter::new(&m, PrimeField::standard(), d).unwrap();
        let a = LocalFunctional::integrate(full_minus_barred.clone()).unwrap();
        let b = LocalFunctional::integrate(hatted.clone()).unwrap();
        assert!(fp.equal(&a, &b, 2).unwrap(), "D = {d}");
    }
    // the explicit split writes the full metric as barred plus hatted, and only it does
    let split = full.split_lorentz(f).unwrap();
    let text = split.expression().to_canonical_string();
    assert!(!text.contains("::g(") && text.contains("::gbar(") && text.contains("::ghat("));
    assert_eq!(
        full_minus_barred.split_lorentz(f).unwrap(),
        hatted.split_lorentz(f).unwrap()
    );
    // the frozen breaking functional Delta1 = s S_0 is STORED as "full minus barred" (full and barred gammas,
    // no hatted one): it is kept in that form; only the explicit split writes it with hatted gammas
    let delta1 = store_functional("sm_one_family_store", &m, "Delta1", 0);
    let text = delta1.density().expression().to_canonical_string();
    assert!(
        text.contains("::gamma(") && text.contains("::gammabar(") && !text.contains("::gammahat(")
    );
    let split = delta1.density().split_lorentz(f).unwrap();
    let text = split.expression().to_canonical_string();
    assert!(text.contains("::gammahat(") && !text.contains("::gamma("));
    // P Delta1 = 0 as a functional (up to integration by parts), and Delta1 = E Delta1 is not zero in D = 6
    let physical = LocalFunctional::integrate(delta1.density().physical(f).unwrap()).unwrap();
    let evanescent = LocalFunctional::integrate(delta1.density().evanescent(f).unwrap()).unwrap();
    for d in [4, 6] {
        let fp = Fingerprinter::new(&m, PrimeField::standard(), d).unwrap();
        assert!(
            fp.vanishes(&physical, 2, 0).unwrap(),
            "P Delta1 = 0 in D = {d}"
        );
        assert!(
            fp.equal(&evanescent, &delta1, 2).unwrap(),
            "E Delta1 = Delta1 in D = {d}"
        );
    }
    let fp6 = Fingerprinter::new(&m, PrimeField::standard(), 6).unwrap();
    assert!(!fp6.vanishes(&evanescent, 2, 0).unwrap());
    // a full gamma in a stored functional stays full
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    assert!(
        s0.density()
            .expression()
            .to_canonical_string()
            .contains("::gamma(")
    );
}

#[test]
fn bmhv_projections() {
    let m = sm();
    let f = m.fields();
    let h = heads();
    let hl = slot_labels(&m, "H");
    let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    // the closed hatted trace is d - 4: physical before d -> 4, zero in the four-dimensional limit
    let trace = mono(
        &m,
        h.ghat.call((&mu, &nu)) * h.g.call((&mu, &nu)),
        vec![occ("Hdag", &hl), occ("H", &hl)],
    );
    let expected = mono(
        &m,
        Atom::var(h.d) - Atom::num(4),
        vec![occ("Hdag", &hl), occ("H", &hl)],
    );
    assert_eq!(trace.physical(f).unwrap(), expected);
    assert!(trace.evanescent(f).unwrap().is_zero());
    assert!(trace.four_dimensional_limit(f).unwrap().is_zero());
    // report eq:evanescent: the evanescent part of the scalar kinetic term
    let kin = mono(
        &m,
        one(),
        vec![
            occ("Hdag", &hl).with_derivatives(vec![mu.clone()]),
            occ("H", &hl).with_derivatives(vec![mu.clone()]),
        ],
    );
    let (a, b) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let e_h = mono(
        &m,
        h.ghat.call((&a, &b)),
        vec![
            occ("Hdag", &hl).with_derivatives(vec![a.clone()]),
            occ("H", &hl).with_derivatives(vec![b]),
        ],
    );
    assert_eq!(kin.evanescent(f).unwrap(), e_h.split_lorentz(f).unwrap());
    assert_eq!(
        &kin.physical(f).unwrap() + &kin.evanescent(f).unwrap(),
        kin.split_lorentz(f).unwrap()
    );
    assert_eq!(
        kin.four_dimensional_limit(f).unwrap(),
        kin.physical(f).unwrap()
    );
    // index spaces are never promoted: gbar.ghat = 0, gammabar.ghat = 0, gammahat.gbar = 0, eps.ghat = 0
    let (r, s) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let (sp1, sp2) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let lb = slot_labels(&m, "Lbar");
    let ll = [sp2.clone(), lb[1].clone()];
    let lbar = [sp1.clone(), lb[1].clone()];
    let zero_terms = [
        h.gbar.call((&mu, &nu)) * h.ghat.call((&nu, &r)),
        h.gammabar.call((&mu, &sp1, &sp2)) * h.ghat.call((&mu, &r)),
        h.gammahat.call((&mu, &sp1, &sp2)) * h.gbar.call((&mu, &r)),
        h.eps.call((&mu, &nu, &s, &a)) * h.ghat.call((&a, &r)) * h.gbar.call((&mu, &nu)),
    ];
    for c in zero_terms {
        let d = mono(
            &m,
            c.clone(),
            vec![
                occ("Lbar", &lbar),
                occ("L", &ll),
                occ("B", std::slice::from_ref(&r)),
            ],
        );
        assert!(d.split_lorentz(f).unwrap().is_zero(), "{c}");
    }
    // the evanescent part of the fermion kinetic term vanishes in D = 4, not in D = 6
    let mut lq = lb.clone();
    lq[0] = sp2.clone();
    let fermion = mono(
        &m,
        Atom::i() * h.gamma.call((&mu, &sp1, &sp2)),
        vec![
            occ("Lbar", &lbar),
            occ("L", &lq).with_derivatives(vec![mu.clone()]),
        ],
    );
    let ev = LocalFunctional::integrate(fermion.evanescent(f).unwrap()).unwrap();
    let ph = LocalFunctional::integrate(fermion.physical(f).unwrap()).unwrap();
    let fp4 = Fingerprinter::new(&m, PrimeField::standard(), 4).unwrap();
    let fp6 = Fingerprinter::new(&m, PrimeField::standard(), 6).unwrap();
    assert!(fp4.vanishes(&ev, 2, 0).unwrap() && !fp6.vanishes(&ev, 2, 0).unwrap());
    let whole = LocalFunctional::integrate(fermion).unwrap();
    let sum = LocalFunctional::integrate(ev.density() + ph.density()).unwrap();
    assert!(fp6.equal(&sum, &whole, 2).unwrap());
}
