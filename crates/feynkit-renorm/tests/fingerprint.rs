//! The exact plane-wave evaluator: conventions pinned by values computed
//! independently of any export (explicit matrices, hand computations), the 44
//! values of the stand-alone numpy engines (`golden/st_engine_golden.json`:
//! the stand-alone engine in four dimensions and the pole-consistency engine
//! in `D = 6`, at unit couplings), the dimension dependence in `D = 4, 6, 8, 10`,
//! and exact reconstruction from fingerprint matrices.
//!
//! The functionals of the numpy engines are the frozen store's `S_0` and
//! `Delta_1` (on the golden classes, which have no antighost or auxiliary leg,
//! the store's `S_0` is the classical action plus the ghost and source terms of
//! `st/model.py::dens_S0`) and basis monomials of `st/bases.py` written here term
//! by term in the same order of the Grassmann factors.

mod engine_support;

use std::collections::BTreeMap;

use engine_support::{json, slot_labels, store_functional};
use feynkit_renorm::{
    exact::{FieldArray, FieldMatrix, PrimeField, PrimeSequence},
    fields::Space,
    fingerprint::{
        DEFAULT_DIMENSIONS, FingerprintError, Fingerprinter, ISign, MatrixRequest, Metric,
        Representation, SamplesPerClass, Value, is_zero,
    },
    functional::{Density, LocalFunctional, Occurrence, coupling, fresh, heads, standard_legs},
    spec::Model,
};
use serde_json::Value as Json;
use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
};

fn sm() -> Model {
    Model::builtin("sm_one_family").expect("the model")
}

fn mono(m: &Model, coefficient: Atom, occs: Vec<Occurrence>) -> Density {
    Density::monomial(m.fields(), coefficient, occs).expect("a monomial")
}

fn occ(field: &str, slots: &[Atom]) -> Occurrence {
    Occurrence::new(field, slots.to_vec())
}

fn integrate(d: Density) -> LocalFunctional {
    LocalFunctional::integrate(d).expect("closed")
}

/// Dense matrix product over the field (for the explicit checks).
fn matmul(f: &PrimeField, a: &[Vec<u64>], b: &[Vec<u64>]) -> Vec<Vec<u64>> {
    (0..a.len())
        .map(|r| {
            (0..b[0].len())
                .map(|c| (0..b.len()).fold(0, |acc, k| f.add(acc, f.mul(a[r][k], b[k][c]))))
                .collect()
        })
        .collect()
}

fn matrix(t: &FieldArray, mu: Option<usize>) -> Vec<Vec<u64>> {
    let s = *t.shape().last().unwrap();
    (0..s)
        .map(|r| {
            (0..s)
                .map(|c| match mu {
                    Some(mu) => t.get(&[mu, r, c]),
                    None => t.get(&[r, c]),
                })
                .collect()
        })
        .collect()
}

// ------------------------------------------------------------------------------- conventions

#[test]
fn explicit_clifford_algebra_in_every_dimension() {
    let f = PrimeField::standard();
    for d in [4, 6, 8, 10] {
        let rep = Representation::new(f.clone(), d).unwrap();
        let s = rep.spinor_dim();
        assert_eq!(s, 4 << ((d - 4) / 2));
        let g: Vec<Vec<Vec<u64>>> = (0..d).map(|mu| matrix(rep.gamma(), Some(mu))).collect();
        let g5 = matrix(rep.gamma5(), None);
        let one: Vec<Vec<u64>> = (0..s)
            .map(|r| (0..s).map(|c| u64::from(r == c)).collect())
            .collect();
        for mu in 0..d {
            for nu in 0..d {
                let ab = matmul(&f, &g[mu], &g[nu]);
                let ba = matmul(&f, &g[nu], &g[mu]);
                // {gamma^mu, gamma^nu} = 2 g^{mu nu}, metric diag(+, -, ..., -)
                let want = if mu != nu {
                    0
                } else if mu == 0 {
                    2
                } else {
                    f.int(-2)
                };
                for r in 0..s {
                    for c in 0..s {
                        assert_eq!(f.add(ab[r][c], ba[r][c]), f.mul(want, one[r][c]), "D = {d}");
                    }
                }
            }
            // {gammabar, gamma5} = 0, [gammahat, gamma5] = 0
            let x = matmul(&f, &g[mu], &g5);
            let y = matmul(&f, &g5, &g[mu]);
            for r in 0..s {
                for c in 0..s {
                    let v = if mu < 4 {
                        f.add(x[r][c], y[r][c])
                    } else {
                        f.sub(x[r][c], y[r][c])
                    };
                    assert_eq!(v, 0, "D = {d}, mu = {mu}");
                }
            }
        }
        // gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3, gamma5^2 = 1
        let prod = matmul(&f, &matmul(&f, &matmul(&f, &g[0], &g[1]), &g[2]), &g[3]);
        for r in 0..s {
            for c in 0..s {
                assert_eq!(g5[r][c], f.mul(rep.i(), prod[r][c]));
            }
        }
        assert_eq!(matmul(&f, &g5, &g5), one);
        let (pl, pr) = rep.projectors();
        for (r, row) in one.iter().enumerate() {
            for (c, unit) in row.iter().enumerate() {
                assert_eq!(f.add(pl.get(&[r, c]), pr.get(&[r, c])), *unit);
            }
        }
        assert_eq!(rep.eps().get(&[0, 1, 2, 3]), 1);
        assert_eq!(rep.eps().get(&[1, 0, 2, 3]), f.int(-1));
        assert_eq!(f.mul(s as u64, rep.trace_norm()), 4, "tr 1 = 4");
        assert_eq!(
            rep.metric_tensor(Metric::Hat).get(&[d - 1, d - 1]),
            if d > 4 { f.int(-1) } else { 0 }
        );
    }
}

#[test]
fn trace_with_gamma5_is_minus_four_i_epsilon() {
    // tr(g^mu g^nu g^rho g^sigma g5) = -4 i eps^{mu nu rho sigma}, eps^{0123} = +1: explicit matrices, and the
    // engine's closed spinor cycle on a functional
    let f = PrimeField::standard();
    for d in [4, 6, 8, 10] {
        let rep = Representation::new(f.clone(), d).unwrap();
        let g: Vec<Vec<Vec<u64>>> = (0..4).map(|mu| matrix(rep.gamma(), Some(mu))).collect();
        let g5 = matrix(rep.gamma5(), None);
        for perm in [[0, 1, 2, 3], [1, 0, 2, 3], [3, 2, 1, 0], [0, 0, 2, 3]] {
            let w = matmul(
                &f,
                &matmul(
                    &f,
                    &matmul(&f, &matmul(&f, &g[perm[0]], &g[perm[1]]), &g[perm[2]]),
                    &g[perm[3]],
                ),
                &g5,
            );
            let trace = (0..rep.spinor_dim()).fold(0, |acc, k| f.add(acc, w[k][k]));
            let eps = rep.eps().get(&perm);
            let want = f.mul(f.mul(f.int(-4), rep.i()), eps);
            assert_eq!(f.mul(trace, rep.trace_norm()), want, "D = {d} {perm:?}");
        }
    }
    // the engine: int tr(gamma^mu gamma^nu gamma^rho gamma^sigma gamma5) B_mu B_nu B_rho d_sigma... on the class
    // (G, G, B): compare with -4 i eps on the same samples
    let m = sm();
    let h = heads();
    let ls: Vec<Atom> = (0..4).map(|_| fresh(&Space::Lorentz)).collect();
    let sp: Vec<Atom> = (0..5).map(|_| fresh(&Space::Spinor)).collect();
    let a = fresh(&Space::Adjoint {
        factor: "G".into(),
        dim: 8,
    });
    let chain = h.gamma.call((&ls[0], &sp[0], &sp[1]))
        * h.gamma.call((&ls[1], &sp[1], &sp[2]))
        * h.gamma.call((&ls[2], &sp[2], &sp[3]))
        * h.gamma.call((&ls[3], &sp[3], &sp[4]))
        * h.gamma5.call((&sp[4], &sp[0]));
    let occs = vec![
        occ("G", &[ls[0].clone(), a.clone()]),
        occ("G", &[ls[1].clone(), a]).with_derivatives(vec![ls[3].clone()]),
        occ("B", &[ls[2].clone()]),
    ];
    let traced = integrate(mono(&m, chain, occs.clone()));
    let epsilon = integrate(mono(
        &m,
        Atom::num(-4) * Atom::i() * h.eps.call((&ls[0], &ls[1], &ls[2], &ls[3])),
        occs,
    ));
    for d in [4, 6, 8, 10] {
        let fp = Fingerprinter::new(&m, f.clone(), d).unwrap();
        let smp = fp.samples(&["G", "G", "B"], 2, 0).unwrap();
        let x = fp.functional(&traced, &smp).unwrap();
        assert_eq!(x, fp.functional(&epsilon, &smp).unwrap(), "D = {d}");
        assert!(x.iter().any(|&v| v != 0));
    }
}

#[test]
fn fourier_convention_is_minus_i_p_on_incoming_momenta() {
    // V(H(p1), Hdag(p2)) of int dmu Hdag dmu H, by hand: (-i p2).(-i p1) delta = -(p1.p2) delta;
    // contracted with polarisations e1 (H), e2 (Hdag) and p2 = -p1: (p1.p1) (e1.e2)
    let m = sm();
    let f = PrimeField::standard();
    let hl = slot_labels(&m, "H");
    let mu = fresh(&Space::Lorentz);
    let kin = integrate(mono(
        &m,
        Atom::num(1),
        vec![
            occ("Hdag", &hl).with_derivatives(vec![mu.clone()]),
            occ("H", &hl).with_derivatives(vec![mu]),
        ],
    ));
    for d in [4, 6, 8, 10] {
        let fp = Fingerprinter::new(&m, f.clone(), d).unwrap();
        let smp = fp.samples(&["H", "Hdag"], 3, 7).unwrap();
        let got = fp.functional(&kin, &smp).unwrap();
        for (j, value) in got.iter().enumerate() {
            let (p1, p2) = (&smp.momenta()[&1], &smp.momenta()[&2]);
            let mut dot = 0;
            for k in 0..d {
                let w = if k == 0 { 1 } else { f.int(-1) };
                dot = f.add(dot, f.mul(w, f.mul(p1.get(&[j, k]), p2.get(&[j, k]))));
            }
            let (e1, e2) = (&smp.polarisations()[0], &smp.polarisations()[1]);
            let ee = (0..2).fold(0, |acc, i| {
                f.add(acc, f.mul(e1.get(&[j, i]), e2.get(&[j, i])))
            });
            // (-i)(-i) p1.p2 = - p1.p2
            assert_eq!(*value, f.mul(f.neg(dot), ee), "D = {d}");
        }
    }
    // one derivative: V(B(p1), gh_B) of int dmu gh_B B^mu... -i p1 on the leg that carries the derivative
    let nu = fresh(&Space::Lorentz);
    let one_der = integrate(mono(
        &m,
        Atom::num(1),
        vec![
            occ("gh_B", &[]).with_derivatives(vec![nu.clone()]),
            occ("B", &[nu]),
        ],
    ));
    let fp = Fingerprinter::new(&m, f.clone(), 4).unwrap();
    let smp = fp.samples(&["gh_B", "B"], 2, 0).unwrap();
    let got = fp.functional(&one_der, &smp).unwrap();
    for (j, value) in got.iter().enumerate() {
        let (p1, e1, e2) = (
            &smp.momenta()[&1],
            &smp.polarisations()[0],
            &smp.polarisations()[1],
        );
        let mut dot = 0;
        for k in 0..4 {
            let w = if k == 0 { 1 } else { f.int(-1) };
            dot = f.add(dot, f.mul(w, f.mul(p1.get(&[j, k]), e2.get(&[j, k]))));
        }
        let want = f.mul(f.mul(f.neg(fp.representation().i()), dot), e1.get(&[j]));
        assert_eq!(*value, want);
    }
}

#[test]
fn samples_are_deterministic_and_conserved() {
    let m = sm();
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 4).unwrap();
    let (a, b) = (
        fp.samples(&["Qbar", "Q", "G"], 5, 0).unwrap(),
        fp.samples(&["Qbar", "Q", "G"], 3, 0).unwrap(),
    );
    assert_eq!(a.polarisations()[0].shape(), &[5, 4, 3, 2]);
    assert_eq!(
        a.polarisations()[2].data()[..3 * 4 * 8],
        b.polarisations()[2].data()[..]
    );
    let f = fp.field();
    for j in 0..5 {
        for mu in 0..4 {
            let total = (1..=3).fold(0, |acc, k| f.add(acc, a.momenta()[&k].get(&[j, mu])));
            assert_eq!(total, 0);
        }
    }
    let c = fp.samples(&["Qbar", "Q", "G"], 5, 1).unwrap();
    assert_ne!(a.polarisations()[1], c.polarisations()[1]);
    let minus = fp.with_i_sign(ISign::Minus).unwrap();
    assert_eq!(
        minus.samples(&["Qbar", "Q", "G"], 3, 0).unwrap().momenta()[&1],
        b.momenta()[&1]
    );
    // the explicit samples refuse momenta that are not conserved
    let pol = FieldArray::zeros(&[1, 2]);
    assert!(
        fp.explicit_samples(
            &["H", "Hdag"],
            &[vec![vec![1; 4], vec![1; 4]]],
            vec![pol.clone(), pol],
            None
        )
        .is_err()
    );
    // flavour: the polarisation of a flavoured leg is a product rest x phi
    let three = Model::builtin("sm").unwrap();
    let fp3 = Fingerprinter::new(&three, PrimeField::standard(), 4).unwrap();
    let s = fp3.samples(&["Ebar", "E", "B"], 2, 0).unwrap();
    let (rest, phi) = s.factor(1, fp3.field()).unwrap();
    for j in 0..2 {
        for sp in 0..4 {
            for fl in 0..3 {
                let want = fp3.field().mul(rest.get(&[j, sp]), phi.get(&[j, fl]));
                assert_eq!(s.polarisations()[1].get(&[j, sp, fl]), want);
            }
        }
    }
}

#[test]
fn evanescent_structures_need_more_dimensions() {
    let m = sm();
    let f = PrimeField::standard();
    let h = heads();
    let fps: BTreeMap<usize, Fingerprinter> = [4, 6, 8, 10]
        .into_iter()
        .map(|d| (d, Fingerprinter::new(&m, f.clone(), d).unwrap()))
        .collect();
    // Delta_1 vanishes in four dimensions only
    let delta1 = store_functional("sm_one_family_store", &m, "Delta1", 0);
    assert!(fps[&4].vanishes(&delta1, 2, 0).unwrap());
    for d in [6, 8, 10] {
        assert!(!fps[&d].vanishes(&delta1, 2, 0).unwrap(), "D = {d}");
    }
    // (1/2) Abar dhat^2 Abar: V(G, G) = -gbar delta sphat(1, 1) (the scalar-product path)
    let (mu, nu, rho, sig) = (
        fresh(&Space::Lorentz),
        fresh(&Space::Lorentz),
        fresh(&Space::Lorentz),
        fresh(&Space::Lorentz),
    );
    let a = fresh(&Space::Adjoint {
        factor: "G".into(),
        dim: 8,
    });
    let ea = integrate(mono(
        &m,
        h.gbar.call((&mu, &nu)) * h.ghat.call((&rho, &sig)) / Atom::num(2),
        vec![
            occ("G", &[mu, a.clone()]),
            occ("G", &[nu, a]).with_derivatives(vec![rho, sig]),
        ],
    ));
    let fp6 = &fps[&6];
    let smp = fp6.samples(&["G", "G"], 3, 0).unwrap();
    let (l1, l2) = (&smp.legs()[0].labels, &smp.legs()[1].labels);
    let expected =
        -h.gbar.call((&l1[0], &l2[0])) * h.delta.call((&l1[1], &l2[1])) * h.sphat.call((1, 1));
    let got = fp6.functional(&ea, &smp).unwrap();
    assert_eq!(got, fp6.evaluate(&expected, &smp).unwrap());
    assert!(got.iter().any(|&x| x != 0));
    assert!(fps[&4].vanishes(&ea, 2, 0).unwrap());
    // three antisymmetrised hatted gammas need three hatted directions: zero in D = 6, not in D = 8, 10
    let ls: Vec<Atom> = (0..3).map(|_| fresh(&Space::Lorentz)).collect();
    let sp: Vec<Atom> = (0..4).map(|_| fresh(&Space::Spinor)).collect();
    let mut anti = Atom::new();
    for (perm, sign) in [
        ([0, 1, 2], 1),
        ([1, 2, 0], 1),
        ([2, 0, 1], 1),
        ([1, 0, 2], -1),
        ([0, 2, 1], -1),
        ([2, 1, 0], -1),
    ] {
        anti += Atom::num(sign)
            * h.gammahat.call((&ls[perm[0]], &sp[0], &sp[1]))
            * h.gammahat.call((&ls[perm[1]], &sp[1], &sp[2]))
            * h.gammahat.call((&ls[perm[2]], &sp[2], &sp[3]));
    }
    let qs = &m.fields().field("Q").unwrap().slots;
    let (ci, wi) = (fresh(&qs[1].space), fresh(&qs[2].space));
    let three = integrate(mono(
        &m,
        anti,
        vec![
            occ("Qbar", &[sp[0].clone(), ci.clone(), wi.clone()]),
            occ("Q", &[sp[3].clone(), ci, wi]),
            occ("B", &[ls[0].clone()]),
            occ("B", &[ls[1].clone()]).with_derivatives(vec![ls[2].clone()]),
        ],
    ));
    assert!(fps[&6].vanishes(&three, 2, 0).unwrap());
    assert!(!fps[&8].vanishes(&three, 2, 0).unwrap());
    assert!(!fps[&10].vanishes(&three, 2, 0).unwrap());
    // a closed hatted metric trace is d - 4, the full one d
    let hl = slot_labels(&m, "H");
    let (x, y) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    for d in [4, 6, 8, 10] {
        let fp = &fps[&d];
        let smp = fp.samples(&["Hdag", "H"], 2, 0).unwrap();
        let unit = integrate(mono(
            &m,
            Atom::num(1),
            vec![occ("Hdag", &hl), occ("H", &hl)],
        ));
        let hat = integrate(mono(
            &m,
            h.ghat.call((&x, &y)) * h.g.call((&x, &y)),
            vec![occ("Hdag", &hl), occ("H", &hl)],
        ));
        let full = integrate(mono(
            &m,
            h.g.call((&x, &x)),
            vec![occ("Hdag", &hl), occ("H", &hl)],
        ));
        let u = fp.functional(&unit, &smp).unwrap();
        let scale = |c: u64| u.iter().map(|&v| f.mul(c, v)).collect::<Vec<_>>();
        assert_eq!(
            fp.functional(&hat, &smp).unwrap(),
            scale(f.int(d as i64 - 4))
        );
        assert_eq!(fp.functional(&full, &smp).unwrap(), scale(d as u64));
        let dsym = integrate(mono(
            &m,
            Atom::var(h.d),
            vec![occ("Hdag", &hl), occ("H", &hl)],
        ));
        assert_eq!(fp.functional(&dsym, &smp).unwrap(), scale(d as u64));
    }
}

#[test]
fn integration_by_parts_and_total_derivatives() {
    let m = sm();
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 4).unwrap();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    assert!(
        fp.equal(&s0.integrate_by_parts(m.fields(), "H").unwrap(), &s0, 2)
            .unwrap()
    );
    let mu = fresh(&Space::Lorentz);
    let labels = slot_labels(&m, "H");
    let dens = mono(
        &m,
        Atom::num(1),
        vec![
            occ("Hdag", &labels),
            occ("H", &labels),
            occ("B", std::slice::from_ref(&mu)),
        ],
    );
    assert!(
        fp.vanishes(
            &integrate(dens.total_derivative(m.fields(), &mu).unwrap()),
            2,
            0
        )
        .unwrap()
    );
    let not_total = mono(
        &m,
        Atom::num(1),
        vec![
            occ("Hdag", &labels),
            occ("H", &labels),
            occ("B", std::slice::from_ref(&mu)).with_derivatives(vec![mu]),
        ],
    );
    assert!(!fp.vanishes(&integrate(not_total), 2, 0).unwrap());
}

#[test]
fn symbolic_vertex_functions_equal_the_compiled_monomials() {
    // the two routes of the engine on S_0 in D = 4 and 6: the symbolic vertex function (with momentum
    // conservation) evaluated as an expression, and the compiled monomials
    let m = sm();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    for d in [4, 6] {
        let fp = Fingerprinter::new(&m, PrimeField::standard(), d).unwrap();
        for class in s0.leg_classes(m.fields()).unwrap() {
            let smp = fp.samples(&class, 2, 3).unwrap();
            let raw = fp.functional(&s0, &smp).unwrap();
            let legs = standard_legs(m.fields(), &class).unwrap();
            let v = s0.vertex_function(m.fields(), &legs, true).unwrap();
            assert_eq!(raw, fp.evaluate(&v, &smp).unwrap(), "D = {d}, {class:?}");
            assert!(raw.iter().any(|&x| x != 0), "{class:?}");
        }
    }
}

// ------------------------------------------------------------------------------- golden values

const UNIT: [&str; 8] = ["g_s", "g", "gp", "y_u", "y_d", "y_e", "lambda", "m2"];

fn unit_fingerprinter(m: &Model, d: usize, sign: ISign) -> Fingerprinter<'_> {
    Fingerprinter::new(m, PrimeField::standard(), d)
        .unwrap()
        .with_values(UNIT.iter().map(|n| (*n, Value::Scalar(Rational::from(1)))))
        .unwrap()
        .with_i_sign(sign)
        .unwrap()
}

/// Some monomials of `st/bases.py` (unit couplings there; the coupling symbols are kept here).
fn basis_monomials(m: &Model) -> BTreeMap<String, LocalFunctional> {
    let f = m.fields();
    let h = heads();
    let g = Atom::var(coupling(m, "W").unwrap());
    let gp = Atom::var(coupling(m, "B").unwrap());
    let gs = Atom::var(coupling(m, "G").unwrap());
    let (mu, nu, rho, sig) = (
        fresh(&Space::Lorentz),
        fresh(&Space::Lorentz),
        fresh(&Space::Lorentz),
        fresh(&Space::Lorentz),
    );
    let adj_w = Space::Adjoint {
        factor: "W".into(),
        dim: 3,
    };
    let (a, b, c) = (fresh(&adj_w), fresh(&adj_w), fresh(&adj_w));
    let big_a = fresh(&Space::Adjoint {
        factor: "G".into(),
        dim: 8,
    });
    let mut out = BTreeMap::new();
    let divg = mono(
        m,
        Atom::num(1),
        vec![occ("G", &[mu.clone(), big_a.clone()]).with_derivatives(vec![mu.clone()])],
    );
    out.insert(
        "L_G".into(),
        integrate(
            divg.product(f, &divg)
                .unwrap()
                .scale(f, &(Atom::num(-1) / Atom::num(2)))
                .unwrap(),
        ),
    );
    out.insert(
        "WBeps".into(),
        integrate(mono(
            m,
            &g * &g * &gp * h.eps.call((&mu, &nu, &rho, &sig)),
            vec![
                occ("W", &[mu.clone(), a.clone()]),
                occ("W", &[rho.clone(), a.clone()]).with_derivatives(vec![nu.clone()]),
                occ("B", std::slice::from_ref(&sig)),
            ],
        )),
    );
    out.insert(
        "WWWBeps".into(),
        integrate(mono(
            m,
            &g * &g * &g * &gp * h.eps.call((&mu, &nu, &rho, &sig)) * h.f.call((&a, &b, &c)),
            vec![
                occ("W", &[mu.clone(), a.clone()]),
                occ("W", &[nu.clone(), b.clone()]),
                occ("W", &[rho.clone(), c.clone()]),
                occ("B", std::slice::from_ref(&sig)),
            ],
        )),
    );
    let fund_w = Space::Fundamental {
        factor: "W".into(),
        dim: 2,
    };
    let (i, j) = (fresh(&fund_w), fresh(&fund_w));
    let t = &g * h.t.call((&a, &i, &j));
    let one = mono(
        m,
        Atom::i() * &t,
        vec![
            occ("Hdag", std::slice::from_ref(&i)).with_derivatives(vec![mu.clone()]),
            occ("W", &[mu.clone(), a.clone()]),
            occ("H", std::slice::from_ref(&j)),
        ],
    );
    let two = mono(
        m,
        Atom::i() * &t,
        vec![
            occ("Hdag", std::slice::from_ref(&i)),
            occ("W", &[mu.clone(), a.clone()]),
            occ("H", std::slice::from_ref(&j)).with_derivatives(vec![mu.clone()]),
        ],
    );
    out.insert("J_W".into(), integrate(&one - &two));
    let (s, tt, u) = (
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
    );
    let fund_g = Space::Fundamental {
        factor: "G".into(),
        dim: 3,
    };
    let (ci, cj) = (fresh(&fund_g), fresh(&fund_g));
    let w = fresh(&fund_w);
    let first = mono(
        m,
        Atom::i() * &gs * h.t.call((&big_a, &ci, &cj)) * h.pl.call((&s, &tt)),
        vec![
            occ("src_Q", &[s.clone(), ci.clone(), w.clone()]),
            occ("gh_G", std::slice::from_ref(&big_a)),
            occ("Q", &[tt.clone(), cj.clone(), w.clone()]),
        ],
    );
    let second = mono(
        m,
        Atom::i() * &gs * h.pr.call((&u, &s)) * h.t.call((&big_a, &ci, &cj)),
        vec![
            occ("gh_G", std::slice::from_ref(&big_a)),
            occ("Qbar", &[u, ci, w.clone()]),
            occ("src_Qbar", &[s, cj, w]),
        ],
    );
    out.insert("R_QG+".into(), integrate(&first + &second));
    out.insert("R_QG-".into(), integrate(&first - &second));
    out
}

/// The conversion of the components of an st polarisation to the slots of a package field.
type Conversion = Box<dyn Fn(&[u64]) -> Vec<u64>>;

/// The package fields an st leg stands for, with the conversion of its polarisation
/// (`[re, im]` integer parts in st's shapes) to the field's slots.
fn st_options(m: &Model, name: &str, d: usize) -> Vec<(String, Conversion)> {
    let ranges = [("G", 0usize, 8usize), ("W", 8, 3), ("B", 11, 1)];
    let gauge = |prefix: &'static str, lorentz: bool| -> Vec<(String, Conversion)> {
        ranges
            .iter()
            .map(|&(r, start, n)| {
                let abelian = n == 1;
                let conv: Conversion = if lorentz {
                    // e[c][mu] lower -> [mu][a] upper (the sign of the metric is applied by the caller's field)
                    Box::new(move |e: &[u64]| {
                        let mut out = Vec::new();
                        for mu in 0..d {
                            for a in 0..n {
                                out.push(e[(start + a) * d + mu]);
                            }
                        }
                        let _ = abelian;
                        out
                    })
                } else {
                    Box::new(move |e: &[u64]| (0..n).map(|a| e[start + a]).collect())
                };
                (format!("{prefix}{r}"), conv)
            })
            .collect()
    };
    match name {
        "A" => gauge("", true),
        "rt" => gauge("src_", true),
        "w" => gauge("gh_", false),
        "z" => gauge("src_gh_", false),
        "H" | "Hd" | "sd" | "s" => {
            let field = match name {
                "H" => "H",
                "Hd" => "Hdag",
                "sd" => "src_H",
                _ => "src_Hdag",
            };
            vec![(field.to_owned(), Box::new(|e: &[u64]| e.to_vec()))]
        }
        _ => {
            let (kind, mult) = name.split_once('_').expect("a fermion leg");
            let field = match kind {
                "Psi" => mult.to_owned(),
                "Psib" => format!("{mult}bar"),
                "Rb" => format!("src_{mult}"),
                "R" => format!("src_{mult}bar"),
                other => panic!("st leg {other}"),
            };
            let reps = m.multiplet_reps(mult).expect("a multiplet");
            let has = |factor: &str| {
                reps.iter().any(|_| true)
                    && m.fields()
                        .field(mult)
                        .unwrap()
                        .slots
                        .iter()
                        .any(|s| s.factor.as_deref() == Some(factor))
            };
            let (nc, nw) = (if has("G") { 3 } else { 1 }, if has("W") { 2 } else { 1 });
            let s = 4 << ((d - 4) / 2);
            // e[component = colour * 2 + isospin][spinor] -> [spinor][colour][isospin]
            vec![(
                field,
                Box::new(move |e: &[u64]| {
                    let mut out = Vec::new();
                    for sp in 0..s {
                        for c in 0..nc {
                            for w in 0..nw {
                                out.push(e[(c * nw + w) * s + sp]);
                            }
                        }
                    }
                    out
                }),
            )]
        }
    }
}

fn complex_values(fp: &Fingerprinter, value: &Json) -> Vec<u64> {
    // [re parts, im parts], nested lists of integers of the same shape
    fn flatten(v: &Json, out: &mut Vec<i64>) {
        match v {
            Json::Array(a) => a.iter().for_each(|x| flatten(x, out)),
            Json::Number(n) => out.push(n.as_i64().expect("an integer")),
            other => panic!("{other}"),
        }
    }
    let (mut re, mut im) = (Vec::new(), Vec::new());
    flatten(&value[0], &mut re);
    flatten(&value[1], &mut im);
    re.iter()
        .zip(&im)
        .map(|(r, i)| {
            fp.representation()
                .complex(&Rational::from(*r), &Rational::from(*i))
                .unwrap()
        })
        .collect()
}

/// The engine's value of a golden case: the sum over the package fields each st leg stands for.
fn st_value(m: &Model, fp: &Fingerprinter, functional: &LocalFunctional, case: &Json) -> u64 {
    let f = fp.field();
    let d = fp.dimension();
    let metric = |mu: usize| if mu == 0 { 1 } else { f.int(-1) };
    let legs: Vec<&str> = case["legs"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap())
        .collect();
    let moms: Vec<Vec<u64>> = case["momenta_lower"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| {
            p.as_array()
                .unwrap()
                .iter()
                .enumerate()
                .map(|(mu, x)| f.mul(f.int(x.as_i64().unwrap()), metric(mu)))
                .collect()
        })
        .collect();
    let pols: Vec<Vec<u64>> = case["polarisations"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| complex_values(fp, p))
        .collect();
    let options: Vec<Vec<(String, Conversion)>> =
        legs.iter().map(|l| st_options(m, l, d)).collect();
    let mut total = 0;
    let mut counter = vec![0usize; legs.len()];
    loop {
        let class: Vec<String> = counter
            .iter()
            .zip(&options)
            .map(|(&c, o)| o[c].0.clone())
            .collect();
        let mut arrays = Vec::new();
        for (k, (&c, o)) in counter.iter().zip(&options).enumerate() {
            let mut data = o[c].1(&pols[k]);
            // gauge legs with a Lorentz slot: lower st components to upper
            let lorentz = matches!(legs[k], "A" | "rt");
            if lorentz {
                let per = data.len() / d;
                for (idx, v) in data.iter_mut().enumerate() {
                    *v = f.mul(*v, metric(idx / per));
                }
            }
            let mut shape = vec![1];
            shape.extend(fp.slot_dims(&class[k]).unwrap());
            arrays.push(FieldArray::from_data(&shape, data).unwrap());
        }
        let smp = fp
            .explicit_samples(&class, std::slice::from_ref(&moms), arrays, None)
            .unwrap();
        total = f.add(total, fp.functional(functional, &smp).unwrap()[0]);
        let mut g = 0;
        loop {
            if g == counter.len() {
                return total;
            }
            counter[g] += 1;
            if counter[g] < options[g].len() {
                break;
            }
            counter[g] = 0;
            g += 1;
        }
    }
}

fn expected(fp: &Fingerprinter, case: &Json) -> u64 {
    let value = case["value"].as_array().unwrap();
    let q = |x: &Json| feynkit_renorm::exact::parse_rational(x.as_str().unwrap()).unwrap();
    fp.representation()
        .complex(&q(&value[0]), &q(&value[1]))
        .unwrap()
}

fn golden() -> Vec<Json> {
    json("golden/st_engine_golden.json")["cases"]
        .as_array()
        .unwrap()
        .clone()
}

#[test]
fn agreement_with_the_numpy_engines() {
    let m = sm();
    let mut functionals = basis_monomials(&m);
    functionals.insert(
        "S0".into(),
        store_functional("sm_one_family_store", &m, "S0", 0),
    );
    functionals.insert(
        "Delta1".into(),
        store_functional("sm_one_family_store", &m, "Delta1", 0),
    );
    let cases = golden();
    assert_eq!(cases.len(), 44);
    let mut nonzero = 0;
    for sign in [ISign::Plus, ISign::Minus] {
        // i_sign = -1: the Galois-conjugate computation (inputs and value conjugated)
        let fps: BTreeMap<usize, Fingerprinter> = [4, 6]
            .into_iter()
            .map(|d| (d, unit_fingerprinter(&m, d, sign)))
            .collect();
        for case in &cases {
            let fp = &fps[&(case["dimension"].as_u64().unwrap() as usize)];
            let name = case["functional"].as_str().unwrap();
            let got = st_value(&m, fp, &functionals[name], case);
            assert_eq!(got, expected(fp, case), "{sign:?} {name} {}", case["legs"]);
            nonzero += usize::from(got != 0);
        }
    }
    assert_eq!(
        nonzero,
        88 - 2 * cases
            .iter()
            .filter(|c| c["value"] == serde_json::json!(["0", "0"]))
            .count()
    );
}

#[test]
fn wrong_signs_are_detected() {
    let m = sm();
    let f = m.fields();
    let h = heads();
    let fp = unit_fingerprinter(&m, 4, ISign::Plus);
    let p = fp.field();
    let cases: BTreeMap<(String, String), Json> = golden()
        .into_iter()
        .filter(|c| c["dimension"] == 4)
        .map(|c| {
            (
                (
                    c["functional"].as_str().unwrap().to_owned(),
                    c["legs"].to_string(),
                ),
                c,
            )
        })
        .collect();
    let case = |name: &str, legs: &str| &cases[&(name.to_owned(), legs.to_owned())];
    // 1. Grassmann order: Rbar Psi omega instead of Rbar omega Psi flips the sign of every term
    let gs = Atom::var(coupling(&m, "G").unwrap());
    let g = Atom::var(coupling(&m, "W").unwrap());
    let gp = Atom::var(coupling(&m, "B").unwrap());
    let ql = slot_labels(&m, "Q");
    let (s, t) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let terms = |swap: bool| -> LocalFunctional {
        let mut total = Density::zero();
        let mut add = |generator: Atom, ghost: Occurrence, inner: Vec<Atom>| {
            let mut occs = vec![
                occ("src_Q", &[s.clone(), ql[1].clone(), ql[2].clone()]),
                ghost,
                occ("Q", &[vec![t.clone()], inner].concat()),
            ];
            if swap {
                occs.swap(1, 2);
            }
            total = &total + &mono(&m, Atom::i() * generator * h.pl.call((&s, &t)), occs);
        };
        let a = fresh(&Space::Adjoint {
            factor: "G".into(),
            dim: 8,
        });
        let j = fresh(&f.field("Q").unwrap().slots[1].space);
        add(
            &gs * h.t.call((&a, &ql[1], &j)),
            occ("gh_G", &[a]),
            vec![j, ql[2].clone()],
        );
        let b = fresh(&Space::Adjoint {
            factor: "W".into(),
            dim: 3,
        });
        let k = fresh(&f.field("Q").unwrap().slots[2].space);
        add(
            &g * h.t.call((&b, &ql[2], &k)),
            occ("gh_W", &[b]),
            vec![ql[1].clone(), k],
        );
        add(
            &gp / Atom::num(6),
            occ("gh_B", &[]),
            vec![ql[1].clone(), ql[2].clone()],
        );
        integrate(total)
    };
    let c = case("S0", "[\"Rb_Q\",\"w\",\"Psi_Q\"]");
    let good = expected(&fp, c);
    assert_ne!(good, 0);
    assert_eq!(st_value(&m, &fp, &terms(false), c), good);
    assert_eq!(st_value(&m, &fp, &terms(true), c), p.neg(good));
    // 2. the relative sign of the hermitian-conjugate Yukawa term
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let c = case("S0", "[\"Psib_U\",\"Psi_Q\",\"H\"]");
    let flipped = integrate(
        Density::from_monomials(
            f,
            s0.density().monomials().unwrap().into_iter().map(|mut mo| {
                if mo.fields().contains(&"Ubar") {
                    mo.coefficient = -mo.coefficient;
                }
                mo
            }),
        )
        .unwrap(),
    );
    assert_eq!(st_value(&m, &fp, &s0, c), expected(&fp, c));
    assert_ne!(st_value(&m, &fp, &flipped, c), expected(&fp, c));
    // 3. the orientation of the Levi-Civita tensor
    let basis = basis_monomials(&m);
    let c = case("WBeps", "[\"A\",\"A\",\"A\"]");
    assert_eq!(st_value(&m, &fp, &basis["WBeps"], c), expected(&fp, c));
    let mirrored = integrate(
        basis["WBeps"]
            .density()
            .map_coefficients(f, |coefficient| {
                coefficient.replace_map(|view, _, out| {
                    if let symbolica::atom::AtomView::Fun(fun) = view
                        && fun.get_symbol() == h.eps
                    {
                        let a: Vec<_> = fun.iter().collect();
                        **out = h.eps.call((a[1], a[0], a[2], a[3]));
                    }
                })
            })
            .unwrap(),
    );
    assert_eq!(st_value(&m, &fp, &mirrored, c), p.neg(expected(&fp, c)));
    // 4. a wrong sign of the U(1) coupling is visible in the U-U-(G, B) vertex
    let wrong = fp
        .with_values([("gp", Value::Scalar(Rational::from(-1)))])
        .unwrap();
    let c = case("S0", "[\"Psib_U\",\"Psi_U\",\"A\"]");
    assert_eq!(st_value(&m, &fp, &s0, c), expected(&fp, c));
    assert_ne!(st_value(&m, &wrong, &s0, c), expected(&fp, c));
    let _ = g;
}

// ------------------------------------------------------------------------------- reconstruction

#[test]
fn reconstruction_of_rational_coefficients() {
    // known rational (and Gaussian-rational) coefficients of a combination are recovered exactly
    let m = sm();
    let f = m.fields();
    let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let a = fresh(&Space::Adjoint {
        factor: "G".into(),
        dim: 8,
    });
    let fmunu = &mono(
        &m,
        Atom::num(1),
        vec![occ("G", &[nu.clone(), a.clone()]).with_derivatives(vec![mu.clone()])],
    ) - &mono(
        &m,
        Atom::num(1),
        vec![occ("G", &[mu.clone(), a.clone()]).with_derivatives(vec![nu.clone()])],
    );
    let t = integrate(
        fmunu
            .product(f, &fmunu)
            .unwrap()
            .scale(f, &(Atom::num(-1) / Atom::num(4)))
            .unwrap(),
    );
    let div = mono(
        &m,
        Atom::num(1),
        vec![occ("G", &[mu.clone(), a.clone()]).with_derivatives(vec![mu.clone()])],
    );
    let l = integrate(
        div.product(f, &div)
            .unwrap()
            .scale(f, &(Atom::num(-1) / Atom::num(2)))
            .unwrap(),
    );
    let mass = integrate(mono(
        &m,
        Atom::num(1) / Atom::num(2),
        vec![
            occ("G", &[mu.clone(), a.clone()]),
            occ("G", &[mu.clone(), a.clone()]),
        ],
    ));
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let kin_q = integrate(s0.density().restricted(&["Q", "Qbar"]).unwrap());
    let quartic = integrate(
        s0.density()
            .restricted(&["H", "H", "Hdag", "Hdag"])
            .unwrap(),
    );
    let basis = vec![t.clone(), l.clone(), mass.clone(), kin_q.clone(), quartic];
    let coefficients = [
        Rational::new(3, 7),
        Rational::new(-11, 6),
        Rational::from(5),
        Rational::new(2, 9),
        Rational::new(-13, 4),
    ];
    let mut target = Density::zero();
    for (c, b) in coefficients.iter().zip(&basis) {
        let num = Atom::num(c.numerator().clone()) / Atom::num(c.denominator().clone());
        target = &target + &b.density().scale(f, &num).unwrap();
    }
    let target = integrate(target);
    let solved = PrimeSequence::standard()
        .reconstruct_rationals(4, |field| {
            let fp = Fingerprinter::new(&m, field.clone(), 4).unwrap();
            let mat = fp.matrix(&basis, &MatrixRequest::default()).unwrap();
            let rhs = fp
                .matrix(
                    std::slice::from_ref(&target),
                    &MatrixRequest {
                        layout: Some(mat.layout().to_vec()),
                        ..Default::default()
                    },
                )
                .unwrap();
            let am = mat.to_matrix().unwrap();
            assert_eq!(am.rank(), basis.len());
            let bm = rhs.to_matrix().unwrap();
            let x = am.solve_unique(&bm).unwrap();
            Ok(field.entries(&x).into_iter().flatten().collect())
        })
        .unwrap();
    assert_eq!(solved, coefficients.to_vec());
    // a dependent set: T + 2 L is in the span; its kernel vector is reconstructed
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 4).unwrap();
    let dep = integrate(t.density() + &l.density().scale(f, &Atom::num(2)).unwrap());
    let mat = fp
        .matrix(&[t, l, mass, dep], &MatrixRequest::default())
        .unwrap();
    let am = mat.to_matrix().unwrap();
    assert_eq!(am.rank(), 3);
    let kernel = am.nullspace();
    let k = fp.field().entries(&kernel);
    let column: Vec<Rational> = (0..4)
        .map(|r| fp.field().reconstruct(k[0][r]).unwrap())
        .collect();
    let scale = column[3].clone();
    let normalised: Vec<Rational> = column.iter().map(|x| x / &scale).collect();
    assert_eq!(
        normalised,
        vec![
            Rational::from(-1),
            Rational::from(-2),
            Rational::from(0),
            Rational::from(1)
        ]
    );
    // a Gaussian-rational coefficient: solve in both embeddings of i and split
    let c = Atom::i() * Atom::num(3) / Atom::num(5) + Atom::num(1) / Atom::num(2);
    let z = integrate(kin_q.density().scale(f, &c).unwrap());
    let mut solution = Vec::new();
    for sign in [ISign::Plus, ISign::Minus] {
        let fps = fp.with_i_sign(sign).unwrap();
        let mm = fps
            .matrix(std::slice::from_ref(&kin_q), &MatrixRequest::default())
            .unwrap();
        let rhs = fps
            .matrix(
                std::slice::from_ref(&z),
                &MatrixRequest {
                    layout: Some(mm.layout().to_vec()),
                    ..Default::default()
                },
            )
            .unwrap();
        let x = mm
            .to_matrix()
            .unwrap()
            .solve_unique(&rhs.to_matrix().unwrap())
            .unwrap();
        solution.push(fps.field().entries(&x)[0][0]);
    }
    let (re, im) = fp.field().split_gaussian(solution[0], solution[1]).unwrap();
    assert_eq!(
        (
            fp.field().reconstruct(re).unwrap(),
            fp.field().reconstruct(im).unwrap()
        ),
        (Rational::new(1, 2), Rational::new(3, 5))
    );
}

#[test]
fn second_prime_and_matrix_layout() {
    // ranks agree in two independent primes; the layout reproduces the rows
    let m = sm();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let parts: Vec<LocalFunctional> = s0.by_class().unwrap().into_values().take(12).collect();
    let mut ranks = Vec::new();
    for field in [PrimeField::standard(), PrimeField::second()] {
        let fp = Fingerprinter::new(&m, field, 4).unwrap();
        let mat = fp
            .matrix(
                &parts,
                &MatrixRequest {
                    samples_per_class: SamplesPerClass::Fixed(2),
                    ..Default::default()
                },
            )
            .unwrap();
        let again = fp
            .matrix(
                &parts,
                &MatrixRequest {
                    layout: Some(mat.layout().to_vec()),
                    ..Default::default()
                },
            )
            .unwrap();
        assert_eq!(mat, again);
        ranks.push(mat.to_matrix().unwrap().rank());
    }
    assert_eq!(ranks, vec![12, 12]);
}

#[test]
fn rule_alpha_embeds_the_dirac_algebra_in_fewer_dimensions() {
    // the Dirac algebra in D_F = 4 + 2k components, the full metric in D: the hatted directions are 4..D_F - 1
    let f = PrimeField::standard();
    for (d, df) in [(6, 4), (8, 6), (10, 6), (10, 8)] {
        let rep = Representation::new(f.clone(), d)
            .unwrap()
            .with_dirac_dimension(df)
            .unwrap();
        assert_eq!(
            (rep.dimension(), rep.dirac_dimension(), rep.spinor_dim()),
            (d, df, 4 << ((df - 4) / 2))
        );
        let trace = |m: Metric| {
            (0..d).fold(0, |acc, mu| {
                f.add(
                    acc,
                    f.mul(rep.metric()[mu], rep.metric_tensor(m).get(&[mu, mu])),
                )
            })
        };
        assert_eq!(trace(Metric::Full), d as u64);
        assert_eq!(trace(Metric::Bar), 4);
        assert_eq!(trace(Metric::Hat), (df - 4) as u64);
        for mu in df..d {
            assert!(
                (0..rep.spinor_dim())
                    .all(|r| (0..rep.spinor_dim()).all(|c| rep.gamma().get(&[mu, r, c]) == 0))
            );
        }
        let g: Vec<Vec<Vec<u64>>> = (0..df).map(|mu| matrix(rep.gamma(), Some(mu))).collect();
        for (mu, gm) in g.iter().enumerate() {
            let sq = matmul(&f, gm, gm);
            let want = if mu == 0 { 1 } else { f.int(-1) };
            assert!((0..rep.spinor_dim()).all(|r| sq[r][r] == want));
        }
    }
    assert!(
        Representation::new(f.clone(), 6)
            .unwrap()
            .with_dirac_dimension(8)
            .is_err()
    );
    assert!(
        Representation::new(f, 6)
            .unwrap()
            .with_dirac_dimension(5)
            .is_err()
    );
}

#[test]
fn missing_sample_data_is_refused() {
    let m = sm();
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 4).unwrap();
    let samples = fp.samples(&["H", "Hdag"], 2, 0).unwrap();
    let legs = standard_legs(m.fields(), &["H", "Hdag"]).unwrap();
    let h = heads();
    let contracted = h.delta.call((&legs[0].labels[0], &legs[1].labels[0]));
    assert!(
        fp.evaluate(&(h.sp.call((1, 2)) * &contracted), &samples)
            .is_ok()
    );
    assert!(
        fp.evaluate(&(h.sp.call((1, 5)) * &contracted), &samples)
            .is_err()
    );
    // a label that is not contracted with a leg is refused by name
    let open = h.delta.call((
        &legs[0].labels[0],
        &fresh(&Space::Fundamental {
            factor: "W".into(),
            dim: 2,
        }),
    ));
    assert!(fp.evaluate(&open, &samples).is_err());
    // a head the engine does not know is refused
    let unknown =
        symbolica::symbol!("test_unknown_head").call((&legs[0].labels[0], &legs[1].labels[0]));
    assert!(fp.evaluate(&unknown, &samples).is_err());
}

// ------------------------------------------------------------------------------- fixed defects

/// A closed loop of the coefficient times `Hdag H`, against the hand value
/// `trace * (Hdag H)` on the same samples.
fn loop_ratio(m: &Model, fp: &Fingerprinter, coefficient: Atom) -> Vec<u64> {
    let l = slot_labels(m, "H");
    let base = integrate(mono(m, Atom::num(1), vec![occ("Hdag", &l), occ("H", &l)]));
    let looped = integrate(mono(m, coefficient, vec![occ("Hdag", &l), occ("H", &l)]));
    let s = fp.samples(&["Hdag", "H"], 3, 0).unwrap();
    let (a, b) = (
        fp.functional(&base, &s).unwrap(),
        fp.functional(&looped, &s).unwrap(),
    );
    let f = fp.field();
    assert!(a.iter().all(|&x| x != 0));
    a.iter()
        .zip(&b)
        .map(|(&x, &y)| f.mul(y, f.inv(x).unwrap()))
        .collect()
}

#[test]
fn closed_loops_of_deltas_have_the_trace_of_the_conventions() {
    // a closed spinor loop of two or more Kronecker deltas was 4 * 2^k instead of
    // tr 1 = 4 (2 times too large in D = 6, 4 times in D = 8). Every closed spinor cycle is the trace
    // of the four-dimensional spinor space: tr 1 = 4, tr P_L = tr P_R = 2, tr gamma5 = 0 in every D.
    let m = sm();
    let h = heads();
    for d in [4, 6, 8, 10] {
        let fp = Fingerprinter::new(&m, PrimeField::standard(), d).unwrap();
        let f = fp.field();
        let s: Vec<Atom> = (0..3).map(|_| fresh(&Space::Spinor)).collect();
        let lor: Vec<Atom> = (0..3).map(|_| fresh(&Space::Lorentz)).collect();
        let w = Space::Fundamental {
            factor: "W".into(),
            dim: 2,
        };
        let fu: Vec<Atom> = (0..2).map(|_| fresh(&w)).collect();
        let cases: Vec<(&str, Atom, u64)> = vec![
            ("delta(s,s)", h.delta.call((&s[0], &s[0])), 4),
            (
                "delta(s,t) delta(t,s)",
                h.delta.call((&s[0], &s[1])) * h.delta.call((&s[1], &s[0])),
                4,
            ),
            (
                "delta(s,t) delta(t,u) delta(u,s)",
                h.delta.call((&s[0], &s[1]))
                    * h.delta.call((&s[1], &s[2]))
                    * h.delta.call((&s[2], &s[0])),
                4,
            ),
            (
                "PL(s,t) delta(t,s)",
                h.pl.call((&s[0], &s[1])) * h.delta.call((&s[1], &s[0])),
                2,
            ),
            (
                "PR(s,t) delta(t,u) delta(u,s)",
                h.pr.call((&s[0], &s[1]))
                    * h.delta.call((&s[1], &s[2]))
                    * h.delta.call((&s[2], &s[0])),
                2,
            ),
            (
                "gamma5(s,t) delta(t,s)",
                h.gamma5.call((&s[0], &s[1])) * h.delta.call((&s[1], &s[0])),
                0,
            ),
            (
                "gamma(mu,s,t) gamma(nu,t,u) delta(u,s) g(mu,nu)",
                h.gamma.call((&lor[0], &s[0], &s[1]))
                    * h.gamma.call((&lor[1], &s[1], &s[2]))
                    * h.delta.call((&s[2], &s[0]))
                    * h.g.call((&lor[0], &lor[1])),
                4 * d as u64,
            ),
            // the other spaces: the dimension of the space
            (
                "delta(mu,nu) delta(nu,rho) delta(rho,mu)",
                h.delta.call((&lor[0], &lor[1]))
                    * h.delta.call((&lor[1], &lor[2]))
                    * h.delta.call((&lor[2], &lor[0])),
                d as u64,
            ),
            (
                "g(mu,nu) g(nu,mu)",
                h.g.call((&lor[0], &lor[1])) * h.g.call((&lor[1], &lor[0])),
                d as u64,
            ),
            (
                "delta(i,j) delta(j,i) (W fundamental)",
                h.delta.call((&fu[0], &fu[1])) * h.delta.call((&fu[1], &fu[0])),
                2,
            ),
        ];
        for (name, coefficient, want) in cases {
            let ratio = loop_ratio(&m, &fp, coefficient);
            assert!(
                ratio.iter().all(|&r| r == want % f.p()),
                "D = {d}: {name}: {ratio:?}, expected {want}"
            );
        }
        // rule alpha: the Dirac algebra in D_F = 4 < D, the same traces
        if d > 4 {
            let rep = fp.representation().with_dirac_dimension(4).unwrap();
            assert_eq!(f.mul(rep.trace_norm(), rep.spinor_dim() as u64), 4);
        }
    }
}

#[test]
fn zero_tests_without_evidence_are_refused() {
    // no samples or no dimension decided "zero" for a non-zero functional
    let m = sm();
    let f = PrimeField::standard();
    let fp = Fingerprinter::new(&m, f.clone(), 4).unwrap();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    assert!(!fp.vanishes(&s0, 1, 0).unwrap());
    assert!(matches!(
        fp.vanishes(&s0, 0, 0),
        Err(FingerprintError::NoEvidence(_))
    ));
    assert!(matches!(
        fp.equal(&s0, &LocalFunctional::default(), 0),
        Err(FingerprintError::NoEvidence(_))
    ));
    assert!(matches!(
        is_zero(&m, &s0, f.clone(), &[], 2),
        Err(FingerprintError::NoEvidence(_))
    ));
    assert!(matches!(
        is_zero(&m, &s0, f.clone(), &DEFAULT_DIMENSIONS, 0),
        Err(FingerprintError::NoEvidence(_))
    ));
    // also for the zero functional: the arguments are checked first
    assert!(matches!(
        is_zero(&m, &LocalFunctional::default(), f.clone(), &[], 2),
        Err(FingerprintError::NoEvidence(_))
    ));
    assert!(is_zero(&m, &LocalFunctional::default(), f, &DEFAULT_DIMENSIONS, 1).unwrap());
    // a matrix with a class of no rows
    let parts: Vec<LocalFunctional> = s0.by_class().unwrap().into_values().take(3).collect();
    let zero_rows = MatrixRequest {
        samples_per_class: SamplesPerClass::Fixed(0),
        ..Default::default()
    };
    assert!(matches!(
        fp.matrix(&parts, &zero_rows),
        Err(FingerprintError::NoEvidence(_))
    ));
}

#[test]
fn a_per_class_map_must_name_every_class() {
    // a map that omits a class gave it 0 rows silently
    let m = sm();
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 4).unwrap();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let parts: Vec<LocalFunctional> = s0.by_class().unwrap().into_values().take(4).collect();
    let full = fp
        .matrix(
            &parts,
            &MatrixRequest {
                samples_per_class: SamplesPerClass::Fixed(2),
                ..Default::default()
            },
        )
        .unwrap();
    let classes: Vec<Vec<String>> = full.layout().iter().map(|(c, _)| c.clone()).collect();
    assert_eq!(classes.len(), 4);
    let map =
        |cs: &[Vec<String>]| SamplesPerClass::PerClass(cs.iter().map(|c| (c.clone(), 2)).collect());
    let every = fp
        .matrix(
            &parts,
            &MatrixRequest {
                samples_per_class: map(&classes),
                ..Default::default()
            },
        )
        .unwrap();
    assert_eq!(every, full);
    let partial = fp.matrix(
        &parts,
        &MatrixRequest {
            samples_per_class: map(&classes[..1]),
            ..Default::default()
        },
    );
    assert!(
        matches!(&partial, Err(FingerprintError::NoEvidence(t)) if t.contains("names no number")),
        "{partial:?}"
    );
    // a class the map names but the matrix does not have is refused too (a misspelt class)
    let mut extra = classes.clone();
    extra.push(vec![
        "H".into(),
        "Hdag".into(),
        "B".into(),
        "B".into(),
        "B".into(),
    ]);
    assert!(matches!(
        fp.matrix(
            &parts,
            &MatrixRequest {
                samples_per_class: map(&extra),
                ..Default::default()
            },
        ),
        Err(FingerprintError::NoEvidence(_))
    ));
}

#[test]
fn matrix_runs_symbolica_on_the_calling_thread_only() {
    // without a Symbolica licence the rayon workers of `matrix` aborted the
    // process (restricted mode allows one thread). The workers now only contract numbers: the
    // same matrix as the serial column-by-column route, evaluated from several threads at once.
    let m = sm();
    let fp = Fingerprinter::new(&m, PrimeField::standard(), 6).unwrap();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let parts: Vec<LocalFunctional> = s0.by_class().unwrap().into_values().take(10).collect();
    let request = MatrixRequest {
        samples_per_class: SamplesPerClass::Fixed(2),
        ..Default::default()
    };
    let mat = fp.matrix(&parts, &request).unwrap();
    let mut row = 0;
    for (class, n) in mat.layout() {
        let s = fp.samples(class, *n, 0).unwrap();
        let cols: Vec<Vec<u64>> = parts
            .iter()
            .map(|p| fp.functional(p, &s).unwrap())
            .collect();
        for r in 0..*n {
            let want: Vec<u64> = cols.iter().map(|c| c[r]).collect();
            assert_eq!(mat.row(row + r), &want[..]);
        }
        row += n;
    }
}
