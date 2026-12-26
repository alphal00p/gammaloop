//! Parameter gradings, parametric fingerprints and graded reconstruction
//! (`feynkit_renorm::params`): the cases of the frozen Python oracle's
//! `test_parametric.py`, with the frozen store's `S_0` as the action and its
//! coefficients as the functionals.

mod engine_support;

use std::collections::BTreeMap;

use engine_support::{slot_labels, store_functional};
use feynkit_renorm::{
    exact::PrimeField,
    fields::Space,
    fingerprint::{Fingerprinter, ISign},
    functional::{Density, LocalFunctional, Occurrence, coupling, fresh},
    params::{
        Exponents, GaussianRational, ParameterSpace, ParametricMatrix, ParamsError,
        evaluate_polynomial, parametric_rows, reconstruct,
    },
    spec::Model,
};
use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
};

fn sm() -> Model {
    Model::builtin("sm_one_family").expect("the model")
}

fn space<'m>(m: &'m Model, s0: &LocalFunctional) -> ParameterSpace<'m> {
    ParameterSpace::new(m, s0, &[("xi", Rational::from(1))]).expect("gradings")
}

fn q(n: i64) -> Rational {
    Rational::from(n)
}

#[test]
fn gradings_are_derived_from_the_action() {
    // loop weight n - 2 and mass dimension of every S_0 monomial fix the gradings of the parameters
    let m = sm();
    assert_eq!(m.fields().brst_dimension().unwrap(), q(1));
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let space = space(&m, &s0);
    let names: Vec<&str> = space.names().iter().map(String::as_str).collect();
    assert_eq!(
        names,
        ["g_s", "g", "gp", "m2", "lambda", "y_u", "y_d", "y_e"]
    );
    assert_eq!(
        space.weights(),
        &[q(1), q(1), q(1), q(0), q(2), q(1), q(1), q(1)]
    );
    assert_eq!(
        space.dimensions(),
        &[q(0), q(0), q(0), q(2), q(0), q(0), q(0), q(0)]
    );
    // supports: weight 2 / dimension 0 are the 21 quadratic monomials of the six weight-1 couplings plus lambda
    assert_eq!(space.support(&q(2), &q(0)).unwrap().len(), 22);
    assert_eq!(space.support(&q(2), &q(2)).unwrap().len(), 22);
    assert_eq!(space.support(&q(4), &q(0)).unwrap().len(), 148);
    assert_eq!(space.support(&q(1), &q(2)).unwrap().len(), 6);
    assert!(space.support(&q(0), &q(1)).unwrap().is_empty());
    let all: Vec<(&str, Rational)> = names
        .iter()
        .map(|n| (*n, q(1)))
        .chain([("xi", q(1))])
        .collect();
    let fixed = ParameterSpace::new(&m, &s0, &all).unwrap();
    assert_eq!(
        fixed.support(&q(4), &q(0)).unwrap(),
        vec![Vec::<i64>::new()]
    );
    // a complex Yukawa coupling gives two variables, y and conj(y)
    let complex = engine_support::model("sm_one_family_complex");
    let s0c = LocalFunctional::integrate(
        Density::from_oracle(complex.fields(), &store_text_with_complex_yukawas(&s0)).unwrap(),
    )
    .unwrap();
    let cspace = ParameterSpace::new(&complex, &s0c, &[("xi", q(1))]).unwrap();
    assert!(cspace.names().iter().any(|n| n == "conj:y_u"));
}

/// The one-family `S_0` rewritten with complex Yukawa symbols: the Yukawa terms carry `y` in one hermitian
/// half and `conj(y)` in the other. Used only to see that a complex parameter gives two variables.
fn store_text_with_complex_yukawas(s0: &LocalFunctional) -> String {
    // the canonical string of this crate, mapped back to the oracle's namespaces, with every y replaced by
    // the complex symbol in the terms with a barred up-type quark and by its conjugate otherwise
    let text = s0
        .density()
        .expression()
        .to_canonical_string()
        .replace("feynkit_renorm_field::", "hepkit_renorm_field::")
        .replace("feynkit_renorm_param::", "hepkit_renorm_param::")
        .replace("feynkit_renorm_factor::", "hepkit_renorm_factor::")
        .replace("feynkit_renorm::", "hepkit_renorm::");
    let mut out = Vec::new();
    for term in text.split('+') {
        let mut t = term.to_owned();
        for y in ["y_u", "y_d", "y_e"] {
            let real = format!("hepkit_renorm_param::{{real}}::{y}");
            if t.contains(&real) {
                let barred_matter = t.contains("::{}::Ubar")
                    || t.contains("::{}::Dbar")
                    || t.contains("::{}::Ebar");
                let replacement = if barred_matter {
                    format!("hepkit_renorm_cparam::{{}}::{y}")
                } else {
                    format!("conj(hepkit_renorm_cparam::{{}}::{y})")
                };
                t = t.replace(&real, &replacement);
            }
        }
        out.push(t);
    }
    out.join("+")
}

#[test]
fn grade_of_functionals() {
    // monomials without parameters have grade 2 - n; dS_0/dg has grade -1; a mixed functional is refused
    let m = sm();
    let f = m.fields();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let space = space(&m, &s0);
    let mu = fresh(&Space::Lorentz);
    let hl = slot_labels(&m, "H");
    let two = LocalFunctional::integrate(
        Density::monomial(
            f,
            Atom::num(1),
            vec![
                Occurrence::new("Hdag", hl.clone()),
                Occurrence::new("H", hl.clone()),
            ],
        )
        .unwrap(),
    )
    .unwrap();
    let three = LocalFunctional::integrate(
        Density::monomial(
            f,
            Atom::num(1),
            vec![
                Occurrence::new("Hdag", hl.clone()),
                Occurrence::new("H", hl.clone()).with_derivatives(vec![mu.clone()]),
                Occurrence::new("B", vec![mu]),
            ],
        )
        .unwrap(),
    )
    .unwrap();
    assert_eq!(space.grade(&two).unwrap().0, q(0));
    assert_eq!(space.grade(&three).unwrap().0, q(-1));
    let g = coupling(&m, "W").unwrap();
    let derivative = LocalFunctional::integrate(
        s0.density()
            .map_coefficients(f, |c| c.derivative(g).expand())
            .unwrap(),
    )
    .unwrap();
    assert_eq!(space.grade(&derivative).unwrap(), (q(-1), q(0)));
    let mixed =
        LocalFunctional::integrate(two.density() + &two.density().scale(f, &Atom::var(g)).unwrap())
            .unwrap();
    assert!(matches!(space.grade(&mixed), Err(ParamsError::Grading(_))));
}

#[test]
fn parametric_rows_equal_direct_fingerprints() {
    let m = sm();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let space = space(&m, &s0);
    let mut functionals: Vec<LocalFunctional> =
        s0.by_class().unwrap().into_values().take(20).collect();
    functionals.push(store_functional("sm_one_family_store", &m, "DeltaS1", 0));
    functionals.push(store_functional("sm_one_family_store", &m, "bd_DeltaS1", 0));
    for d in [4, 6] {
        let fp = Fingerprinter::new(&m, PrimeField::standard(), d)
            .unwrap()
            .with_values([("xi", feynkit_renorm::fingerprint::Value::Scalar(q(1)))])
            .unwrap()
            .with_constant(symbolica::atom::Symbol::PI, 13);
        let classes = s0.leg_classes(m.fields()).unwrap();
        let blocks: Vec<_> = classes
            .iter()
            .take(25)
            .map(|c| fp.samples(c, 3, 0).unwrap())
            .collect();
        let pm = parametric_rows(&fp, &space, &functionals, &blocks).unwrap();
        assert!(!pm.is_constant());
        for pt in space.random_points(fp.field(), 2, 5) {
            let values = space.values(&pt);
            let direct = fp
                .with_values(values.iter().map(|(n, v)| (n.as_str(), v.clone())))
                .unwrap();
            let mut expect = Vec::new();
            for samples in &blocks {
                let columns: Vec<Vec<u64>> = functionals
                    .iter()
                    .map(|f| direct.functional(f, samples).unwrap())
                    .collect();
                for r in 0..samples.n() {
                    expect.push(columns.iter().map(|c| c[r]).collect::<Vec<u64>>());
                }
            }
            assert_eq!(pm.at(&pt), expect, "D = {d}");
        }
    }
}

#[test]
fn parametric_matrix_algebra() {
    let f = PrimeField::standard();
    let a = ParametricMatrix::new(
        f.clone(),
        (2, 2),
        BTreeMap::from([
            (vec![1, 0], vec![1, 2, 3, 4]),
            (vec![0, 2], vec![1, 0, 0, 1]),
        ]),
    );
    let b = ParametricMatrix::from_values(f.clone(), &[vec![5], vec![6]]).padded(2);
    let stacked = ParametricMatrix::hstack(&[a.clone(), b.clone()]);
    let pt = [3, 7];
    let (aa, bb) = (a.at(&pt), b.at(&pt));
    let joined: Vec<Vec<u64>> = aa
        .iter()
        .zip(&bb)
        .map(|(x, y)| [x.clone(), y.clone()].concat())
        .collect();
    assert_eq!(stacked.at(&pt), joined);
    assert_eq!(aa, vec![vec![3 + 49, 6], vec![9, 12 + 49]]);
    assert_eq!(a.columns(&[1]).at(&pt), vec![vec![6], vec![12 + 49]]);
    let negated: Vec<Vec<u64>> = aa
        .iter()
        .map(|r| r.iter().map(|x| f.neg(*x)).collect())
        .collect();
    assert_eq!(a.scale(f.int(-1)).at(&pt), negated);
    assert_eq!(
        ParametricMatrix::vstack(&[a.clone(), a.clone()]).at(&pt),
        [aa.clone(), aa].concat()
    );
    // negative exponents: the parameters are non-zero at every point
    let inverse =
        ParametricMatrix::new(f.clone(), (1, 1), BTreeMap::from([(vec![-1, 0], vec![3])]));
    assert_eq!(inverse.at(&pt), vec![vec![1]]);
}

#[test]
fn reconstruct_known_polynomials() {
    // two outputs on graded supports: a real polynomial and a complex one (both embeddings of i)
    let m = sm();
    let s0 = store_functional("sm_one_family_store", &m, "S0", 0);
    let space = space(&m, &s0);
    let (g_s, g, gp, lambda) = (0usize, 1usize, 2usize, 4usize);
    let sup = space.support(&q(2), &q(0)).unwrap();
    let evaluate = |field: &PrimeField, sign: ISign, x: &[u64]| -> Result<Vec<u64>, ParamsError> {
        let root = field.i()?;
        let i = if sign == ISign::Plus {
            root
        } else {
            field.neg(root)
        };
        let first = field.sub(
            field.mul(
                field.rational(&Rational::new(4, 3))?,
                field.mul(x[g_s], x[g_s]),
            ),
            field.mul(
                field.rational(&Rational::new(1, 36))?,
                field.mul(x[gp], x[gp]),
            ),
        );
        // 3 g g' + 5 i g g' - lambda
        let second = field.sub(
            field.mul(field.mul(x[g], x[gp]), field.add(3, field.mul(5, i))),
            x[lambda],
        );
        Ok(vec![first, second])
    };
    let real = reconstruct(
        evaluate,
        std::slice::from_ref(&sup),
        &space,
        false,
        6,
        0,
        0,
        3,
    )
    .unwrap();
    let exponent = |k: usize, n: i64| -> Exponents {
        let mut e = vec![0; 8];
        e[k] = n;
        e
    };
    let expected: BTreeMap<Exponents, GaussianRational> = BTreeMap::from([
        (
            exponent(g_s, 2),
            GaussianRational::real(Rational::new(4, 3)),
        ),
        (
            exponent(gp, 2),
            GaussianRational::real(Rational::new(-1, 36)),
        ),
    ]);
    assert_eq!(real[0], expected);
    let both = reconstruct(
        evaluate,
        &[sup.clone(), sup.clone()],
        &space,
        true,
        6,
        0,
        0,
        3,
    )
    .unwrap();
    let mut ggp = vec![0; 8];
    ggp[g] = 1;
    ggp[gp] = 1;
    let expected: BTreeMap<Exponents, GaussianRational> = BTreeMap::from([
        (ggp, GaussianRational { re: q(3), im: q(5) }),
        (exponent(lambda, 1), GaussianRational::real(q(-1))),
    ]);
    assert_eq!(both[1], expected);
    let symbols = space.symbols();
    let want = (&symbols[1] * &symbols[2] * (Atom::num(3) + Atom::num(5) * Atom::i())
        - &symbols[4])
        .expand();
    assert_eq!(space.expression(&both[1]), want);
    let pt = space.random_points(&PrimeField::standard(), 1, 9).remove(0);
    let value = evaluate_polynomial(&both[0], &pt, &PrimeField::standard()).unwrap();
    assert_eq!(
        value,
        evaluate(&PrimeField::standard(), ISign::Plus, &pt).unwrap()[0]
    );
    // g_s^2 is not of weight 1: the interpolation is inconsistent
    let wrong = reconstruct(
        evaluate,
        &[space.support(&q(1), &q(0)).unwrap(), sup],
        &space,
        false,
        6,
        0,
        0,
        3,
    );
    assert!(matches!(wrong, Err(ParamsError::Inconsistent(_))));
    // the conjugate of a polynomial in real variables only conjugates the coefficients
    let conj = space.conjugate(&both[1]);
    assert_eq!(
        conj.values().map(|c| c.im.clone()).collect::<Vec<_>>(),
        vec![q(0), q(-5)]
    );
}

#[test]
fn fractional_and_negative_gradings_are_reconstructed() {
    // the gradings of S_0 are non-negative integers (the same residues in every
    // prime), so solving them in one fixed prime went unnoticed. A hand-made action whose gradings
    // are fractional and negative: g^2 Hdag dH B (3 legs, 1 derivative) gives weight(g) = 1/2 and
    // dimension(g) = 0; m2 Hdag dH Hdag H B (5 legs, 1 derivative) gives weight(m2) = 3 and
    // dimension(m2) = 4 - 5 - 1 = -2.
    let m = sm();
    let f = m.fields();
    let w = Space::Fundamental {
        factor: "W".into(),
        dim: 2,
    };
    let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    let g = Atom::var(coupling(&m, "W").unwrap());
    let m2 = Atom::var(feynkit_renorm::functional::parameter(&m, "m2").unwrap());
    let current = Density::monomial(
        f,
        &g * &g,
        vec![
            Occurrence::new("Hdag", vec![i.clone()]),
            Occurrence::new("H", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
            Occurrence::new("B", vec![mu.clone()]),
        ],
    )
    .unwrap();
    let nu = fresh(&Space::Lorentz);
    let five = Density::monomial(
        f,
        m2.clone(),
        vec![
            Occurrence::new("Hdag", vec![i.clone()]),
            Occurrence::new("H", vec![i.clone()]).with_derivatives(vec![nu.clone()]),
            Occurrence::new("Hdag", vec![j.clone()]),
            Occurrence::new("H", vec![j.clone()]),
            Occurrence::new("B", vec![nu.clone()]),
        ],
    )
    .unwrap();
    let action = LocalFunctional::integrate(&current + &five).unwrap();
    let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
        .iter()
        .map(|n| (*n, q(1)))
        .collect();
    let space = ParameterSpace::new(&m, &action, &fixed).unwrap();
    let names: Vec<&str> = space.names().iter().map(String::as_str).collect();
    assert_eq!(names, ["g", "m2"]);
    assert_eq!(space.weights(), &[Rational::new(1, 2), q(3)]);
    assert_eq!(space.dimensions(), &[q(0), q(-2)]);
    // the grade of each piece is (0, 0) by construction
    assert_eq!(space.grade(&action).unwrap(), (q(0), q(0)));
}
