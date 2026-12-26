//! The port model `sm_ng` with a symbolic multiplicity `N_g`: the specification and the sampling
//! size, the guard `NumericFlavourTrace` at every place that would give `N_g` a value (each
//! planted), the `N_g` axis of the parameter space, the full-rank certificate of the flavour
//! structures at the sampling size and its plants, `N_g` in the fingerprinter at two sampling sizes
//! (AMEND_P1_2), and `one_generation(sm_ng)` against the one-family all-order fixtures.

mod support;

use feynkit_renorm::{
    bases::{BasisError, flavour_expression, one_generation},
    dirac_basis::{ReduceError, functional_is_zero},
    exact::PrimeField,
    fields::Space,
    fingerprint::{FingerprintError, Fingerprinter},
    flavour::{FlavourError, FlavourStructures, Letter, Structure, sampling_minimum},
    functional::{Density, LocalFunctional, heads, label},
    params::{ParameterSpace, ParamsError},
    spec::{Model, ModelSpec, Multiplicity, SamplingSize, SpecError},
};
use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
};

fn sampled(minimum: usize, margin: usize) -> Model {
    Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin }).unwrap()
}

/// The certificate's default pair of prime fields.
fn std_primes() -> [PrimeField; 2] {
    [PrimeField::standard(), PrimeField::second()]
}

fn class(fields: &[&str]) -> Vec<String> {
    fields.iter().map(|f| (*f).to_owned()).collect()
}

fn letter(name: &str, dagger: bool) -> Letter {
    Letter {
        name: name.to_owned(),
        dagger,
    }
}

/// `y y^dag` (from the space of `y.row` back to it).
fn square(name: &str) -> Vec<Letter> {
    vec![letter(name, false), letter(name, true)]
}

// ------------------------------------------------------------------------------ the specification

#[test]
fn sm_ng_is_sm_with_a_symbolic_multiplicity() {
    let spec = Model::builtin_spec("sm_ng").unwrap();
    assert_eq!(spec.generations, Multiplicity::Symbol("N_g".into()));
    let sm = Model::builtin_spec("sm").unwrap();
    // the same specification up to the name and the multiplicity
    let mut same = spec.clone();
    same.name = "sm".into();
    same.generations = Multiplicity::Number(3);
    assert_eq!(same, sm);
    // sampled at M = 3 the derived model equals the three-family one (fields, matrices, dimensions)
    let m3 = sampled(3, 0);
    let sm = Model::builtin("sm").unwrap();
    assert_eq!(m3.generations(), 3);
    assert_eq!(m3.fields(), sm.fields());
    assert_eq!(m3.flavour_matrices(), sm.flavour_matrices());
    assert_eq!(m3.parameter_dimensions(), sm.parameter_dimensions());
    assert_eq!(m3.flavoured_multiplets(), sm.flavoured_multiplets());
    // at another size only the dimension of the flavour slots changes
    let m9 = sampled(7, 2);
    assert_eq!(m9.generations(), 9);
    assert_eq!(m9.sampling(), Some(SamplingSize { minimum: 7, margin: 2 }));
    let q = m9.fields().get("Q").unwrap();
    assert_eq!(q.slots.last().unwrap().space, Space::Flavour { dim: 9 });
    assert_eq!(m9.multiplicity().to_string(), "N_g");
    assert!(m9.is_symbolic() && !sm.is_symbolic());
}

#[test]
fn a_symbolic_model_without_a_sampling_size_is_refused_by_name() {
    let spec = Model::builtin_spec("sm_ng").unwrap();
    for refused in [Model::new(spec.clone()), Model::builtin("sm_ng")] {
        assert!(
            matches!(&refused, Err(SpecError::NoSamplingSize { model, multiplicity }) if model == "sm_ng" && multiplicity == "N_g"),
            "{refused:?}"
        );
    }
    let text = Model::builtin_text("sm_ng").unwrap();
    assert!(matches!(
        Model::from_toml(text),
        Err(SpecError::NoSamplingSize { .. })
    ));
    // a size below two, and a sampling size for a numeric model
    for size in [0, 1] {
        let r = Model::sampled(spec.clone(), SamplingSize { minimum: size, margin: 0 });
        assert!(matches!(r, Err(SpecError::SamplingSize { .. })), "{r:?}");
    }
    let sm = Model::builtin_spec("sm").unwrap();
    assert!(matches!(
        Model::sampled(sm, SamplingSize { minimum: 5, margin: 0 }),
        Err(SpecError::NumericMultiplicity { generations: 3, .. })
    ));
}

#[test]
fn a_symbolic_multiplicity_must_be_a_fresh_plain_name() {
    let text = Model::builtin_text("sm_ng").unwrap();
    for bad in ["3x", "N g", "", "y_u", "g_s", "Q", "W", "xi"] {
        let doc = text.replace("generations = \"N_g\"", &format!("generations = \"{bad}\""));
        let r = ModelSpec::from_toml(&doc).and_then(|s| {
            Model::sampled(s, SamplingSize { minimum: 3, margin: 0 })
        });
        assert!(matches!(r, Err(SpecError::MultiplicityName(_))), "{bad:?}: {r:?}");
    }
    let doc = text.replace("generations = \"N_g\"", "generations = true");
    assert!(matches!(ModelSpec::from_toml(&doc), Err(SpecError::WrongType { .. })));
    // a specification built in code is checked by the model as well
    for bad in ["", "3x", "bad name", "N-g"] {
        let mut spec = Model::builtin_spec("sm_ng").unwrap();
        spec.generations = Multiplicity::Symbol(bad.into());
        let r = Model::sampled(spec, SamplingSize { minimum: 3, margin: 0 });
        assert!(matches!(r, Err(SpecError::MultiplicityName(_))), "{bad:?}: {r:?}");
    }
}

// ------------------------------------------------------------------------------ the guard

/// `delta(flav(n), flav(n))`.
fn closed_delta(n: u64, dim: usize) -> Atom {
    let a = label(&Space::Flavour { dim }, n);
    heads().delta.call((&a, &a))
}

#[test]
fn the_fingerprint_refuses_a_closed_flavour_delta() {
    let model = sampled(5, 0);
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let s = fp.samples(&["B", "B"], 3, 0).unwrap();
    let h = heads();
    let legs = h.g.call((&s.legs()[0].labels[0], &s.legs()[1].labels[0]));
    // the leg part alone is evaluated
    assert!(fp.evaluate(&legs, &s).is_ok());
    // delta(flav(a), flav(a)): refused by name
    let r = fp.evaluate(&(closed_delta(91, 5) * &legs), &s);
    assert!(matches!(r, Err(FingerprintError::NumericFlavourTrace(_))), "{r:?}");
    // a closed chain of two deltas: refused by name
    let (a, b) = (
        label(&Space::Flavour { dim: 5 }, 92),
        label(&Space::Flavour { dim: 5 }, 93),
    );
    let chain = h.delta.call((&a, &b)) * h.delta.call((&b, &a));
    let r = fp.evaluate(&(chain * &legs), &s);
    assert!(matches!(r, Err(FingerprintError::NumericFlavourTrace(_))), "{r:?}");
    // the numeric control: three generations give 3 times the leg value
    let sm = Model::builtin("sm").unwrap();
    let fp3 = Fingerprinter::new(&sm, PrimeField::standard(), 4).unwrap();
    let s3 = fp3.samples(&["B", "B"], 3, 0).unwrap();
    let legs3 = h.g.call((&s3.legs()[0].labels[0], &s3.legs()[1].labels[0]));
    let base = fp3.evaluate(&legs3, &s3).unwrap();
    let traced = fp3.evaluate(&(closed_delta(91, 3) * &legs3), &s3).unwrap();
    let f = PrimeField::standard();
    assert_eq!(
        traced,
        base.iter().map(|x| f.mul(*x, 3)).collect::<Vec<_>>()
    );
}

#[test]
fn an_empty_trace_is_refused_by_name() {
    let model = sampled(5, 0);
    let empty = Structure {
        chains: vec![],
        traces: vec![vec![]],
    };
    let r = flavour_expression(&model, &empty, &[], &[]);
    assert!(matches!(r, Err(BasisError::NumericFlavourTrace(_))), "{r:?}");
    let fs = FlavourStructures::new(&model, 1).unwrap();
    let r = fs.certify(&class(&["H", "Hdag"]), std::slice::from_ref(&empty), 0, 0, &std_primes());
    assert!(matches!(r, Err(FlavourError::NumericFlavourTrace(_))), "{r:?}");
    // the numeric model writes it as a closed delta (its value is N_f there)
    let sm = Model::builtin("sm").unwrap();
    assert!(flavour_expression(&sm, &empty, &[], &[]).is_ok());
    // an open empty chain whose start and end are one label is delta(a, a)
    let a = label(&Space::Flavour { dim: 5 }, 101);
    let one_label = Structure {
        chains: vec![(0, vec![], 0)],
        traces: vec![],
    };
    let r = flavour_expression(&model, &one_label, std::slice::from_ref(&a), std::slice::from_ref(&a));
    assert!(matches!(r, Err(BasisError::NumericFlavourTrace(_))), "{r:?}");
    let b = label(&Space::Flavour { dim: 5 }, 102);
    assert!(flavour_expression(&model, &one_label, std::slice::from_ref(&a), std::slice::from_ref(&b)).is_ok());
    assert!(flavour_expression(&sm, &one_label, std::slice::from_ref(&a), std::slice::from_ref(&a)).is_ok());
}

/// `m2 H Hdag` (the oracle's text).
const MASS: &str = "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::H,hepkit_renorm::{real}::fund(hepkit_renorm_factor::{real}::W,0))\
    *hepkit_renorm::{}::occ(1,hepkit_renorm_field::{}::Hdag,hepkit_renorm::{real}::fund(hepkit_renorm_factor::{real}::W,0))\
    *hepkit_renorm_param::{real}::m2";

/// `m2 H Hdag delta(flav(n), flav(n))` as a local functional of `model`.
fn mass_term_with_closed_delta(model: &Model) -> LocalFunctional {
    let mass = LocalFunctional::from_oracle(model.fields(), MASS).unwrap();
    let expr = mass.density().expression() * closed_delta(97, model.generations());
    LocalFunctional::integrate(Density::from_expression(model.fields(), &expr).unwrap()).unwrap()
}

#[test]
fn the_exact_reduction_refuses_a_closed_flavour_delta() {
    let model = sampled(5, 0);
    let f = mass_term_with_closed_delta(&model);
    let r = functional_is_zero(&f, &model);
    assert!(matches!(r, Err(ReduceError::NumericFlavourTrace(_))), "{r:?}");
    // the numeric control reduces it (to 3 m2 H Hdag, not zero)
    let sm = Model::builtin("sm").unwrap();
    assert_eq!(functional_is_zero(&mass_term_with_closed_delta(&sm), &sm), Ok(false));
}

#[test]
fn the_group_evaluator_refuses_a_summed_flavour_label() {
    use feynkit_renorm::{fingerprint::ISign, groups::explicit::GroupEvaluator};
    let model = sampled(4, 0);
    let ev = GroupEvaluator::for_model(&model, PrimeField::standard(), ISign::Plus).unwrap();
    let r = ev.evaluate(&closed_delta(5, 4), &[]);
    assert!(matches!(r, Err(FingerprintError::NumericFlavourTrace(_))), "{r:?}");
    let r = ev.evaluate_sparse_limited(&closed_delta(5, 4), &[], 1 << 20);
    assert!(matches!(r, Err(FingerprintError::NumericFlavourTrace(_))), "{r:?}");
    let sm = Model::builtin("sm").unwrap();
    let ev3 = GroupEvaluator::for_model(&sm, PrimeField::standard(), ISign::Plus).unwrap();
    assert_eq!(ev3.evaluate(&closed_delta(5, 3), &[]).unwrap().get(&[]), 3);
}

#[test]
fn the_simplifier_leaves_a_closed_flavour_delta_of_a_symbolic_model() {
    use feynkit_renorm::groups::builders::simplifier;
    let model = sampled(4, 0);
    let d = closed_delta(6, 4);
    assert_eq!(simplifier(&model).simplify(&d), d);
    let sm = Model::builtin("sm").unwrap();
    assert_eq!(simplifier(&sm).simplify(&closed_delta(6, 3)), Atom::num(3));
}

#[test]
fn the_writer_and_the_family_sum_and_the_anomaly_weight_refuse() {
    use feynkit_renorm::{
        flavour_checks::{Bosonic, FlavourCheckError, diagonal_reduction, family_points},
        store::OrderStore,
        writer::{WriterError, WriterOptions, write_model},
    };
    let model = sampled(4, 0);
    let store = OrderStore::new("sm_ng", 1).unwrap();
    let r = write_model(&model, &store, &WriterOptions::default());
    assert!(matches!(r, Err(WriterError::NumericFlavourTrace(_))), "{:?}", r.err());
    let r = model.anomaly_contributions(&PrimeField::standard());
    assert!(matches!(r, Err(SpecError::NumericFlavourTrace(_))), "{r:?}");
    let reference = one_generation(&model).unwrap();
    // the family points refuse a symbolic model (M is no number of families)
    let r = family_points(&model, 1);
    assert!(matches!(r, Err(FlavourCheckError::NumericFlavourTrace(_))), "{:?}", r.err());
    let sm = Model::builtin("sm").unwrap();
    let point = family_points(&sm, 1).unwrap().into_iter().next().unwrap().1;
    let zero = LocalFunctional::default();
    let r = diagonal_reduction(
        &model,
        &reference,
        &zero,
        &zero,
        &point,
        Bosonic::Sum,
        4,
        4,
        0,
        0,
    );
    assert!(matches!(r, Err(FlavourCheckError::NumericFlavourTrace(_))), "{r:?}");
    // the numeric control: the anomaly of three families vanishes
    assert!(sm.anomaly_tensor(&PrimeField::standard()).unwrap().is_zero());
}

// ------------------------------------------------------------------------------ the N_g axis

#[test]
fn n_g_is_a_bounded_real_variable_outside_s0() {
    use feynkit_renorm::brst::Brst;
    let model = sampled(5, 0);
    let brst = Brst::new(&model);
    let action = brst.action().unwrap();
    // the gauge parameter (weight 0, dimension 0) fixed: the only other such variable
    let fixed = [("xi", Rational::from(1))];
    let space = ParameterSpace::new(&model, action, &fixed).unwrap();
    assert_eq!(space.names(), ["g_s", "g", "gp", "m2", "lambda", "N_g"]);
    let q = |v: &[i64]| v.iter().map(|x| Rational::from(*x)).collect::<Vec<_>>();
    assert_eq!(space.weights(), q(&[1, 1, 1, 0, 2, 0]));
    assert_eq!(space.dimensions(), q(&[0, 0, 0, 2, 0, 0]));
    let zero = Rational::from(0);
    assert!(matches!(
        space.support(&zero, &zero),
        Err(ParamsError::MultiplicityBound(_))
    ));
    for l in 0..4u32 {
        let support = space.clone().with_loop_order(l).support(&zero, &zero).unwrap();
        let want: Vec<Vec<i64>> = (0..=i64::from(l)).map(|k| vec![0, 0, 0, 0, 0, k]).collect();
        assert_eq!(support, want);
    }
    // weight 2 at two loops: g^2, g_s^2, gp^2, g g_s, ..., lambda, each times N_g^0..2
    let two = space.clone().with_loop_order(2).support(&Rational::from(2), &zero).unwrap();
    assert_eq!(two.len(), 7 * 3);
    assert!(two.iter().all(|e| e[5] <= 2));
    // fixed like any scalar parameter (the comparisons at N_g = 1 and N_g = 3)
    let all = [("xi", Rational::from(1)), ("N_g", Rational::from(3))];
    let space = ParameterSpace::new(&model, action, &all).unwrap();
    assert_eq!(space.names(), ["g_s", "g", "gp", "m2", "lambda"]);
    let n_g = Atom::var(feynkit_renorm::functional::parameter(&model, "N_g").unwrap());
    assert_eq!(space.substitute(&n_g.pow(Atom::num(2))), Atom::num(9));
    // a numeric model has no N_g
    let sm = Model::builtin("sm").unwrap();
    let brst3 = Brst::new(&sm);
    assert!(matches!(
        ParameterSpace::new(&sm, brst3.action().unwrap(), &[("N_g", Rational::from(1))]),
        Err(ParamsError::UnknownParameter(_))
    ));
}

#[test]
fn another_parameter_of_weight_zero_is_still_refused() {
    use feynkit_renorm::brst::Brst;
    let model = sampled(5, 0);
    let brst = Brst::new(&model);
    // xi (weight 0, dimension 0) free, N_g bounded: the support is refused because of xi
    let space = ParameterSpace::new(&model, brst.action().unwrap(), &[])
        .unwrap()
        .with_loop_order(2);
    assert_eq!(space.names(), ["g_s", "g", "gp", "m2", "lambda", "xi", "N_g"]);
    let zero = Rational::from(0);
    assert!(matches!(space.support(&zero, &zero), Err(ParamsError::Grading(_))));
}

#[test]
fn the_fingerprint_gives_n_g_its_own_value() {
    use feynkit_renorm::fingerprint::Value;
    let model = sampled(5, 0);
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap();
    let v = fp.scalar_value("N_g").unwrap();
    assert_ne!(v, 5);
    let fixed = fp
        .with_values([("N_g", Value::Scalar(Rational::from(3)))])
        .unwrap();
    assert_eq!(fixed.scalar_value("N_g").unwrap(), 3);
    let sm = Model::builtin("sm").unwrap();
    assert!(Fingerprinter::new(&sm, PrimeField::standard(), 4).unwrap().scalar_value("N_g").is_err());
}

// ------------------------------------------------------------------------------ the rank certificate

/// The six structures of the 2x2 identity `XY + YX - Tr(X) Y - Tr(Y) X - Tr(XY) + Tr(X) Tr(Y) = 0`
/// with `X = y_u y_u^dag`, `Y = y_d y_d^dag` on the chain of `Qbar ... Q`.
fn cayley_hamilton_2x2() -> Vec<Structure> {
    let (x, y) = (square("y_u"), square("y_d"));
    let chain = |w: Vec<Letter>| vec![(0usize, w, 0usize)];
    let cat = |a: &[Letter], b: &[Letter]| [a, b].concat();
    vec![
        Structure { chains: chain(cat(&x, &y)), traces: vec![] },
        Structure { chains: chain(cat(&y, &x)), traces: vec![] },
        Structure { chains: chain(y.clone()), traces: vec![x.clone()] },
        Structure { chains: chain(x.clone()), traces: vec![y.clone()] },
        Structure { chains: chain(vec![]), traces: vec![cat(&y, &x)] },
        Structure { chains: chain(vec![]), traces: vec![y.clone(), x.clone()] },
    ]
}

#[test]
fn a_trace_identity_at_a_small_size_is_refused_by_the_certificate() {
    let qq = class(&["Q", "Qbar"]);
    let m2 = sampled(2, 0);
    let fs = FlavourStructures::new(&m2, 2).unwrap();
    // the certificate refuses the size by the bound first (the words need M >= 5)
    let r = fs.certify(&qq, &cayley_hamilton_2x2(), 4, 0, &std_primes());
    assert!(
        matches!(r, Err(FlavourError::SamplingTooSmall { needed: 5, minimum: 2, .. })),
        "{r:?}"
    );
    // the rank route alone sees the 2x2 identity
    let r = fs.certify_unchecked(&qq, &cayley_hamilton_2x2(), 4, 0, &std_primes());
    assert!(
        matches!(r, Err(FlavourError::RankDeficient { expected: 6, first: 5, second: 5, sampling: 2, .. })),
        "{r:?}"
    );
    // with the N_g axis the deficiency is per power
    let r = fs.certify_unchecked(&qq, &cayley_hamilton_2x2(), 4, 2, &std_primes());
    assert!(matches!(r, Err(FlavourError::RankDeficient { expected: 18, first: 15, .. })), "{r:?}");
    // the same structures at the derived size are independent, with and without N_g
    let m5 = sampled(5, 0);
    let fs = FlavourStructures::new(&m5, 2).unwrap();
    assert_eq!(fs.certify(&qq, &cayley_hamilton_2x2(), 4, 0, &std_primes()).unwrap(), 6);
    assert_eq!(fs.certify(&qq, &cayley_hamilton_2x2(), 4, 2, &std_primes()).unwrap(), 18);
}

/// the certificate runs the bound check. Words that need M >= 5 (`XY` of the 2x2 identity, and
/// every degree-4 structure of `Q Qbar` at two loops) are refused at M = 2 and M = 4 although they
/// happen to be independent there; a declared minimum below two is refused by `Model::sampled` even
/// when a margin would lift the size above it, and so is an overflow.
#[test]
fn the_certificate_refuses_a_size_below_the_need_and_the_model_a_minimum_below_two() {
    use feynkit_renorm::classes::Q;
    let qq = class(&["Q", "Qbar"]);
    let xy = cayley_hamilton_2x2()[0].clone();
    assert_eq!(FlavourStructures::needed_sampling(&xy), 5);
    let all: Vec<Structure> = FlavourStructures::new(&sampled(5, 0), 2)
        .unwrap()
        .by_degree(&qq, Q::int(0))
        .unwrap()
        .into_iter()
        .filter(|(d, _)| *d == 4)
        .flat_map(|(_, v)| v)
        .collect();
    assert!(!all.is_empty());
    for m in [2, 4] {
        let fs = FlavourStructures::new(&sampled(m, 0), 2).unwrap();
        for set in [std::slice::from_ref(&xy), &all[..]] {
            for ng in [0, 2] {
                let r = fs.certify(&qq, set, 4, ng, &std_primes());
                assert!(
                    matches!(&r, Err(FlavourError::SamplingTooSmall { needed: 5, minimum, .. }) if *minimum == m),
                    "M = {m}: {r:?}"
                );
            }
        }
        // the rank alone would have passed: the bound is what refuses
        assert!(fs.certify_unchecked(&qq, std::slice::from_ref(&xy), 4, 2, &std_primes()).is_ok());
    }
    let spec = Model::builtin_spec("sm_ng").unwrap();
    for (minimum, margin) in [(0, 5), (1, 4), (0, 0), (1, 0)] {
        let r = Model::sampled(spec.clone(), SamplingSize { minimum, margin });
        assert!(
            matches!(&r, Err(SpecError::SamplingSize { minimum: m, .. }) if *m == minimum),
            "{minimum} + {margin}: {r:?}"
        );
    }
    let r = Model::sampled(spec, SamplingSize { minimum: 2, margin: usize::MAX });
    assert!(matches!(r, Err(SpecError::SamplingSize { .. })), "{r:?}");
}

/// `by_degree` of a symbolic model certifies every degree with the powers `N_g^0 .. N_g^l` of its
/// loop order on the certificate's fields. Over GF(3), `N_g^3 = N_g`: at loop order 3 the trivial
/// structure of `H Hdag` times `N_g^0..3` cannot have rank 4, and `by_degree` must refuse it (it
/// kills the mutants "no certificate in by_degree" and "ng_degree 0 in by_degree"); the default
/// fields certify the same class; one prime twice is refused.
#[test]
fn by_degree_certifies_the_n_g_powers_on_the_fields_it_is_given() {
    use feynkit_renorm::classes::Q;
    let hh = class(&["H", "Hdag"]);
    let model = sampled(6, 0);
    let fs = FlavourStructures::new(&model, 3).unwrap();
    assert_eq!(fs.certificate_fields()[0].p(), PrimeField::standard().p());
    let ok = fs.by_degree(&hh, Q::int(0)).unwrap();
    assert!(ok.iter().map(|(_, v)| v.len()).sum::<usize>() > 10);
    let gf3 = FlavourStructures::new(&model, 3)
        .unwrap()
        .with_certificate_fields(PrimeField::new(3).unwrap(), PrimeField::standard());
    let r = gf3.by_degree(&hh, Q::int(0));
    assert!(
        matches!(&r, Err(FlavourError::RankDeficient { degree: 0, expected: 4, first, second: 4, .. }) if *first < 4),
        "{:?}",
        r.as_ref().err()
    );
    let same = FlavourStructures::new(&model, 3)
        .unwrap()
        .with_certificate_fields(PrimeField::standard(), PrimeField::standard());
    let r = same.by_degree(&hh, Q::int(0));
    assert!(matches!(&r, Err(FlavourError::CertificatePrimes(_))), "{:?}", r.as_ref().err());
}

#[test]
fn duplicate_columns_are_refused_by_the_certificate() {
    let model = sampled(5, 0);
    let fs = FlavourStructures::new(&model, 1).unwrap();
    let qq = class(&["Q", "Qbar"]);
    let x = Structure { chains: vec![(0, square("y_u"), 0)], traces: vec![] };
    assert_eq!(fs.certify(&qq, std::slice::from_ref(&x), 2, 1, &std_primes()).unwrap(), 2);
    let r = fs.certify(&qq, &[x.clone(), x], 2, 1, &std_primes());
    assert!(
        matches!(r, Err(FlavourError::RankDeficient { expected: 4, first: 2, second: 2, .. })),
        "{r:?}"
    );
}

#[test]
fn a_declared_minimum_below_the_weight_is_refused_first() {
    let qq = class(&["Q", "Qbar"]);
    // order 2, two legs: words of up to 4 letters on one chain need M >= 5; the minimum 3 is
    // refused although the size 3 + 10 would separate them
    let model = sampled(3, 10);
    let fs = FlavourStructures::new(&model, 2).unwrap();
    let r = fs.by_degree(&qq, feynkit_renorm::classes::Q::int(0));
    assert!(
        matches!(&r, Err(FlavourError::SamplingTooSmall { needed: 5, minimum: 3, .. })),
        "{:?}",
        r.as_ref().err()
    );
    // the derived minimum is accepted and every structure is kept
    let minimum = sampling_minimum(&model, 2, std::slice::from_ref(&qq)).unwrap();
    assert_eq!(minimum, 5);
    let fs = FlavourStructures::new(&sampled(minimum, 0), 2).unwrap();
    let by_degree = fs.by_degree(&qq, feynkit_renorm::classes::Q::int(0)).unwrap();
    let all: usize = by_degree.iter().map(|(_, v)| v.len()).sum();
    assert!(all >= cayley_hamilton_2x2().len());
}

/// The minimum of an order step is taken over the model's own enumeration of ghost numbers 0, 1 and
/// 2 (the Wess-Zumino image): at two loops the fit classes alone give 7, the ghost-2 classes 8 (`H
/// H H H gh gh` and `Q Ubar H gh gh`), and a certificate of a ghost-2 structure at the fit classes'
/// minimum is refused. The class counts are those of the fits' enumeration
/// (`orders::model_fit_classes`); a numeric model is refused.
#[test]
fn the_sampling_minimum_of_a_step_takes_the_wess_zumino_classes() {
    use feynkit_renorm::{classes::step_sampling_minimum, orders::model_fit_classes};
    let model = sampled(2, 0);
    let per = |l: u32| -> (Vec<(i32, usize)>, usize) {
        let step = step_sampling_minimum(&model, l).unwrap();
        assert_eq!(step.loop_order, l);
        for g in &step.per_ghost {
            assert_eq!(g.classes, model_fit_classes(&model, g.ghost_number).unwrap().len());
        }
        (step.per_ghost.iter().map(|g| (g.ghost_number, g.minimum)).collect(), step.minimum)
    };
    assert_eq!(per(1), (vec![(0, 4), (1, 5), (2, 6)], 6));
    assert_eq!(per(2), (vec![(0, 6), (1, 7), (2, 8)], 8));
    // the two ghost-2 classes that need 8 at two loops are in the enumeration
    let g2 = model_fit_classes(&model, 2).unwrap();
    for c in [class(&["H", "H", "Hdag", "Hdag", "gh_B", "gh_W"]), class(&["Q", "Ubar", "H", "gh_B", "gh_W"])] {
        let have = g2.iter().any(|x| {
            let (mut a, mut b) = (x.clone(), c.clone());
            a.sort();
            b.sort();
            a == b
        });
        assert!(have, "{c:?} not among the ghost-2 classes");
    }
    // the structures of both classes (grade 2 - n) are refused at the fit classes' minimum 7,
    // and certified at the step's minimum 8 (words of weight 7 on one chain, traces of weight 8)
    for (legs, top) in [
        (class(&["Q", "Ubar", "H", "gh_B", "gh_W"]), 7usize),
        (class(&["H", "H", "Hdag", "Hdag", "gh_B", "gh_W"]), 8),
    ] {
        let grade = feynkit_renorm::classes::Q::int(2 - legs.len() as i128);
        let low = FlavourStructures::new(&sampled(7, 2), 2).unwrap().by_degree(&legs, grade);
        assert!(
            matches!(&low, Err(FlavourError::SamplingTooSmall { needed: 8, minimum: 7, .. })),
            "{legs:?}: {:?}",
            low.as_ref().err()
        );
        let at = FlavourStructures::new(&sampled(8, 0), 2).unwrap().by_degree(&legs, grade).unwrap();
        assert_eq!(at.iter().map(|(d, _)| *d).max(), Some(top), "{legs:?}");
    }
    let numeric = Model::builtin("sm_one_family").unwrap();
    let r = step_sampling_minimum(&numeric, 2);
    assert!(
        matches!(r, Err(feynkit_renorm::classes::ClassError::Flavour(FlavourError::NotSymbolic(_)))),
        "{r:?}"
    );
}

/// `sampling_minimum` counts the empty class as a pure trace sector of weight `2l` (its structures,
/// `by_degree(&[], 0)`, then certify at the minimum), refuses a field the model does not have and a
/// numeric model (one generation has no flavour slot and would undercount), and does not depend on
/// the size of the model it is given.
#[test]
fn the_sampling_minimum_is_the_need_and_refuses_what_it_cannot_count() {
    use feynkit_renorm::{classes::Q, flavour::FlavourError};
    let qu = class(&["Q", "Ubar", "H"]);
    for l in [1u32, 2] {
        let at2 = sampling_minimum(&sampled(2, 0), l, &[vec![]]).unwrap();
        let at9 = sampling_minimum(&sampled(7, 2), l, &[vec![]]).unwrap();
        let want = (2 * l as usize).max(2);
        assert_eq!((at2, at9), (want, want));
        let fs = FlavourStructures::new(&sampled(at2, 0), l).unwrap();
        assert!(fs.by_degree(&[], Q::int(0)).is_ok(), "l = {l}");
        assert_eq!(
            sampling_minimum(&sampled(2, 0), l, std::slice::from_ref(&qu)).unwrap(),
            sampling_minimum(&sampled(9, 0), l, std::slice::from_ref(&qu)).unwrap()
        );
    }
    let typo = class(&["Q", "Ubar_TYPO", "H"]);
    let r = sampling_minimum(&sampled(2, 0), 1, std::slice::from_ref(&typo));
    assert!(matches!(&r, Err(FlavourError::UnknownField { field, .. }) if field == "Ubar_TYPO"), "{r:?}");
    for numeric in [
        one_generation(&sampled(2, 0)).unwrap(),
        Model::builtin("sm_one_family").unwrap(),
        Model::builtin("sm").unwrap(),
    ] {
        let r = sampling_minimum(&numeric, 1, std::slice::from_ref(&qu));
        assert!(matches!(r, Err(FlavourError::NotSymbolic(_))), "{r:?}");
    }
}

/// The structures of `Q Ubar H` at one loop are those of the three-family port (six: the
/// count measured by the design on `sm_counterterm_Q`), each kept and certified.
#[test]
fn the_order_one_structures_of_q_ubar_h_are_the_three_family_ones() {
    use feynkit_renorm::classes::Q;
    let qu = class(&["Q", "Ubar", "H"]);
    let sm = Model::builtin("sm").unwrap();
    let three = FlavourStructures::new(&sm, 1)
        .unwrap()
        .by_degree(&qu, Q::int(-1))
        .unwrap();
    let model = sampled(sampling_minimum(&sampled(2, 0), 1, std::slice::from_ref(&qu)).unwrap(), 0);
    let symbolic = FlavourStructures::new(&model, 1)
        .unwrap()
        .by_degree(&qu, Q::int(-1))
        .unwrap();
    assert_eq!(symbolic, three);
    assert_eq!(symbolic.iter().map(|(_, v)| v.len()).sum::<usize>(), 6);
}

/// `M = w_max` is not a plant. On the typed Standard-Model letters a closed word has at least two
/// letters, so the first relation needs more than `w_max` of them: the structures of `Q Qbar` at
/// two loops (w_max = 4) are independent at M = 4.
#[test]
fn the_size_w_max_separates_the_typed_words_of_q_qbar_at_two_loops() {
    use feynkit_renorm::classes::Q;
    let qq = class(&["Q", "Qbar"]);
    let model = sampled(5, 0);
    let all: Vec<Structure> = FlavourStructures::new(&model, 2)
        .unwrap()
        .by_degree(&qq, Q::int(0))
        .unwrap()
        .into_iter()
        .flat_map(|(_, v)| v)
        .collect();
    let at_w_max = FlavourStructures::new(&sampled(4, 0), 2).unwrap();
    // the rank route alone; the certificate itself refuses M = 4 by the bound (need 5)
    assert_eq!(at_w_max.certify_unchecked(&qq, &all, 4, 0, &std_primes()).unwrap(), all.len());
    assert!(matches!(
        at_w_max.certify(&qq, &all, 4, 0, &std_primes()),
        Err(FlavourError::SamplingTooSmall { needed: 5, minimum: 4, .. })
    ));
}

// --------------------------------------------------------------------- the fingerprinter's fields

/// The coefficients `(c0, c1, c2)` of `p(t) = c0 + c1 t + c2 t^2` from `p(0), p(1), p(2)`.
fn quadratic(f: &PrimeField, p: [&[u64]; 3]) -> [Vec<u64>; 3] {
    let half = f.inv(2).unwrap();
    let c2: Vec<u64> = (0..p[0].len())
        .map(|k| f.mul(half, f.sub(f.add(p[2][k], p[0][k]), f.mul(2, p[1][k]))))
        .collect();
    let c1: Vec<u64> = (0..p[0].len())
        .map(|k| f.sub(f.sub(p[1][k], p[0][k]), c2[k]))
        .collect();
    [p[0].to_vec(), c1, c2]
}

/// `N_g` in the parameter point of the fingerprinter is one independent scalar, never the
/// sampling size: at M = 5 and M' = 7 (both at least the minimum 4 of `Q Ubar H` at one loop)
/// its sampled value is the same and neither size, and the polynomial in `N_g` read off the
/// values at `N_g = 0, 1, 2` is the same: `(N_g^2 + 3 N_g) m2 H Hdag` gives `(0, 3 b, b)` with
/// `b` the fingerprint of `m2 H Hdag` at both sizes; `N_g` times the flavoured element
/// `[y_u^dag]_(0,0) Tr(y_d y_d^dag)` of the three-family basis gives `(0, w_M, 0)` with `w_M` that
/// element's fingerprint at the size M.
#[test]
fn n_g_in_the_fingerprint_is_independent_of_the_sampling_size() {
    use feynkit_renorm::fingerprint::Value;
    let f = PrimeField::standard();
    let doc = support::json("bases/sm_counterterm_Q.json.gz");
    let element = doc["elements"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["name"] == "Q380[Q Ubar H]{[y_u^dag]_(0,0) Tr(y_d y_d^dag)}")
        .unwrap();
    let mut scalars = Vec::new();
    let mut polynomials = Vec::new();
    for (model, size) in [(sampled(5, 0), 5u64), (sampled(5, 2), 7)] {
        assert_eq!(model.generations() as u64, size);
        let fields = model.fields();
        let n_g = Atom::var(feynkit_renorm::functional::parameter(&model, "N_g").unwrap());
        let times = |g: &LocalFunctional, c: &Atom| {
            let expr = g.density().expression() * c;
            LocalFunctional::integrate(Density::from_expression(fields, &expr).unwrap()).unwrap()
        };
        let mass = LocalFunctional::from_oracle(fields, MASS).unwrap();
        let word = LocalFunctional::from_oracle(fields, element["density"].as_str().unwrap()).unwrap();
        let scalar = times(&mass, &(&n_g * &n_g + Atom::num(3) * &n_g));
        let flavoured = times(&word, &n_g);
        let fp = Fingerprinter::new(&model, f.clone(), 4).unwrap();
        let value = fp.scalar_value("N_g").unwrap();
        assert!(value != size, "N_g took the sampling size");
        scalars.push(value);
        let at = |t: i64, g: &LocalFunctional, s: &feynkit_renorm::fingerprint::Samples| {
            fp.with_values([("N_g", Value::Scalar(Rational::from(t)))])
                .unwrap()
                .functional(g, s)
                .unwrap()
        };
        let sh = fp.samples(&["H", "Hdag"], 4, 0).unwrap();
        let p = [at(0, &scalar, &sh), at(1, &scalar, &sh), at(2, &scalar, &sh)];
        let [c0, c1, c2] = quadratic(&f, [&p[0], &p[1], &p[2]]);
        let b = fp.functional(&mass, &sh).unwrap();
        assert!(b.iter().any(|x| *x != 0));
        assert!(c0.iter().all(|x| *x == 0));
        assert_eq!(c1, b.iter().map(|x| f.mul(*x, 3)).collect::<Vec<_>>());
        assert_eq!(c2, b);
        // the sampled N_g: the value of the same polynomial
        let sampled_value = fp.functional(&scalar, &sh).unwrap();
        let n = value % f.p();
        let want: Vec<u64> = b.iter().map(|x| f.mul(*x, f.add(f.mul(n, n), f.mul(3, n)))).collect();
        assert_eq!(sampled_value, want);
        polynomials.push([c0, c1, c2]);
        let sq = fp.samples(&["Q", "Ubar", "H"], 4, 0).unwrap();
        let p = [at(0, &flavoured, &sq), at(1, &flavoured, &sq), at(2, &flavoured, &sq)];
        let [d0, d1, d2] = quadratic(&f, [&p[0], &p[1], &p[2]]);
        let w = fp.functional(&word, &sq).unwrap();
        assert!(w.iter().any(|x| *x != 0));
        assert!(d0.iter().all(|x| *x == 0) && d2.iter().all(|x| *x == 0));
        assert_eq!(d1, w);
    }
    assert_eq!(scalars[0], scalars[1], "one N_g at both sampling sizes");
    assert_eq!(polynomials[0], polynomials[1], "the same polynomial in N_g at both sizes");
}

/// The plant: the one place where the fingerprinter would put the sampling size in the place of
/// `N_g`, the trace of the identity of the flavour space (`m2 H Hdag delta(flav(a), flav(a))`), is
/// refused by name; the same term with the symbol `N_g` is evaluated with `N_g`'s own value.
#[test]
fn the_sampling_size_never_stands_for_n_g() {
    let f = PrimeField::standard();
    let model = sampled(5, 0);
    let fp = Fingerprinter::new(&model, f.clone(), 4).unwrap();
    let s = fp.samples(&["H", "Hdag"], 3, 0).unwrap();
    let r = fp.functional(&mass_term_with_closed_delta(&model), &s);
    assert!(matches!(r, Err(FingerprintError::NumericFlavourTrace(_))), "{r:?}");
    let fields = model.fields();
    let mass = LocalFunctional::from_oracle(fields, MASS).unwrap();
    let n_g = Atom::var(feynkit_renorm::functional::parameter(&model, "N_g").unwrap());
    let expr = mass.density().expression() * &n_g;
    let symbolic = LocalFunctional::integrate(Density::from_expression(fields, &expr).unwrap()).unwrap();
    let n = fp.scalar_value("N_g").unwrap();
    let b = fp.functional(&mass, &s).unwrap();
    assert_eq!(
        fp.functional(&symbolic, &s).unwrap(),
        b.iter().map(|x| f.mul(*x, n)).collect::<Vec<_>>()
    );
}

// ------------------------------------------------------------------------------ the all-order basis

/// The all-order basis of `sm_ng` (built on `one_generation(sm_ng)`, complex
/// Yukawa scalars) against the one-family fixtures. The same span with the same names: every
/// element pins to the oracle's by exact value, the names come in the canonical order. The
/// records differ in exactly one field: `flavour_legs`, which `all_order_basis` takes from the
/// model it is given (the flavoured legs of the class, start legs then end legs; empty for
/// `sm_one_family`); with that field cleared the manifest hash is the one-family one.
fn one_generation_all_order(g: i32) {
    use feynkit_renorm::flavour::{Role, flavour_role};
    use feynkit_renorm::bases::all_order_basis;
    use sha2::{Digest, Sha256};
    let model = sampled(5, 0);
    let free = one_generation(&model).unwrap();
    assert_eq!(free.generations(), 1);
    let mut basis = all_order_basis(&model, g).unwrap();
    let doc = support::json(&format!("bases/sm_one_family_all_order_g{g}.json.gz"));
    let oracle: Vec<(String, String, LocalFunctional)> = doc["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| {
            (
                e["name"].as_str().unwrap().to_owned(),
                e["digest"].as_str().unwrap().to_owned(),
                LocalFunctional::from_oracle(free.fields(), e["density"].as_str().unwrap())
                    .unwrap(),
            )
        })
        .collect();
    let golden = support::json("golden/all_order_manifest_sm_one_family.json");
    let manifest = &golden[format!("ghost_{g}")];
    let want: Vec<String> = manifest["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p[0].as_str().unwrap().to_owned())
        .collect();
    assert_eq!(basis.len(), want.len(), "ghost {g}: elements");
    basis.pin(&free, &oracle).unwrap();
    assert_eq!(basis.names(), want, "ghost {g}: names");
    let mut with_legs = 0usize;
    for e in &basis.elements {
        let legs: Vec<String> = [Role::Start, Role::End]
            .into_iter()
            .flat_map(|r| {
                e.leg_class
                    .iter()
                    .filter(|n| flavour_role(&model, n) == Some(r))
                    .cloned()
                    .collect::<Vec<_>>()
            })
            .collect();
        assert_eq!(e.flavour_legs, legs, "ghost {g}: {}", e.name);
        with_legs += usize::from(!legs.is_empty());
    }
    assert!(with_legs > 0, "ghost {g}: no element with flavour legs");
    eprintln!("ghost {g}: {} elements, {with_legs} with flavour legs", basis.len());
    for e in &mut basis.elements {
        e.flavour_legs.clear();
    }
    let hash: String = Sha256::digest(basis.manifest_text().as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(
        hash,
        manifest["hash"].as_str().unwrap(),
        "ghost {g}: manifest hash without flavour_legs"
    );
}

#[test]
fn one_generation_of_sm_ng_has_the_one_family_all_order_basis_g0() {
    one_generation_all_order(0);
}

#[test]
fn one_generation_of_sm_ng_has_the_one_family_all_order_basis_g1() {
    one_generation_all_order(1);
}
