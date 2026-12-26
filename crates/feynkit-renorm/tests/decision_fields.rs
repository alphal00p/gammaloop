//! Every zero decision of the crate that is not exact algebra takes its fields from ONE function
//! (`exact::decision_fields`: the standard pair and two primes the engine's reconstruction cannot have used). A value
//! that is a non-zero multiple of the two standard primes (what a wrong reconstruction in the engine's primes leaves)
//! is NOT called zero: the standard and the independent pair disagree and the decision is refused by the name
//! `FieldsDisagree`. TESTED HERE on these routes: the recorded zero decision (`certified_zero`, `zero_in_check`), the
//! group step of the exact reduction (`dirac_basis::vanishes_modulo_group`), a construction (`zero_in_construction`,
//! `brst::vanishes`: refused, never kept as "not zero") and the one combination `exact::decide_in_fields`. NOT tested
//! here with a multiple of p1 p2 (they combine through `fields_verdict` or `decide_in_fields`, whose refusals are
//! tested here, but no test reaches them with such a value): the key tests' dimension rule, the pole identity, C9,
//! the support check, the writer's zero tests, the multiplet checks M1 to M4, the value checks of the index block,
//! the explicit check of `rules_min`. A mutant of the one function that drops the independent fields is killed here
//! (`exact::decision_fields` returning the standard primes again).

use feynkit_renorm::dirac_basis::{C, Coordinates, Key, Poly, ReduceError, Whole, vanishes_modulo_group};
use feynkit_renorm::exact::{
    FieldRole, FieldsRefusal, PrimeField, PrimeSequence, RECONSTRUCTION_PRIMES, decide_in_fields, decision_fields,
    fields_verdict,
};
use feynkit_renorm::functional::LocalFunctional;
use feynkit_renorm::orders::{
    ConstructionZero, OrderError, certified_zero, fields_refusals, zero_in_check, zero_in_construction,
};
use feynkit_renorm::spec::Model;

/// p1 p2 of the two standard primes (fits an `i64`).
fn p1p2() -> i64 {
    let p = PrimeField::standard().p() as i128 * PrimeField::second().p() as i128;
    i64::try_from(p).expect("p1 p2 < 2^63")
}

/// The ghost monomial of the zero test's documentation, times `c`.
fn ghost_times(model: &Model, c: &str) -> LocalFunctional {
    LocalFunctional::from_oracle(
        model.fields(),
        &format!("{c}*hepkit_renorm::{{}}::occ(0,hepkit_renorm_field::{{}}::gh_B)"),
    )
    .unwrap()
}

#[test]
fn the_one_function_yields_the_standard_pair_and_two_independent_fields() {
    let f = decision_fields();
    assert_eq!(f[0].field, PrimeField::standard());
    assert_eq!(f[1].field, PrimeField::second());
    assert_eq!(f[0].role, FieldRole::Standard);
    assert_eq!(f[1].role, FieldRole::Standard);
    let head: Vec<u64> = PrimeSequence::standard().take(RECONSTRUCTION_PRIMES).map(|x| x.p()).collect();
    let independent: Vec<u64> =
        f.iter().filter(|x| x.role == FieldRole::Independent).map(|x| x.field.p()).collect();
    assert!(independent.len() >= 2, "{independent:?}");
    for p in &independent {
        assert!(!head.contains(p), "the independent field {p} is one of the first {RECONSTRUCTION_PRIMES}");
    }
    let mut all: Vec<u64> = f.iter().map(|x| x.field.p()).collect();
    all.sort_unstable();
    all.dedup();
    assert_eq!(all.len(), f.len(), "the fields are distinct");
    // the engine's projection reconstructs within the first RECONSTRUCTION_PRIMES primes
    const { assert!(feynkit_renorm::networks::project::MAX_PRIMES <= RECONSTRUCTION_PRIMES) };
    // the same pair as the comparison tool cmp2 (the ninth and tenth primes of the sequence)
    let mut seq = PrimeSequence::standard().skip(8);
    assert_eq!(independent, vec![seq.next().unwrap().p(), seq.next().unwrap().p()]);
}

#[test]
fn the_verdict_needs_every_field_and_names_each_disagreement() {
    assert_eq!(fields_verdict(&[true; 4]), Ok(true));
    assert_eq!(fields_verdict(&[false; 4]), Ok(false));
    assert!(matches!(
        fields_verdict(&[true, true, false, false]),
        Err(FieldsRefusal::FieldsDisagree { standard: "zero", independent: "non-zero", .. })
    ));
    assert!(matches!(
        fields_verdict(&[false, false, true, true]),
        Err(FieldsRefusal::FieldsDisagree { standard: "non-zero", independent: "zero", .. })
    ));
    assert!(matches!(fields_verdict(&[true, false, true, true]), Err(FieldsRefusal::StandardPairDisagree(_))));
    assert!(matches!(fields_verdict(&[true, true, true, false]), Err(FieldsRefusal::IndependentPairDisagree(_))));
    assert!(matches!(fields_verdict(&[true, true]), Err(FieldsRefusal::Count { got: 2, want: 4 })));
    let e = fields_verdict(&[true, true, false, false]).unwrap_err().to_string();
    assert!(e.starts_with("FieldsDisagree:"), "{e}");
}

/// THE TEST OF THE ORDER: a coefficient that is a non-zero multiple of p1 p2 is not called zero by the crate's
/// one zero decision; it is refused as `FieldsDisagree`, through every route of it. Controls: the same monomial
/// with coefficient 1 is non-zero, with coefficient 0 zero.
#[test]
fn a_multiple_of_the_standard_primes_is_refused_by_name_never_called_zero() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = ghost_times(&model, &p1p2().to_string());
    assert!(!f.is_zero());
    let before = fields_refusals().len();
    match certified_zero(&model, &f) {
        Err(OrderError::Fields { refusal: FieldsRefusal::FieldsDisagree { standard, independent, .. }, .. }) => {
            assert_eq!((standard, independent), ("zero", "non-zero"));
        }
        other => panic!("a multiple of p1 p2 was not refused as FieldsDisagree: {other:?}"),
    }
    assert!(fields_refusals().len() > before, "the refusal is recorded for the run report");
    let e = zero_in_check(&model, &f, &[], "C-test").unwrap_err().to_string();
    assert!(e.contains("FieldsDisagree"), "{e}");
    // 3 p1 p2 and -p1 p2: the same
    let p = i128::from(p1p2());
    for c in [(3 * p).to_string(), (-p).to_string()] {
        assert!(
            matches!(
                certified_zero(&model, &ghost_times(&model, &c)),
                Err(OrderError::Fields { refusal: FieldsRefusal::FieldsDisagree { .. }, .. })
            ),
            "{c}"
        );
    }
    // controls
    assert!(!certified_zero(&model, &ghost_times(&model, "1")).unwrap().zero());
    assert!(certified_zero(&model, &LocalFunctional::default()).unwrap().zero());
}

/// The group step: coordinates whose only coefficient is p1 p2 (exact, non-zero) on a group structure that is not
/// zero are refused as `FieldsDisagree` (the step evaluates in every field of the one function); the coefficient 1
/// is non-zero (control).
#[test]
fn the_group_step_refuses_a_multiple_of_the_standard_primes() {
    use feynkit_renorm::{
        fields::Space as L,
        functional::{heads, label},
    };
    use symbolica::atom::{Atom, AtomCore};
    let model = Model::builtin("sm_one_family").unwrap();
    let h = heads();
    let adj = |n| label(&L::Adjoint { factor: "G".into(), dim: 8 }, n);
    let fund = |n| label(&L::Fundamental { factor: "G".into(), dim: 3 }, n);
    let (a, b, i, j, k) = (adj(0), adj(1), fund(0), fund(1), fund(2));
    let t = |x: &Atom, y: &Atom, z: &Atom| h.t.call((x, y, z));
    let coords = |x: C| {
        let key = Key {
            lines: vec![],
            barred: vec![],
            hatted: vec![],
            whole: [t(&a, &i, &k), t(&b, &k, &j)]
                .iter()
                .map(|f| Whole::Opaque(f.to_canonical_string()))
                .collect(),
        };
        let mut out = Coordinates::default();
        out.0.insert(key, Poly::constant(x));
        out
    };
    assert!(!vanishes_modulo_group(&coords(C::int(1)), &model).unwrap());
    match vanishes_modulo_group(&coords(C::int(p1p2())), &model) {
        Err(ReduceError::Fields(FieldsRefusal::FieldsDisagree { standard, independent, .. })) => {
            assert_eq!((standard, independent), ("zero", "non-zero"));
        }
        other => panic!("the group step did not refuse a multiple of p1 p2: {other:?}"),
    }
}

/// A construction (pruning, `brst::vanishes`): a multiple of p1 p2 is refused by name, never kept as "not zero" and
/// never dropped as zero; the coefficient 1 is non-zero (control).
#[test]
fn a_construction_refuses_a_multiple_of_the_standard_primes() {
    let model = Model::builtin("sm_one_family").unwrap();
    let f = ghost_times(&model, &p1p2().to_string());
    match zero_in_construction(&model, &f, "the test") {
        ConstructionZero::FieldsRefused(r) => assert!(r.contains("FieldsDisagree"), "{r}"),
        other => panic!("a multiple of p1 p2 was not refused by the construction: {other:?}"),
    }
    let e = feynkit_renorm::brst::vanishes(&model, &f).unwrap_err().to_string();
    assert!(e.contains("FieldsDisagree"), "{e}");
    assert!(matches!(
        zero_in_construction(&model, &ghost_times(&model, "1"), "the control"),
        ConstructionZero::NonZero(_)
    ));
    assert!(!feynkit_renorm::brst::vanishes(&model, &ghost_times(&model, "1")).unwrap());
}

/// The one combination of a decision's outcomes, `exact::decide_in_fields`: "not zero" in the first field is final
/// (one evaluation); "zero" there evaluates every field once and in order, the outcomes combined by `fields_verdict`;
/// a multiple of p1 p2 refused by name; an error of a field returned.
#[test]
fn the_one_combination_evaluates_every_field_and_refuses_a_multiple_of_the_standard_primes() {
    let p = u128::from(PrimeField::standard().p()) * u128::from(PrimeField::second().p());
    let seen = std::cell::RefCell::new(Vec::new());
    let zero_mod = |x: u128| {
        let seen = &seen;
        move |i: usize, f: &PrimeField| {
            seen.borrow_mut().push((i, f.p()));
            Ok::<bool, String>(x.is_multiple_of(u128::from(f.p())))
        }
    };
    assert_eq!(decide_in_fields(zero_mod(0), |r| r.to_string()), Ok(true));
    let fields: Vec<(usize, u64)> = decision_fields().iter().enumerate().map(|(i, f)| (i, f.field.p())).collect();
    assert_eq!(*seen.borrow(), fields, "every field once, in order");
    seen.borrow_mut().clear();
    assert_eq!(decide_in_fields(zero_mod(1), |r| r.to_string()), Ok(false));
    assert_eq!(seen.borrow().len(), 1, "not zero in the first field is final");
    // a multiple of the second prime only: not zero (it is not zero modulo the first), never refused
    let p2 = u128::from(PrimeField::second().p());
    assert_eq!(decide_in_fields(zero_mod(p2), |r| r.to_string()), Ok(false));
    for x in [p, 3 * p] {
        let e = decide_in_fields(zero_mod(x), |r| r.to_string()).unwrap_err();
        assert!(e.starts_with("FieldsDisagree:"), "{e}");
    }
    let e = decide_in_fields(|i, _| if i == 2 { Err("field 2".to_owned()) } else { Ok(true) }, |r| r.to_string());
    assert_eq!(e, Err("field 2".to_owned()));
}
