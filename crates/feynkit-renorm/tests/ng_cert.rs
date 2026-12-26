//! The zero and equality decisions at the boundaries of the `sm_ng` path (`feynkit_renorm::ng_cert`). Every
//! boundary decides in the standard pair AND the independent pair of `exact::decision_fields`; the plants are
//! refused BY NAME at the boundary itself: a residual divisible by the standard pair `p1 p2` (zero there, not in
//! the independent pair) is `FieldsDisagree`; a producer field equal to an independent field is `FieldsOverlap`;
//! a symbolic model's fit without its verification is `EvidenceMissing`. Every decision reaches the record hook
//! (`ng_cert::record_hook`, where `gamma5-zero-cert/2` writer is called once it exists), counted per boundary and
//! outcome. Each plant has a control. (The restoring solve's plants are in `tests/ng_restoring.rs`.)

/// The closed list of boundaries and their stable names.
#[test]
fn the_boundaries_have_stable_distinct_names() {
    use feynkit_renorm::ng_cert::Boundary;
    let names: std::collections::BTreeSet<&str> = Boundary::ALL.iter().map(|b| b.name()).collect();
    assert_eq!(names.len(), Boundary::ALL.len());
    assert!(names.iter().all(|n| n.starts_with("sm_ng.")));
}

// ------------------------------------------------------------------------------ shared fixtures (the zero route)

use feynkit_renorm::{
    bases::flavour_expression,
    dirac_basis::{ReduceError, ZeroDecision, decide_text_zero_in},
    exact::{FieldsRefusal, PrimeField, ZeroFields},
    fields::Space,
    flavour::{Letter, Structure},
    functional::{Density, LocalFunctional, Occurrence, factor_symbol, fresh, heads, standard_legs},
    ng_cert::{Boundary, CertError, Outcome, hook_counts},
    orders::{OrderError, recorded_zero_decision, step_zero_fields},
    spec::{Model, SamplingSize},
};
use symbolica::atom::{Atom, AtomCore};

fn sampled(minimum: usize) -> Model {
    Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin: 0 }).unwrap()
}

/// `p1 p2`, the product of the standard pair.
fn p1p2() -> Atom {
    Atom::num(PrimeField::standard().p() as i64) * Atom::num(PrimeField::second().p() as i64)
}

fn times(model: &Model, f: &LocalFunctional, c: &Atom) -> LocalFunctional {
    LocalFunctional::integrate(f.density().scale(model.fields(), c).unwrap()).unwrap()
}

fn word(letters: &[(&str, bool)]) -> Structure {
    Structure {
        chains: vec![(
            0,
            letters.iter().map(|(n, d)| Letter { name: (*n).to_owned(), dagger: *d }).collect(),
            0,
        )],
        traces: vec![],
    }
}

/// `Qbar_(s,i,w,a) PL(s,t) colour(i,j) Q_(t,j,w,b)` times the flavour tensor `flavour(a, b)` (the fixtures of
/// `tests/ng_key_decisions.rs`).
fn qq(model: &Model, colour: &dyn Fn(&Atom, &Atom) -> Atom, flavour: &dyn Fn(&Atom, &Atom) -> Atom) -> LocalFunctional {
    let h = heads();
    let g = factor_symbol("G");
    let (s, t) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let (i, j) = (h.fund.call((Atom::var(g), 801)), h.fund.call((Atom::var(g), 802)));
    let w = h.fund.call((Atom::var(factor_symbol("W")), 803));
    let fl = Space::Flavour { dim: model.generations() };
    let (a, b) = (fresh(&fl), fresh(&fl));
    let slots = |field: &str, spin: &Atom, col: &Atom, f: &Atom| -> Vec<Atom> {
        model
            .fields()
            .get(field)
            .unwrap()
            .slots
            .iter()
            .map(|slot| match &slot.space {
                Space::Spinor => spin.clone(),
                Space::Fundamental { factor, .. } if factor == "G" => col.clone(),
                Space::Fundamental { .. } => w.clone(),
                Space::Flavour { .. } => f.clone(),
                other => panic!("slot {other:?}"),
            })
            .collect()
    };
    let c = h.pl.call((&s, &t)) * colour(&i, &j) * flavour(&a, &b);
    let occ = vec![
        Occurrence::new("Qbar", slots("Qbar", &s, &i, &a)),
        Occurrence::new("Q", slots("Q", &t, &j, &b)),
    ];
    LocalFunctional::integrate(Density::monomial(model.fields(), c.expand(), occ).unwrap()).unwrap()
}

fn delta(i: &Atom, j: &Atom) -> Atom {
    heads().delta.call((i, j))
}

/// `T^A T^A` in the fundamental of SU(3) (`4/3` times the identity: not zero).
fn tt(i: &Atom, j: &Atom) -> Atom {
    let h = heads();
    let g = Atom::var(factor_symbol("G"));
    let (aa, k) = (h.adj.call((&g, 804)), h.fund.call((&g, 805)));
    h.t.call((&aa, i, &k)) * h.t.call((&aa, &k, j))
}

/// `(y_u y_u^dag)_(a b)`: covariant between `Qbar` and `Q`.
fn uu(model: &Model) -> impl Fn(&Atom, &Atom) -> Atom + '_ {
    move |a: &Atom, b: &Atom| {
        flavour_expression(model, &word(&[("y_u", false), ("y_u", true)]), std::slice::from_ref(a), std::slice::from_ref(b))
            .unwrap()
    }
}

fn count(boundary: Boundary, outcome: Outcome) -> u64 {
    hook_counts().get(&(boundary, outcome)).copied().unwrap_or(0)
}

// ------------------------------------------------------------------------------ (d) the zero decision

/// The one zero decision of a symbolic model (`orders::recorded_zero_decision` on the step fields): zero needs
/// zero in the standard pair AND the independent pair; `p1 p2` times a non-zero functional (zero in the standard
/// pair only) is refused `FieldsDisagree`, and a construction does not KEEP it as "not zero" (it refuses).
#[test]
fn the_zero_decision_refuses_a_residual_divisible_by_the_standard_pair() {
    let model = sampled(4);
    let f = qq(&model, &delta, &uu(&model));
    let interim = feynkit_renorm::dirac_basis::DecisionRule::interim();
    let fields = step_zero_fields(&model);
    // control: not zero, decided, recorded with the fields of the one function
    let d = recorded_zero_decision(&model, &f, &[], &interim, None, &fields).unwrap();
    assert!(!d.zero(), "{d:?}");
    assert!(d.record().contains("independent_1"), "{}", d.record());
    assert!(count(Boundary::ZeroDecision, Outcome::NonZero) >= 1);
    // the plant
    let planted = times(&model, &f, &p1p2());
    match recorded_zero_decision(&model, &planted, &[], &interim, None, &fields) {
        Err(OrderError::Fields { refusal: FieldsRefusal::FieldsDisagree { standard, independent, .. }, .. }) => {
            assert_eq!((standard, independent), ("zero", "non-zero"));
        }
        other => panic!("expected FieldsDisagree, got {other:?}"),
    }
    assert!(count(Boundary::ZeroDecision, Outcome::Refused) >= 1);
    // a construction refuses it too (never "kept" as not zero, never dropped as zero)
    let c = feynkit_renorm::orders::zero_in_construction_in(&model, &planted, "plant", &fields);
    assert!(matches!(c, feynkit_renorm::orders::ConstructionZero::FieldsRefused(_)), "{c:?}");
}

/// A symbolic decision takes no caller's fields: fields other than the step's,
/// before the window (`after_reconstruction(2)`, inside the reconstructions' window) or after it
/// (`after_reconstruction(9)`, reaching the independent pair), are refused `ZeroFieldsNotTheStep` at run time,
/// before any evaluation. (`FieldsOverlap` itself is planted at the fit's verification.)
#[test]
fn the_zero_decision_refuses_a_producer_on_an_independent_field() {
    let model = sampled(4);
    let f = qq(&model, &delta, &uu(&model));
    let interim = feynkit_renorm::dirac_basis::DecisionRule::interim();
    // control: the step's fields (after the step's window of eight primes) are accepted
    assert!(recorded_zero_decision(&model, &f, &[], &interim, None, &ZeroFields::after_reconstruction(8)).is_ok());
    for k in [2, 4, 9] {
        match recorded_zero_decision(&model, &f, &[], &interim, None, &ZeroFields::after_reconstruction(k)) {
            Err(OrderError::ZeroFields(e @ feynkit_renorm::exact::ZeroFieldsError::NotTheStep { .. })) => {
                assert!(e.to_string().starts_with("ZeroFieldsNotTheStep:"), "{e}");
            }
            other => panic!("after_reconstruction({k}): expected ZeroFieldsNotTheStep, got {other:?}"),
        }
    }
    // a construction refuses it too: FieldsRefused, never kept as not zero
    for k in [2, 9] {
        let c = feynkit_renorm::orders::zero_in_construction_in(&model, &f, "plant", &ZeroFields::after_reconstruction(k));
        assert!(
            matches!(c, feynkit_renorm::orders::ConstructionZero::FieldsRefused(ref m) if m.contains("ZeroFieldsNotTheStep")),
            "after_reconstruction({k}): {c:?}"
        );
    }
    let _ = CertError::ProducerFieldsMissing { boundary: Boundary::ZeroDecision };
}

/// The group step of the exact reduction of a symbolic model (`decide_text_zero_in`; also behind `decide_zero`
/// and `decide_key_difference_in`): `p1 p2 T^A T^A` is zero in the standard pair only: `FieldsDisagree` by name
/// (the dimension rule is the caller's and says zero here, so only the group step can refuse).
#[test]
fn the_group_step_refuses_a_residual_divisible_by_the_standard_pair() {
    let model = sampled(4);
    let legs = standard_legs(model.fields(), &["Qbar", "Q"]).unwrap();
    let key = |f: &LocalFunctional| f.vertex_function(model.fields(), &legs, true).unwrap();
    let fields = step_zero_fields(&model);
    // control: T^A T^A (not zero) is decided not zero
    let ctrl = key(&qq(&model, &tt, &uu(&model)));
    let d = decide_text_zero_in(&ctrl, &model, &legs, &mut |_| Ok((false, "D = [4]".into())), &fields).unwrap();
    assert!(matches!(d, ZeroDecision::Dimensions { zero: false, .. }), "{d:?}");
    // the plant
    let planted = key(&times(&model, &qq(&model, &tt, &uu(&model)), &p1p2()));
    match decide_text_zero_in(&planted, &model, &legs, &mut |_| Ok((true, "D = [4]".into())), &fields) {
        Err(ReduceError::Fields(FieldsRefusal::FieldsDisagree { standard, independent, .. })) => {
            assert_eq!((standard, independent), ("zero", "non-zero"));
        }
        other => panic!("expected FieldsDisagree, got {other:?}"),
    }
    assert!(count(Boundary::GroupStep, Outcome::Refused) >= 1);
    assert!(count(Boundary::GroupStep, Outcome::NonZero) >= 1);
}


// ------------------------------------------------------------------------------ (b) the verification of a fit

mod ng_fits_support;

/// The verification of a symbolic model's fit (`matching::verify`): the fitted functional of a passing fit plus
/// `p1 p2 x` another element (equal to the data in the standard pair only) is refused `FieldsDisagree`; a producer
/// window reaching the independent pair (`max_primes = 8`: the context primes 0..=8) is refused `FieldsOverlap`;
/// a symbolic model's fit without its verification reaches the hook as `Unverified`.
#[test]
fn the_fit_verification_refuses_a_residual_divisible_by_the_standard_pair() {
    let ng = ng_fits_support::sm_ng(1);
    let ctx = ng_fits_support::context(&ng, 1);
    let lead = feynkit_renorm::classes::canonical(&ng, &ng_fits_support::class(&["B", "B"]));
    let basis = feynkit_renorm::bases::all_order_basis_on(&ng, 0, 1, Some(std::slice::from_ref(&lead))).unwrap();
    let els = feynkit_renorm::orders::elements(&basis);
    let plain = basis
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|s| s.degree() == 0) && e.form == 'b')
        .expect("B B");
    let traced = basis
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|s| s.to_string() == "Tr(y_u y_u^dag)"))
        .expect("B B Tr(y_u y_u^dag)");
    let sel = feynkit_renorm::orders::ClassSelection::subset(std::slice::from_ref(&lead), "the planted B B unit");
    let ro = [feynkit_renorm::readout::Readout::kf(0, 1).unwrap()];
    let opts = feynkit_renorm::orders::FitOptions::default();
    // the data: the plain element times a monomial of its support with N_g^1
    let good = times(&ng, &plain.functional, &ng_fits_support::monomial(&ctx, &plain.functional, 1));
    let data = ng_fits_support::pole_data(&ng, 1, &good);
    // control: the fit passes (its verification in every field)
    let ok = feynkit_renorm::orders::match_local(&ctx, &data, &ro, &els, &sel, &opts).unwrap();
    let fitted = feynkit_renorm::matching::combine(&ctx, &els, ok.coefficients()).unwrap();
    assert!(count(Boundary::FitVerification, Outcome::Zero) >= 1);
    let dims = ok.dimensions.all();
    let check = |f: &LocalFunctional, max_primes: usize| {
        feynkit_renorm::matching::verify(&ctx, &data, &ro, 1, f, &ok.classes, &dims, opts.check_samples, 61, max_primes, "plant")
    };
    check(&fitted, opts.max_primes).unwrap();
    // control: another element added unscaled fails as a verification
    assert!(matches!(check(&with(&fitted, &traced.functional), opts.max_primes), Err(feynkit_renorm::matching::MatchingError::Verification { .. })));
    // the plant
    match check(&with(&fitted, &times(&ng, &traced.functional, &p1p2())), opts.max_primes) {
        Err(feynkit_renorm::matching::MatchingError::Layer(m)) => assert!(m.contains("FieldsDisagree:"), "{m}"),
        other => panic!("expected FieldsDisagree, got {other:?}"),
    }
    // a producer on an independent field
    match check(&fitted, 8) {
        Err(feynkit_renorm::matching::MatchingError::Layer(m)) => assert!(m.contains("FieldsOverlap:"), "{m}"),
        other => panic!("expected FieldsOverlap, got {other:?}"),
    }
    // no verification, no certificate: refused at the fit, the hook untouched
    let before = count(Boundary::FitVerification, Outcome::Unverified);
    match feynkit_renorm::orders::match_local(&ctx, &data, &ro, &els, &sel, &feynkit_renorm::orders::FitOptions::unverified("the plant")) {
        Err(OrderError::Invalid(m)) => assert!(m.starts_with("EvidenceMissing:"), "{m}"),
        other => panic!("expected EvidenceMissing, got {other:?}"),
    }
    assert_eq!(count(Boundary::FitVerification, Outcome::Unverified), before);
}

/// On the step path a fit of a symbolic model (`toy_flavour_ng`, `generations = "N_g"`, at the step's sampling
/// size) with its verification switched off is REFUSED at the fit (`order_loop::fit_order`, the step's fits, at `L
/// = 1, T = 1` and `T = 2`): `EvidenceMissing`, so no unverified fit reaches a consumer or a store. Control: the
/// same fits verified pass at `T = 1`.
#[test]
fn a_symbolic_fit_without_its_verification_is_refused_on_the_step_path() {
    use feynkit_renorm::{
        bases::native::OrderBases,
        matching::OrderContext,
        order_loop::fit_order,
        orders::{ClassSelection, FitOptions, KeyData},
        spec::ModelSpec,
        store::OrderStore,
        tree_side::tree_series,
    };
    use std::collections::BTreeMap;
    let text = Model::builtin_text("toy_flavour")
        .unwrap()
        .replace("name = \"toy_flavour\"", "name = \"toy_flavour_ng\"")
        .replace("generations = 2", "generations = \"N_g\"");
    let spec = ModelSpec::from_toml(&text).unwrap();
    let probe = Model::sampled(spec.clone(), SamplingSize { minimum: 2, margin: 0 }).unwrap();
    let minimum = feynkit_renorm::classes::step_sampling_minimum(&probe, 1).unwrap().minimum;
    let model = Model::sampled(spec, SamplingSize { minimum, margin: 0 }).unwrap();
    assert!(model.is_symbolic());
    let bases = OrderBases::generate_at(&model, 1).unwrap();
    let (q, n, _) = bases.as_matching();
    let ctx = OrderContext::new(&model, 1, q, Some(n), None).unwrap();
    let all = ClassSelection::Enumeration;
    for target in [1u32, 2] {
        let lower = OrderStore::for_model(&model, target).unwrap();
        // The tree side's b_d image runs inside a not-carried scope, as the non-closing tests run it: this test's
        // subject is the fit below, not the carrying of bd prunes, and no prune of this set-up reaches a store. The
        // b_d image reads the producers' fields: declared here as the window of prime offset 0 the real step binds
        feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
        let tree = feynkit_renorm::certificate::bd_prunes_not_carried(
            "tests/ng_cert.rs:a_symbolic_fit_without_its_verification_is_refused_on_the_step_path",
            || {
                tree_series(
                    &model,
                    &ctx.brst,
                    1,
                    &lower,
                    Some(&BTreeMap::from([(1u32, LocalFunctional::default())])),
                    None,
                    i32::from(target > 1),
                )
            },
        )
        .unwrap();
        let mut keys: BTreeMap<(i32, i32), LocalFunctional> = [
            ((0, 1), LocalFunctional::integrate(-tree.get(-1).unwrap_or_default().density()).unwrap()),
            ((1, 1), LocalFunctional::integrate(-tree.get(0).unwrap_or_default().density()).unwrap()),
        ]
        .into();
        if target > 1 {
            keys.insert((2, 1), LocalFunctional::default());
        }
        let data = KeyData::new(1, keys, BTreeMap::new(), true, BTreeMap::new()).unwrap();
        let before = count(Boundary::FitVerification, Outcome::Unverified);
        match fit_order(&ctx, &data, [&all, &all], target, &FitOptions::unverified("the probe")) {
            Err(e) => assert!(e.to_string().contains("EvidenceMissing:"), "T = {target}: {e}"),
            Ok(_) => panic!("T = {target}: an unverified fit of a symbolic model reached the step"),
        }
        assert_eq!(count(Boundary::FitVerification, Outcome::Unverified), before, "T = {target}");
        if target == 1 {
            fit_order(&ctx, &data, [&all, &all], target, &FitOptions::default()).unwrap();
        }
    }
}


fn with(a: &LocalFunctional, b: &LocalFunctional) -> LocalFunctional {
    LocalFunctional::integrate(a.density() + b.density()).unwrap()
}

// ------------------------------------------------------------------------------ (a) flavour covariance

/// The flavour-covariance verdict of a symbolic model: a covariant functional passes; `cov + p1 p2 x non-covariant`
/// (covariant in the standard pair only) is refused `FieldsDisagree` (planted: `p1 x` it through the one-field
/// check; it passed there).
#[test]
fn the_covariance_verdict_refuses_a_residual_divisible_by_the_standard_pair() {
    let model = sampled(4);
    let cov = qq(&model, &delta, &uu(&model));
    let bad = qq(&model, &delta, &yd(&model));
    // controls: covariant passes, non-covariant fails
    let c = feynkit_renorm::flavour_checks::covariance(&model, &cov, 4, 3, 0, 0).unwrap();
    assert!(c.passed() && c.nonzero == 1, "{c:?}");
    let c = feynkit_renorm::flavour_checks::covariance(&model, &bad, 4, 3, 0, 0).unwrap();
    assert!(!c.passed(), "{c:?}");
    assert!(count(Boundary::FlavourCovariance, Outcome::Zero) >= 1);
    // the plant
    let planted = plus(&cov, &times(&model, &bad, &p1p2()));
    match feynkit_renorm::flavour_checks::covariance(&model, &planted, 4, 3, 0, 0) {
        Err(feynkit_renorm::flavour_checks::FlavourCheckError::Fields(e)) => assert_eq!(e.name(), "FieldsDisagree", "{e}"),
        other => panic!("expected FieldsDisagree, got {other:?}"),
    }
    // the standard prime alone: the standard pair disagrees, refused by its name
    let p0 = Atom::num(PrimeField::standard().p() as i64);
    match feynkit_renorm::flavour_checks::covariance(&model, &plus(&cov, &times(&model, &bad, &p0)), 4, 3, 0, 0) {
        Err(feynkit_renorm::flavour_checks::FlavourCheckError::Fields(e)) => assert_eq!(e.name(), "StandardPairDisagree", "{e}"),
        other => panic!("expected StandardPairDisagree, got {other:?}"),
    }
}


fn plus(a: &LocalFunctional, b: &LocalFunctional) -> LocalFunctional {
    LocalFunctional::integrate(a.density() + b.density()).unwrap()
}

/// `y_d(a, b)` between `Qbar` and `Q`: NOT covariant (`y_d` transforms as `Qbar x d`).
fn yd(model: &Model) -> impl Fn(&Atom, &Atom) -> Atom + '_ {
    move |a: &Atom, b: &Atom| feynkit_renorm::functional::parameter(model, "y_d").unwrap().call((a, b))
}


// ------------------------------------------------------------------------------ brst::prune

/// `brst::prune` has no written-zero short cut: `by_class` never yields a piece that is zero as written (a written
/// zero has no class; every class of a sum holds at least one term).
#[test]
fn by_class_never_yields_a_written_zero() {
    let model = sampled(4);
    assert!(LocalFunctional::default().by_class().unwrap().is_empty());
    let f = plus(&qq(&model, &delta, &uu(&model)), &qq(&model, &tt, &uu(&model)));
    let pieces = f.by_class().unwrap();
    assert!(!pieces.is_empty());
    assert!(pieces.values().all(|p| !p.is_zero()));
}

/// the one entry admitting a symbolic fit without its verification is the measurement path. The sources name
/// `Verify::Measurement` only where it is made (`FitOptions::measurement`, crate only) and matched (`orders::fit`),
/// and call `.measurement()` only in `fit_cost::record_fits`, which writes no store; the step path (`order_loop`,
/// `store`) names neither.
#[test]
fn only_the_measurement_path_reaches_an_unverified_symbolic_fit() {
    let src = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut made = Vec::new();
    let mut called = Vec::new();
    let mut stack = vec![src.clone()];
    while let Some(d) = stack.pop() {
        for e in std::fs::read_dir(&d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                stack.push(p);
                continue;
            }
            if p.extension().is_none_or(|x| x != "rs") {
                continue;
            }
            let rel = p.strip_prefix(&src).unwrap().to_string_lossy().into_owned();
            for (i, line) in std::fs::read_to_string(&p).unwrap().lines().enumerate() {
                let code = line.split("//").next().unwrap_or("");
                if code.contains("Verify::Measurement(") || code.contains("Measurement(r") {
                    made.push(format!("{rel}:{}", i + 1));
                }
                if code.contains(".measurement()") {
                    called.push(format!("{rel}:{}", i + 1));
                }
            }
        }
    }
    assert!(made.iter().all(|s| s.starts_with("orders.rs:")), "{made:?}");
    assert_eq!(called.len(), 1, "{called:?}");
    assert!(called[0].starts_with("fit_cost.rs:"), "{called:?}");
    let fit_cost = std::fs::read_to_string(src.join("fit_cost.rs")).unwrap();
    let body = &fit_cost[fit_cost.find("pub fn record_fits(").unwrap()..];
    let body = &body[..body.find("\n}\n").unwrap()];
    assert!(body.contains(".measurement()"));
    assert!(!body.contains("store"), "record_fits writes no store");
}
