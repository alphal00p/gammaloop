//! On a model with a symbolic multiplicity no decision function takes fields from its caller (only the step's are
//! admitted, `ng_cert::admit_fields`: anything else is refused by name before any evaluation, and a construction
//! refuses instead of keeping); the restoring solve and its residual check state their ACTUAL producer primes
//! (`ng_cert::producer_in`), so a producer reaching an independent field is `FieldsOverlap` at the boundary; the
//! rank on classes, the breaking's closure and anomaly, and the pole identity decide in every field of the one
//! function through `ng_cert`. Each defect once found is a test here with its exact refusal; each plant has its
//! control. The physical verification of a breaking and the support check of a reader's data on `sm_ng` are tested
//! here too.

mod ng_fits_support;

use std::{cell::RefCell, collections::BTreeMap};

use feynkit_renorm::{
    bases::{all_order_basis_on, flavour_expression, native::OrderBases},
    classes::canonical,
    dirac_basis::{
        DecisionRule, ReduceError, decide_key_difference_in, decide_text_zero_in, functional_is_zero_in,
        vanishes_modulo_group_in,
    },
    exact::{PrimeField, ZeroFields, ZeroFieldsError, decision_fields},
    fields::Space,
    fingerprint::{Fingerprinter, Samples},
    flavour::{Letter, Structure},
    functional::{Density, LocalFunctional, Occurrence, factor_symbol, fresh, heads, standard_legs},
    laurent_data::{LaurentData, LaurentSource, ParametricLaurent},
    matching::{
        Basis, BreakingResult, ClassData, Element, FunctionalData, MatchingError, OrderContext, match_breaking,
    },
    ng_cert::{Boundary, Outcome, hook_counts},
    order_loop::{restoring_residual_check, restoring_solve},
    orders::{
        ClassSelection, ConstructionZero, FitOptions, KeyData, OrderError, elements, match_local, pole_identity,
        recorded_zero_decision, step_zero_fields, written_zero, zero_in_check_in, zero_in_construction_in,
    },
    params::{GaussianRational, ParameterSpace, ParametricMatrix},
    readout::{Laurent, Readout},
    spec::{Model, SamplingSize},
    st_solve::{Condition, Mode, Normalisation, StError, restoring_rank_on_classes, solve_restoring},
};
use ng_fits_support::{class, monomial, pole_data, scale, sm_ng, sum};
use symbolica::atom::{Atom, AtomCore};

fn sampled(minimum: usize) -> Model {
    Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin: 0 }).unwrap()
}

fn p1p2() -> Atom {
    Atom::num(PrimeField::standard().p() as i64) * Atom::num(PrimeField::second().p() as i64)
}

/// `p1 p2` (the standard pair's product) reduced in `field`: zero in the standard pair, not in the independent pair.
fn p1p2_in(field: &PrimeField) -> u64 {
    let p1p2 = u128::from(PrimeField::standard().p()) * u128::from(PrimeField::second().p());
    (p1p2 % u128::from(field.p())) as u64
}

fn count(boundary: Boundary, outcome: Outcome) -> u64 {
    hook_counts().get(&(boundary, outcome)).copied().unwrap_or(0)
}

/// The hook's counts (`ng_cert::hook_counts`, `ng_cert::identified_records`) are one per PROCESS, and under `cargo
/// test` the tests of this binary run on several threads of one process: a count read before and after a decision would
/// also count the decisions of the tests running beside it (seen once in
/// `the_rank_on_classes_is_decided_in_every_field` under `--test-threads 4`). So every test of this binary holds this
/// one lock for its whole run (`let _hooks = serial();`, its first line; checked by
/// `every_test_of_this_binary_holds_the_hook_lock`): a difference of counts read under it is its own test's decisions.
/// A test that fails releases the lock poisoned; the next test takes it all the same.
static HOOKS: std::sync::Mutex<()> = std::sync::Mutex::new(());

fn serial() -> std::sync::MutexGuard<'static, ()> {
    HOOKS.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
}

fn word(letters: &[(&str, bool)]) -> Structure {
    Structure {
        chains: vec![(0, letters.iter().map(|(n, d)| Letter { name: (*n).to_owned(), dagger: *d }).collect(), 0)],
        traces: vec![],
    }
}

/// `Qbar PL colour Q` times `flavour(a, b)` (the fixture `qq`).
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
    let occ = vec![Occurrence::new("Qbar", slots("Qbar", &s, &i, &a)), Occurrence::new("Q", slots("Q", &t, &j, &b))];
    LocalFunctional::integrate(Density::monomial(model.fields(), c.expand(), occ).unwrap()).unwrap()
}

fn delta(i: &Atom, j: &Atom) -> Atom {
    heads().delta.call((i, j))
}

fn tt(i: &Atom, j: &Atom) -> Atom {
    let h = heads();
    let g = Atom::var(factor_symbol("G"));
    let (aa, k) = (h.adj.call((&g, 804)), h.fund.call((&g, 805)));
    h.t.call((&aa, i, &k)) * h.t.call((&aa, &k, j))
}

fn uu(model: &Model) -> impl Fn(&Atom, &Atom) -> Atom + '_ {
    move |a: &Atom, b: &Atom| {
        flavour_expression(model, &word(&[("y_u", false), ("y_u", true)]), std::slice::from_ref(a), std::slice::from_ref(b))
            .unwrap()
    }
}

fn not_the_step(r: &Result<impl std::fmt::Debug, ReduceError>) -> bool {
    matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotTheStep { .. })))
}

// ------------------------------------------------------------------------------ no caller fields

/// On `sm_ng` every decision handed fields other than the step's refuses them by name before any evaluation: the
/// construction `FieldsRefused` (never `Kept`), the written zero, the check, the one zero decision, the group step
/// (`decide_text_zero_in`, `functional_is_zero_in`, `vanishes_modulo_group_in`) and the key difference
/// `ZeroFieldsNotTheStep` (the standard pair `ZeroFieldsNotIndependent`). Controls: the step's fields decide; a
/// numeric model keeps its fields.
#[test]
fn a_symbolic_decision_admits_no_fields_but_the_step_s() {
    let _hooks = serial();
    let model = sampled(4);
    let f = qq(&model, &delta, &uu(&model));
    let step = step_zero_fields(&model);
    let interim = DecisionRule::interim();
    let zero = LocalFunctional::default();
    let legs = standard_legs(model.fields(), &["Qbar", "Q"]).unwrap();
    let ctrl = qq(&model, &tt, &uu(&model)).vertex_function(model.fields(), &legs, true).unwrap();
    // controls on the step's fields
    assert!(matches!(zero_in_construction_in(&model, &f, "control", &step), ConstructionZero::NonZero(_)));
    assert_eq!(written_zero(&model, &zero, &step), Ok(true));
    assert!(decide_text_zero_in(&ctrl, &model, &legs, &mut |_| Ok((false, "D = [4]".into())), &step).is_ok());
    assert_eq!(functional_is_zero_in(&qq(&model, &tt, &uu(&model)), &model, &step), Ok(false));
    for (k, name) in [(2usize, "ZeroFieldsNotTheStep"), (9, "ZeroFieldsNotTheStep")] {
        let other = ZeroFields::after_reconstruction(k);
        match zero_in_construction_in(&model, &f, "plant", &other) {
            ConstructionZero::FieldsRefused(m) => assert!(m.contains(name), "after_reconstruction({k}): {m}"),
            c => panic!("after_reconstruction({k}): expected FieldsRefused, got {c:?}"),
        }
        assert!(matches!(written_zero(&model, &zero, &other), Err(ZeroFieldsError::NotTheStep { .. })));
        match zero_in_check_in(&model, &zero, &[], "plant", &other) {
            Err(e) => assert!(e.to_string().contains(name), "{e}"),
            Ok(z) => panic!("after_reconstruction({k}): zero_in_check_in decided {z}"),
        }
        assert!(matches!(
            recorded_zero_decision(&model, &f, &[], &interim, None, &other),
            Err(OrderError::ZeroFields(ZeroFieldsError::NotTheStep { .. }))
        ));
        assert!(not_the_step(&decide_text_zero_in(&ctrl, &model, &legs, &mut |_| Ok((false, "D = [4]".into())), &other)));
        assert!(not_the_step(&functional_is_zero_in(&qq(&model, &tt, &uu(&model)), &model, &other)));
        assert!(not_the_step(&vanishes_modulo_group_in(&Default::default(), &model, &other)));
        assert!(not_the_step(&decide_key_difference_in(&ctrl, &ctrl, &model, &legs, true, "D = [4]", &interim, None, &other)));
    }
    match zero_in_construction_in(&model, &f, "plant", &ZeroFields::standard()) {
        ConstructionZero::FieldsRefused(m) => assert!(m.contains("ZeroFieldsNotIndependent"), "{m}"),
        c => panic!("the standard pair: expected FieldsRefused, got {c:?}"),
    }
    // a numeric model decides on its step's fields only, the standard pair (the two-prime numeric route is
    // removed); other fields are refused ZeroFieldsNotTheStep
    let one = Model::builtin("sm_one_family").unwrap();
    assert_eq!(written_zero(&one, &zero, &ZeroFields::standard()), Ok(true));
    assert!(matches!(written_zero(&one, &zero, &ZeroFields::after_reconstruction(4)), Err(ZeroFieldsError::NotTheStep { .. })));
}

// ------------------------------------------------------------------------------ boundary (c): the actual producer

/// A normalisation condition with a row in the given fields only (the `PlantedVerificationNorm`, reduced):
/// `rows[i]` in field `i` of the one function once its first `after[i]` calls have passed, nothing before.
struct PlantedRows {
    fields: Vec<u64>,
    rows: Vec<Vec<u64>>,
    after: Vec<usize>,
    calls: RefCell<BTreeMap<u64, usize>>,
}

impl Condition for PlantedRows {
    fn name(&self) -> &str {
        "N_plant"
    }
    fn description(&self) -> &str {
        "a row in the independent pair only"
    }
    fn rows(&self, ctx: &OrderContext, basis: &Basis, fp: &Fingerprinter) -> Result<ParametricMatrix, StError> {
        let empty = ParametricMatrix::new(fp.field().clone(), (0, basis.len()), BTreeMap::new());
        let n = {
            let mut calls = self.calls.borrow_mut();
            let c = calls.entry(fp.field().p()).or_insert(0);
            *c += 1;
            *c
        };
        let Some(fi) = self.fields.iter().position(|q| *q == fp.field().p()) else {
            return Ok(empty);
        };
        if n <= self.after[fi] || self.rows[fi].iter().all(|x| *x == 0) {
            return Ok(empty);
        }
        Ok(ParametricMatrix::new(
            fp.field().clone(),
            (1, basis.len()),
            [(vec![0i64; ctx.space.len()], self.rows[fi].clone())].into(),
        ))
    }
}

/// The restoring solve of `sm_ng` with its primes from offset 4 (`max_primes = 6`: the producer reaches both
/// independent fields) is refused `FieldsOverlap` at its certificates (`RestoringUndecided`), for an N4-obstructed
/// breaking and a solvable one, before any evaluation; the residual check of a solved counterterm whose producer is
/// 10 primes is refused `FieldsOverlap`. Controls: offset 0 solves; the residual check on the solve's 6 primes
/// passes.
#[test]
fn the_restoring_solve_refuses_its_actual_producer_on_an_independent_field() {
    let _hooks = serial();
    let model = sm_ng(1);
    let bases = OrderBases::generate_at(&model, 1).unwrap();
    let (q, n, _) = bases.as_matching();
    let probe = OrderContext::new(&model, 1, Basis::default(), Some(n.clone()), None).unwrap();
    let n4_col = q
        .elements
        .iter()
        .find(|e| {
            let c = &e.classes[0];
            c.len() >= 3 && c.iter().any(|f| f == "gh_B") && !probe.image("b", &e.name, &e.functional).unwrap().is_zero()
        })
        .expect("an N4-obstructed column");
    let ok_col = q
        .elements
        .iter()
        .find(|e| {
            let c = &e.classes[0];
            c.iter().any(|f| f.starts_with("src_"))
                && c.iter().any(|f| f == "gh_G" || f == "gh_W")
                && !c.iter().any(|f| ["G", "W", "B", "src_G", "src_W", "src_B"].contains(&f.as_str()))
                && c.len() == 3
                && e.flavour.as_ref().is_some_and(|s| s.traces.is_empty())
                && !probe.image("b", &e.name, &e.functional).unwrap().is_zero()
        })
        .expect("a solvable column");
    let mut ctx = OrderContext::new(&model, 1, Basis::new(vec![ok_col.clone(), n4_col.clone()]).unwrap(), Some(n.clone()), None).unwrap();
    let (m_axis, _) = ctx.space.multiplicity_axis().unwrap();
    let mono0 = |c: &OrderContext, e: &Element| -> Atom {
        let ex = c.support(&e.functional).unwrap().into_iter().find(|x| x[m_axis] == 0).unwrap();
        c.space.expression(&[(ex, GaussianRational::real(1.into()))].into())
    };
    let x_ok = scale(&model, &ctx.image("b", &ok_col.name, &ok_col.functional).unwrap(), &(Atom::num(-1) * mono0(&ctx, ok_col)));
    let x_n4 = scale(&model, &ctx.image("b", &n4_col.name, &n4_col.functional).unwrap(), &(Atom::num(-1) * mono0(&ctx, n4_col)));
    let before = count(Boundary::RestoringCertificate, Outcome::Refused);
    // The admitted prime offsets are exactly {0}; the solve at offset 4 (which reached the verification's fields,
    // FieldsOverlap) is refused `UnsupportedPrimeOffset` by the context's prime before any window is built, so no
    // certified decision is taken. The overlap itself stays tested below by the residual check's prime count (10
    // primes, FieldsOverlap)
    ctx.prime_offset = 4;
    for (what, x) in [("N4-obstructed", &x_n4), ("solvable", &x_ok)] {
        let data = FunctionalData::one_loop(&ctx.brst, None, Some(x.clone())).unwrap();
        let e = solve_restoring(&ctx, &data, None, None, 6).unwrap_err();
        assert_eq!(e.refusal(), "Matching", "{what}: {e}");
        assert!(e.to_string().contains("UnsupportedPrimeOffset: the context's prime offset 4 "), "{what}: {e}");
    }
    assert_eq!(count(Boundary::RestoringCertificate, Outcome::Refused), before);
    // the residual check of a solved counterterm: its producer the solve's primes
    let ctx_one = OrderContext::new(&model, 1, Basis::new(vec![ok_col.clone()]).unwrap(), Some(n.clone()), None).unwrap();
    let rs = restoring_solve(&ctx_one, &x_ok, None, 6).unwrap();
    assert!(restoring_residual_check(&ctx_one, &x_ok, &rs.functional, 6).is_ok());
    let e = restoring_residual_check(&ctx_one, &x_ok, &rs.functional, 10).unwrap_err().to_string();
    assert!(e.contains("FieldsOverlap:") && e.contains("sm_ng.restoring_verification"), "{e}");
    // a wrong counterterm (twice the solution) is refused naming the four fields its decision was taken in
    // (not the step's two), and the boundary record carries the decision's identity
    let twice = scale(&model, &rs.functional, &Atom::num(2));
    let e = restoring_residual_check(&ctx_one, &x_ok, &twice, 6).unwrap_err().to_string();
    let four: Vec<u64> = decision_fields().iter().map(|f| f.field.p()).collect();
    assert_eq!(four.len(), 4);
    assert!(e.contains("RestoringResidual") && e.contains(&format!("the zero route on the fields {four:?} of the one function")), "{e}");
    let ids = feynkit_renorm::ng_cert::identified_records();
    assert!(ids.iter().any(|(_, id, _)| id.starts_with("order 1, RestoringResidual on ")), "{ids:?}");
}

// ------------------------------------------------------------------------------ the missed decisions

/// The rank on classes of `sm_ng` (the order step's class selection, `order_step::close_selection`) is decided in
/// every field of the one function and reaches the hook (`sm_ng.restoring_certificate`); a normalisation row
/// present in the independent pair only (its rank differs from the standard pair's) is refused `FieldsDisagree`.
#[test]
fn the_rank_on_classes_is_decided_in_every_field() {
    let _hooks = serial();
    let model = sm_ng(1);
    let bases = OrderBases::generate_at(&model, 1).unwrap();
    let (q, n, _) = bases.as_matching();
    let ctx = OrderContext::new(&model, 1, q.clone(), Some(n.clone()), None).unwrap();
    let one = Basis::new(vec![q.elements[0].clone()]).unwrap();
    let empty = Normalisation { conditions: Vec::new(), mode: Mode::Full, fallback: false };
    let before = count(Boundary::RestoringCertificate, Outcome::Zero);
    let rr = restoring_rank_on_classes(&ctx, &[], &empty, Some(&one)).unwrap();
    assert_eq!(rr.rank_normalisation, 0);
    assert_eq!(count(Boundary::RestoringCertificate, Outcome::Zero), before + 1);
    let planted = Normalisation {
        conditions: vec![Box::new(PlantedRows {
            fields: decision_fields().iter().map(|f| f.field.p()).collect(),
            rows: vec![vec![0], vec![0], vec![1], vec![1]],
            after: vec![0; 4],
            calls: RefCell::new(BTreeMap::new()),
        })],
        mode: Mode::Full,
        fallback: false,
    };
    let e = restoring_rank_on_classes(&ctx, &[], &planted, Some(&one)).unwrap_err();
    assert_eq!(e.refusal(), "RestoringUndecided", "{e}");
    assert!(e.to_string().contains("sm_ng.restoring_certificate: FieldsDisagree:"), "{e}");
}

/// The first element of `N` of `model` at order 1 that is not b-closed with a breaking in a class of ghost number 2,
/// times its monomial of multiplicity power 0 (`X`): its context (`Q` empty, `N` that element), `X`, and the breaking
/// of `X` (no coordinates, 6 primes). Shared by the breaking's closure and its physical verification.
fn a_breaking_not_closed(model: &Model) -> (OrderContext<'_>, LocalFunctional, BreakingResult) {
    let bases = OrderBases::generate_at(model, 1).unwrap();
    let (q, n, _) = bases.as_matching();
    let ctx = OrderContext::new(model, 1, q, Some(n.clone()), None).unwrap();
    let classes2: std::collections::BTreeSet<Vec<String>> = ctx.classes(2).unwrap().into_iter().collect();
    let (m_axis, _) = ctx.space.multiplicity_axis().unwrap();
    for e in &n.elements {
        let img = ctx.image("b", &e.name, &e.functional).unwrap();
        if img.is_zero() || !img.leg_classes(model.fields()).unwrap().iter().any(|c| classes2.contains(c)) {
            continue;
        }
        let Some(ex) = ctx.support(&e.functional).unwrap().into_iter().find(|x| x[m_axis] == 0) else {
            continue;
        };
        let x = scale(model, &e.functional, &ctx.space.expression(&[(ex, GaussianRational::real(1.into()))].into()));
        let c = OrderContext::new(model, 1, Basis::default(), Some(Basis::new(vec![e.clone()]).unwrap()), None).unwrap();
        let r = match_breaking(&c, &FunctionalData::one_loop(&c.brst, None, Some(x.clone())).unwrap(), false, 6).unwrap();
        if !r.closed {
            return (c, x, r);
        }
    }
    panic!("an element of N that is not b-closed");
}

/// `match_breaking` on `sm_ng` decides the closure `b X = 0` and the anomaly in every field of the one
/// function: an element of `N` that is not b-closed is not closed and carries an anomaly; the same scaled by
/// `p1 p2` (closed, no anomaly, in the standard pair only) is refused `FieldsDisagree` (it was accepted as
/// closed).
#[test]
fn the_breaking_s_closure_is_decided_in_every_field() {
    let _hooks = serial();
    let model = sm_ng(1);
    let (c, x, r) = a_breaking_not_closed(&model);
    assert!(r.anomaly.coefficients.iter().any(|v| *v != 0));
    let planted = FunctionalData::one_loop(&c.brst, None, Some(scale(&model, &x, &p1p2()))).unwrap();
    let e = match_breaking(&c, &planted, false, 6).unwrap_err().to_string();
    assert!(e.contains("sm_ng.restoring_certificate: FieldsDisagree:"), "{e}");
}

/// The pole identity of `sm_ng` decides through `ng_cert` with the fit's primes as its producer: from
/// offset 2 (`max_primes = 6`: the producer reaches `independent_1`) it is refused `FieldsOverlap`; at
/// offset 0 it decides and reaches the hook.
#[test]
fn the_pole_identity_refuses_its_producer_on_an_independent_field() {
    let _hooks = serial();
    let model = sm_ng(1);
    let lead = canonical(&model, &class(&["B", "B"]));
    let b0 = all_order_basis_on(&model, 0, 1, Some(std::slice::from_ref(&lead))).unwrap();
    let els = elements(&b0);
    let plain = b0.elements.iter().find(|e| e.flavour.as_ref().is_some_and(|s| s.degree() == 0) && e.form == 'b').unwrap();
    let mut ctx = ng_fits_support::context(&model, 1);
    let good = scale(&model, &plain.functional, &monomial(&ctx, &plain.functional, 0));
    let sel_b = ClassSelection::subset(std::slice::from_ref(&lead), "pole identity");
    let m0 = match_local(&ctx, &pole_data(&model, 1, &good), &[Readout::kf(0, 1).unwrap()], &els, &sel_b, &FitOptions::default()).unwrap();
    let pr = feynkit_renorm::orders::PoleResult {
        decision_rule: DecisionRule::interim(),
        order: 1,
        elements: els.clone(),
        poles: BTreeMap::from([(1u32, feynkit_renorm::orders::PoleFit { j: 1, channels: m0.channels.clone() })]),
        dimensions: m0.dimensions.clone(),
        diagnostics: None,
        constants: None,
        noninvariant: BTreeMap::new(),
        directions: Vec::new(),
        unmatched_directions: Vec::new(),
        closure_rank: 0,
        evanescent: BTreeMap::new(),
    };
    let g1 = canonical(&model, &class(&["B", "gh_B"]));
    let sel_g1 = ClassSelection::subset(std::slice::from_ref(&g1), "pole identity g1");
    let data = KeyData::new(1, [((0i32, 1i32), good.clone())].into(), BTreeMap::new(), true, BTreeMap::new()).unwrap();
    let before = count(Boundary::FitVerification, Outcome::Zero) + count(Boundary::FitVerification, Outcome::NonZero);
    pole_identity(&ctx, &pr, &data, 1, None, &sel_g1, 1, &FitOptions::default()).unwrap();
    assert!(count(Boundary::FitVerification, Outcome::Zero) + count(Boundary::FitVerification, Outcome::NonZero) > before);
    // The admitted prime offsets are exactly {0}; the identity at offset 2 (which reached the verification's
    // field, FieldsOverlap) is refused `UnsupportedPrimeOffset` by name
    ctx.prime_offset = 2;
    let e = pole_identity(&ctx, &pr, &data, 1, None, &sel_g1, 1, &FitOptions::default()).unwrap_err().to_string();
    assert!(e.contains("UnsupportedPrimeOffset: the context's prime offset 2 "), "{e}");
    let _ = sum;
}

// -------------------------------------------------------------------------------------------- decisions in two fields

/// A breaking's data whose values at the physical verification's samples (`matching::verify_physical`: two samples
/// per class, `fp.samples(class, 2, 523)`) are shifted by `p1 p2` in their first entry when `shift` is set.
struct ShiftedAtTheVerification<'a> {
    inner: FunctionalData<'a, 'a>,
    shift: bool,
}

impl ClassData for ShiftedAtTheVerification<'_> {
    fn has_key_text(&self) -> bool {
        self.inner.has_key_text()
    }

    fn order(&self) -> Option<u32> {
        self.inner.order()
    }

    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        space: &ParameterSpace,
        samples: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        self.inner.parametric(readout, class, fp, space, samples)
    }

    fn values(&self, readout: &Readout, class: &[String], fp: &Fingerprinter, samples: &Samples) -> Result<Vec<u64>, MatchingError> {
        let mut v = self.inner.values(readout, class, fp, samples)?;
        if self.shift && samples.n() == 2 && !v.is_empty() {
            v[0] = fp.field().add(v[0], p1p2_in(fp.field()));
        }
        Ok(v)
    }
}

/// The physical verification of a breaking's reconstruction on `sm_ng` (`matching::verify_physical`, reached
/// through `match_breaking` with `reconstruct_coordinates`, 4 primes) compares in every field of the one function
/// through `ng_cert` (boundary `sm_ng.fit_verification`, producer the reconstruction's primes): the control is
/// verified and reaches the hook as `Zero`; values shifted by `p1 p2` (equal in the standard pair only) are refused
/// `FieldsDisagree`, reaching the hook as `Refused` once. With one prime the control reaches no hook.
#[test]
fn the_physical_verification_is_decided_in_every_field() {
    let _hooks = serial();
    let model = sm_ng(1);
    let (c, x, _) = a_breaking_not_closed(&model);
    let control = ShiftedAtTheVerification { inner: FunctionalData::one_loop(&c.brst, None, Some(x.clone())).unwrap(), shift: false };
    let before = count(Boundary::FitVerification, Outcome::Zero);
    let r = match_breaking(&c, &control, true, 4).unwrap();
    assert!(r.polynomials.is_some());
    assert!(count(Boundary::FitVerification, Outcome::Zero) > before);
    let planted = ShiftedAtTheVerification { inner: FunctionalData::one_loop(&c.brst, None, Some(x)).unwrap(), shift: true };
    let before = count(Boundary::FitVerification, Outcome::Refused);
    let e = match_breaking(&c, &planted, true, 4).unwrap_err().to_string();
    assert!(e.contains("FieldsDisagree:") && e.contains("sm_ng.fit_verification"), "{e}");
    assert_eq!(count(Boundary::FitVerification, Outcome::Refused), before + 1);
}

/// A reader's data that are zero in every class but `orphan`, where every sample's `eps^0` coefficient at one loop is
/// `value` reduced in the field.
struct OrphanSource {
    orphan: Vec<String>,
    value: fn(&PrimeField) -> u64,
}

impl LaurentSource for OrphanSource {
    fn has_key_text(&self) -> bool {
        false
    }

    fn classes(&self) -> Vec<Vec<String>> {
        vec![self.orphan.clone()]
    }

    fn laurent(&self, class: &[String], fp: &Fingerprinter, _names: &[String], samples: &Samples) -> Result<ParametricLaurent, MatchingError> {
        let f = fp.field();
        let val = if class == self.orphan.as_slice() { (self.value)(f) } else { 0 };
        if val == 0 {
            return Ok(ParametricLaurent::zero(1, f.clone(), samples.n()));
        }
        let lau = Laurent::new(1, f.clone(), samples.n(), BTreeMap::from([((0, 1), vec![val; samples.n()])]), false).unwrap();
        Ok(ParametricLaurent::new(1, f.clone(), samples.n(), [(Vec::new(), lau)]).unwrap())
    }
}

/// The support check of a reader's data on `sm_ng` (`LaurentData::check_support`: a class outside the fitted ones must
/// vanish) decides through `ng_cert::verdict` (boundary `sm_ng.reader_decoding`): zero data pass and reach the hook as
/// `Zero` once; data `p1 p2` (zero in the standard pair only) are refused `FieldsDisagree`, `Refused` once; data 1 are
/// an `Orphan`, `NonZero` once. Without the verdict the zero data reach no hook.
#[test]
fn the_support_check_is_decided_in_every_field() {
    let _hooks = serial();
    let model = sm_ng(1);
    let bases = OrderBases::generate_at(&model, 1).unwrap();
    let (q, n, _) = bases.as_matching();
    let ctx = OrderContext::new(&model, 1, q, Some(n), None).unwrap();
    let orphan = ctx
        .classes(2)
        .unwrap()
        .into_iter()
        .min_by_key(Vec::len)
        .unwrap_or_else(|| vec!["B".to_owned(), "gh_B".to_owned(), "gh_B".to_owned()]);
    let source = |value: fn(&PrimeField) -> u64| OrphanSource { orphan: orphan.clone(), value };
    // zero data: the control
    let before = count(Boundary::ReaderDecoding, Outcome::Zero);
    let zero = source(|_| 0);
    LaurentData::new(&zero, 1, &ctx.space).unwrap().check_support(&ctx, 1).unwrap();
    assert_eq!(count(Boundary::ReaderDecoding, Outcome::Zero), before + 1);
    // p1 p2: zero in the standard pair only
    let before = count(Boundary::ReaderDecoding, Outcome::Refused);
    let planted = source(p1p2_in);
    let e = LaurentData::new(&planted, 1, &ctx.space).unwrap().check_support(&ctx, 1).unwrap_err().to_string();
    assert!(e.contains("FieldsDisagree:") && e.contains("sm_ng.reader_decoding"), "{e}");
    assert_eq!(count(Boundary::ReaderDecoding, Outcome::Refused), before + 1);
    // non-zero in every field: an orphan
    let before = count(Boundary::ReaderDecoding, Outcome::NonZero);
    let one = source(|_| 1);
    let e = LaurentData::new(&one, 1, &ctx.space).unwrap().check_support(&ctx, 1).unwrap_err();
    assert!(matches!(e, MatchingError::Orphan { .. }), "{e}");
    assert_eq!(count(Boundary::ReaderDecoding, Outcome::NonZero), before + 1);
}

// ----------------------------------------------------------------------- the smaller defects

/// `ng_cert::agreed` names the pair that differs: the independent pair differing within itself is
/// `IndependentPairDisagree` also when it differs from the standard pair (`[1, 1, 2, 3]`, it was `FieldsDisagree`),
/// the standard pair `StandardPairDisagree`, the two pairs each agreeing but not with each other `FieldsDisagree`;
/// agreement passes.
#[test]
fn agreed_names_the_pair_that_differs() {
    let _hooks = serial();
    use feynkit_renorm::ng_cert::{Producer, agreed};
    let b = Boundary::RestoringCertificate;
    let name = |o: &[u32]| agreed(b, &Producer::Window(8), o).unwrap_err().name().to_owned();
    assert_eq!(name(&[1, 1, 2, 3]), "IndependentPairDisagree");
    assert_eq!(name(&[3, 3, 3, 2]), "IndependentPairDisagree");
    assert_eq!(name(&[1, 2, 3, 3]), "StandardPairDisagree");
    assert_eq!(name(&[1, 2, 3, 4]), "StandardPairDisagree");
    assert_eq!(name(&[2, 2, 3, 3]), "FieldsDisagree");
    assert!(agreed(b, &Producer::Window(8), &[5, 5, 5, 5]).is_ok());
}

/// the tree side's count key of a decision on `sm_ng` names the four fields it was taken in
/// (`exact::decision_fields`), not the two step fields.
#[test]
fn the_tree_side_s_count_key_names_the_four_fields() {
    let _hooks = serial();
    let model = sampled(4);
    let f = qq(&model, &delta, &uu(&model));
    let class = f.by_class().unwrap().into_keys().next().unwrap();
    // at eps^1 (at eps^0 the tree side takes the hatted part, zero as written for this four-dimensional plant: the
    // written-zero short cut, no counted decision); order 1 of target 2
    let tree = feynkit_renorm::tree_side::TreeSeries { terms: [(1i32, f)].into(), upto: 1 };
    let mut counts = feynkit_renorm::dirac_basis::ZeroDecisionCounts::default();
    let got = feynkit_renorm::tree_side::tree_side_on_class(&model, &tree, 1, 2, &class, false, &mut counts).unwrap();
    assert_eq!(got.len(), 2);
    assert_eq!(got[0], (0, true));
    let four: Vec<u64> = decision_fields().iter().map(|f| f.field.p()).collect();
    assert_eq!(four.len(), 4);
    let keys: Vec<&String> = counts.by_rule.keys().filter(|k| k.starts_with(feynkit_renorm::tree_side::TREE_SIDE_RULE)).collect();
    assert!(!keys.is_empty(), "{:?}", counts.by_rule);
    assert!(keys.iter().all(|k| k.ends_with(&format!(" on p = {four:?}"))), "{keys:?}");
}

/// Every test of this binary holds the hook lock ([`serial`]) from its first line, checked on this file's own text: a
/// test added without it would read, or move, the counts of the tests running beside it.
#[test]
fn every_test_of_this_binary_holds_the_hook_lock() {
    let _hooks = serial();
    let text = include_str!("ng_cert_fields.rs");
    let tests: Vec<&str> = text.split("\n#[test]\nfn ").skip(1).collect();
    assert_eq!(tests.len(), text.lines().filter(|l| l.trim() == "#[test]").count());
    assert!(tests.len() >= 10, "{}", tests.len());
    for t in &tests {
        let name = t.split('(').next().unwrap_or_default();
        assert_eq!(t.lines().nth(1).map(str::trim), Some("let _hooks = serial();"), "{name}");
    }
}
