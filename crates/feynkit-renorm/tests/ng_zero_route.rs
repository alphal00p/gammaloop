//! The zero route of flavoured objects: the two prime fields of the one zero
//! decision, of `decide_zero` and of the group step are an argument, a symbolic
//! model refuses a producing field; the exact reduction of a symbolic model
//! runs per flavour piece (the flavour-free vertex functions) and agrees with
//! the dimension rule at the sampling size; a flavour delta reaching the group
//! step of a symbolic model is refused (`NumericFlavourTrace`).

use feynkit_renorm::{
    action::potential,
    dirac_basis::{
        DecisionRule, ReduceError, ZeroDecision, decide_key_difference, decide_text_zero, decide_zero,
        flavoured_coordinates, functional_is_zero, functional_is_zero_in, reduce_text, vanishes_modulo_group,
        vanishes_modulo_group_in,
    },
    exact::{PrimeField, PrimeSequence, ZeroFields, ZeroFieldsError},
    fields::Space,
    flavour::{Letter, Structure},
    flavour_split::{flavour_split, split_functional},
    flavour_words::FlavourFactor,
    functional::{Density, LocalFunctional, Monomial, Occurrence, factor_symbol, fresh, heads, label, parameter},
    orders::{OrderError, recorded_zero_decision, verification_prime, zero_in_check, zero_in_check_in},
    spec::{Model, SamplingSize},
};
use symbolica::atom::{Atom, AtomCore};

fn sampled(minimum: usize) -> Model {
    Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin: 0 }).unwrap()
}

fn flav(model: &Model) -> Space {
    Space::Flavour {
        dim: model.generations(),
    }
}

fn ng(model: &Model) -> Atom {
    Atom::var(parameter(model, "N_g").unwrap())
}

fn letter(name: &str, dagger: bool) -> Letter {
    Letter {
        name: name.to_owned(),
        dagger,
    }
}

fn word(letters: &[(&str, bool)]) -> Vec<Letter> {
    letters.iter().map(|(n, d)| letter(n, *d)).collect()
}

/// The independent fields of a symbolic model's decisions in these tests. The step's fields of a symbolic model
/// (after the step's window): a symbolic decision takes no other.
fn independent() -> ZeroFields {
    ZeroFields::after_reconstruction(feynkit_renorm::orders::SYMBOLIC_STEP_PRIMES)
}

/// The mass monomial `m2 H Hdag` (no flavour) of the potential of `sm_ng`.
fn mass_piece(model: &Model) -> Monomial {
    let split = flavour_split(model, potential(model).unwrap().density()).unwrap();
    let one = FlavourFactor::parse("1").unwrap();
    let hh = split.get(&one).unwrap().restricted(&["H", "Hdag"]).unwrap();
    hh.monomials().unwrap().remove(0)
}

/// A density of one monomial: the monomial `m` with its coefficient times `extra`.
fn planted(model: &Model, m: &Monomial, extra: &Atom) -> Density {
    Density::monomial(model.fields(), &m.coefficient * extra, m.occurrences.clone()).unwrap()
}

// ------------------------------------------------------------------------------------------ the zero route

#[test]
fn the_zero_fields_are_an_argument_drawn_after_the_producing_primes() {
    for k in [2, 4, 9] {
        let f = ZeroFields::after_reconstruction(k);
        assert_eq!(f.fields()[0], verification_prime(k));
        assert_eq!(f.fields()[1], verification_prime(k + 1));
        assert!(f.check_independent("sm_ng", true).is_ok());
    }
    let p: Vec<u64> = PrimeSequence::standard().take(6).map(|f| f.p()).collect();
    assert_eq!(ZeroFields::after_primes(&[p[0], p[1]]).unwrap(), ZeroFields::after_reconstruction(2));
    // a union of producers, one of them starting late (an offset)
    assert_eq!(ZeroFields::after_primes(&[p[0], p[3]]).unwrap(), ZeroFields::after_reconstruction(4));
    // never before the standard pair: no producer, or the standard field alone, give a pair a symbolic model accepts
    for used in [vec![], vec![p[0]], vec![p[1]]] {
        let f = ZeroFields::after_primes(&used).unwrap();
        assert_eq!(f, ZeroFields::after_reconstruction(2), "{used:?}");
        assert!(f.check_independent("sm_ng", true).is_ok());
    }
    // below position 2 the pair is refused by a symbolic model
    for k in [0, 1] {
        assert!(matches!(
            ZeroFields::after_reconstruction(k).check_independent("sm_ng", true),
            Err(ZeroFieldsError::NotIndependent { .. })
        ));
    }
    // refusals by name
    assert_eq!(
        ZeroFields::new(PrimeField::standard(), PrimeField::standard()),
        Err(ZeroFieldsError::Equal(PrimeField::standard().p()))
    );
    let stray = PrimeField::new(1_000_003).unwrap().p();
    assert!(matches!(
        ZeroFields::after_primes(&[stray]),
        Err(ZeroFieldsError::UnknownPrime { prime, .. }) if prime == stray
    ));
    for (a, b) in [
        (PrimeField::standard(), verification_prime(5)),
        (verification_prime(5), PrimeField::second()),
    ] {
        let f = ZeroFields::new(a, b).unwrap();
        assert!(matches!(
            f.check_independent("sm_ng", true),
            Err(ZeroFieldsError::NotIndependent { .. })
        ));
        assert!(f.check_independent("sm_one_family", false).is_ok());
    }
}

/// `Qbar_(s,i,w,a) PL(s,t) colour(i, j) Q_(t,j,w,b)` times the tensor of `st`
/// on `(a, b)` and `N_g^k` (`st = None`: a model without flavour slots).
fn qq(model: &Model, colour: &dyn Fn(&Atom, &Atom) -> Atom, st: Option<&Structure>, k: u32) -> LocalFunctional {
    qq_with(model, &|s, t| heads().pl.call((s, t)), colour, st, k)
}

/// [`qq`] with the Dirac structure `dirac(s, t)` in place of `PL(s, t)`.
fn qq_with(
    model: &Model,
    dirac: &dyn Fn(&Atom, &Atom) -> Atom,
    colour: &dyn Fn(&Atom, &Atom) -> Atom,
    st: Option<&Structure>,
    k: u32,
) -> LocalFunctional {
    let h = heads();
    let g = factor_symbol("G");
    let (s, t) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let (i, j) = (h.fund.call((Atom::var(g), 501)), h.fund.call((Atom::var(g), 502)));
    let w = h.fund.call((Atom::var(factor_symbol("W")), 503));
    let (a, b) = (fresh(&flav(model)), fresh(&flav(model)));
    let slots = |field: &str, spin: &Atom, col: &Atom, fl: &Atom| -> Vec<Atom> {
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
                Space::Flavour { .. } => fl.clone(),
                other => panic!("slot {other:?}"),
            })
            .collect()
    };
    let mut c = dirac(&s, &t) * colour(&i, &j);
    if let Some(st) = st {
        c *= feynkit_renorm::bases::flavour_expression(model, st, std::slice::from_ref(&a), std::slice::from_ref(&b))
            .unwrap();
        for _ in 0..k {
            c *= ng(model);
        }
    }
    let occ = vec![
        Occurrence::new("Qbar", slots("Qbar", &s, &i, &a)),
        Occurrence::new("Q", slots("Q", &t, &j, &b)),
    ];
    LocalFunctional::integrate(Density::monomial(model.fields(), c.expand(), occ).unwrap()).unwrap()
}

/// `T^A T^A - 4/3 1` in the fundamental of SU(3): zero by the Casimir.
fn casimir(i: &Atom, j: &Atom) -> Atom {
    let h = heads();
    let g = Atom::var(factor_symbol("G"));
    let (aa, k) = (h.adj.call((&g, 504)), h.fund.call((&g, 505)));
    h.t.call((&aa, i, &k)) * h.t.call((&aa, &k, j)) - Atom::num(4) / Atom::num(3) * h.delta.call((i, j))
}

fn identity(i: &Atom, j: &Atom) -> Atom {
    heads().delta.call((i, j))
}

fn chain(letters: &[(&str, bool)]) -> Structure {
    Structure {
        chains: vec![(0, word(letters), 0)],
        traces: vec![],
    }
}

fn add(model: &Model, a: &LocalFunctional, b: &LocalFunctional, sign: i64) -> LocalFunctional {
    let e = a.density().expression() + Atom::num(sign) * b.density().expression();
    LocalFunctional::integrate(Density::from_expression(model.fields(), &e).unwrap()).unwrap()
}

fn decided(model: &Model, f: &LocalFunctional) -> ZeroDecision {
    recorded_zero_decision(model, f, &[], &DecisionRule::interim(), None, &independent())
        .unwrap_or_else(|e| panic!("{e}"))
}

#[test]
fn a_symbolic_model_refuses_a_producing_field_before_it_evaluates() {
    let model = sampled(4);
    let f = qq(&model, &identity, Some(&chain(&[("y_u", false), ("y_u", true)])), 0);
    // the one zero decision
    let r = recorded_zero_decision(&model, &f, &[], &DecisionRule::interim(), None, &ZeroFields::standard());
    assert!(matches!(r, Err(OrderError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    // its wrapper without fields refuses through it (named in the text)
    let r = zero_in_check(&model, &f, &[], "a check").unwrap_err();
    assert!(r.to_string().contains("ZeroFieldsNotIndependent"), "{r}");
    // the exact decision taken alone
    let r = decide_zero(Some(&f), &model, false, "D = [4]", &DecisionRule::interim(), None, &ZeroFields::standard());
    assert!(matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    // the group step on flavour-free coordinates
    let pieces = flavoured_coordinates(&f, &model).unwrap();
    let c = &pieces[0].1;
    assert!(!c.is_zero());
    let r = vanishes_modulo_group(c, &model);
    assert!(matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    assert_eq!(vanishes_modulo_group_in(c, &model, &independent()), Ok(false));
    // a numeric model keeps its fields
    let one = Model::builtin("sm_one_family").unwrap();
    let g = qq(&one, &identity, None, 0);
    assert_eq!(functional_is_zero(&g, &one), Ok(false));
}

#[test]
fn a_flavour_delta_reaching_the_group_step_of_a_symbolic_model_is_refused() {
    let model = sampled(4);
    let h = heads();
    let g = Atom::var(factor_symbol("G"));
    let (a, b) = (label(&flav(&model), 1), label(&flav(&model), 2));
    let t = h.t.call((h.adj.call((&g, 3)), h.fund.call((&g, 4)), h.fund.call((&g, 5))));
    let c = reduce_text(&(h.delta.call((&a, &b)) * &t), true).unwrap();
    let r = vanishes_modulo_group_in(&c, &model, &independent());
    assert!(matches!(&r, Err(ReduceError::NumericFlavourTrace(t)) if t.site.contains("contract_deltas")), "{r:?}");
    // a closed one too (the same guard, before the trace is counted)
    let c2 = reduce_text(&(h.delta.call((&a, &a)) * &t), true).unwrap();
    let r = vanishes_modulo_group_in(&c2, &model, &independent());
    assert!(matches!(&r, Err(ReduceError::NumericFlavourTrace(t)) if t.site.contains("contract_deltas")), "{r:?}");
    // the numeric control: three generations contract the delta and decide
    let sm = Model::builtin("sm").unwrap();
    assert_eq!(vanishes_modulo_group(&c, &sm), Ok(false));
}

#[test]
fn the_exact_reduction_runs_per_flavour_piece_and_agrees_with_the_dimension_rule() {
    let model = sampled(4);
    let uu = chain(&[("y_u", false), ("y_u", true)]);
    let dd = chain(&[("y_d", false), ("y_d", true)]);
    // zero only by the group algebra, inside one flavour piece
    let cas = qq(&model, &casimir, Some(&uu), 1);
    let pieces = flavoured_coordinates(&cas, &model).unwrap();
    // the record names the fields of the decision: every field of the one function
    let fields = feynkit_renorm::exact::decision_fields_text();
    assert!(decided(&model, &cas).record().contains(&fields), "{:?}", decided(&model, &cas));
    assert_eq!(pieces.len(), 1);
    assert_eq!(pieces[0].0.1, "N_g^1 [y_u y_u^dag]_(0,0)");
    assert!(!pieces[0].1.is_zero(), "the coordinates are zero only modulo the group");
    let d = decided(&model, &cas);
    assert!(matches!(d, ZeroDecision::Dimensions { zero: true, .. }), "{d:?}");
    // the one-family control of the same identity
    let one = Model::builtin("sm_one_family").unwrap();
    assert_eq!(functional_is_zero(&qq(&one, &casimir, None, 0), &one), Ok(true));
    // plus a non-zero piece of another word: non-zero
    let sum = add(&model, &cas, &qq(&model, &identity, Some(&dd), 0), 1);
    let d = decided(&model, &sum);
    assert!(matches!(d, ZeroDecision::Dimensions { zero: false, .. }), "{d:?}");
    // two words that coincide at one family are told apart
    let ud = chain(&[("y_u", false), ("y_u", true), ("y_d", false), ("y_d", true)]);
    let du = chain(&[("y_d", false), ("y_d", true), ("y_u", false), ("y_u", true)]);
    let diff = add(&model, &qq(&model, &identity, Some(&ud), 0), &qq(&model, &identity, Some(&du), 0), -1);
    assert_eq!(flavoured_coordinates(&diff, &model).unwrap().len(), 2);
    let d = decided(&model, &diff);
    assert!(matches!(d, ZeroDecision::Dimensions { zero: false, .. }), "{d:?}");
    // powers of N_g are told apart; equal objects with other summed labels cancel
    let a1 = qq(&model, &identity, Some(&uu), 1);
    let a0 = qq(&model, &identity, Some(&uu), 0);
    let d = decided(&model, &add(&model, &a1, &a0, -1));
    assert!(matches!(d, ZeroDecision::Dimensions { zero: false, .. }), "{d:?}");
    let again = qq(&model, &identity, Some(&uu), 1);
    assert!(add(&model, &a1, &again, -1).is_zero());
    // the wrappers with fields
    assert_eq!(zero_in_check_in(&model, &cas, &[], "a check", &independent()).ok(), Some(true));
    assert_eq!(functional_is_zero_in(&sum, &model, &independent()), Ok(false));
    // the same decisions at another sampling size
    let m6 = sampled(6);
    let d = decided(&m6, &qq(&m6, &casimir, Some(&uu), 1));
    assert!(matches!(d, ZeroDecision::Dimensions { zero: true, .. }), "{d:?}");
    let diff6 = add(&m6, &qq(&m6, &identity, Some(&ud), 0), &qq(&m6, &identity, Some(&du), 0), -1);
    assert!(matches!(decided(&m6, &diff6), ZeroDecision::Dimensions { zero: false, .. }));
    // a disagreement of the two rules is refused by name
    let r = decide_zero(Some(&diff), &model, true, "D = [4]", &DecisionRule::interim(), None, &independent());
    assert!(matches!(r, Err(ReduceError::Disagree { exact: false, by_dimensions: true, .. })), "{r:?}");
    // The IDENTITY chain [1]_(0,0). Its vertex function holds the flavour delta of the two legs: decided per piece
    // it is the Casimir zero; reduced as a whole object the delta reaches the group step of a symbolic
    // model and is refused
    let id_cas = qq(&model, &casimir, Some(&chain(&[])), 0);
    let pieces = flavoured_coordinates(&id_cas, &model).unwrap();
    assert_eq!(pieces.len(), 1);
    assert_eq!(pieces[0].0.1, "[1]_(0,0)");
    let d = decided(&model, &id_cas);
    assert!(matches!(d, ZeroDecision::Dimensions { zero: true, .. }), "{d:?}");
    let d = decided(&model, &add(&model, &id_cas, &qq(&model, &identity, Some(&chain(&[])), 0), 1));
    assert!(matches!(d, ZeroDecision::Dimensions { zero: false, .. }), "{d:?}");
    // the 2x2 Cayley-Hamilton identity XY + YX - Tr(X) Y - Tr(Y) X - Tr(XY) 1 + Tr(X) Tr(Y) 1 = 0 (X = y_u y_u^dag,
    // Y = y_d y_d^dag) on Qbar Q: at a sampling size M = 2 the dimension rule sees zero and the exact reduction per
    // piece six independent words: refused (Disagree); at M = 5 both rules say non-zero
    let ch = |m: &Model| {
        let x = [("y_u", false), ("y_u", true)];
        let yy = [("y_d", false), ("y_d", true)];
        let st = |chain: Vec<Letter>, traces: Vec<Vec<Letter>>| Structure {
            chains: vec![(0, chain, 0)],
            traces,
        };
        let terms: [(Structure, i64); 6] = [
            (st(word(&[x[0], x[1], yy[0], yy[1]]), vec![]), 1),
            (st(word(&[yy[0], yy[1], x[0], x[1]]), vec![]), 1),
            (st(word(&yy), vec![word(&x)]), -1),
            (st(word(&x), vec![word(&yy)]), -1),
            (st(vec![], vec![word(&[x[0], x[1], yy[0], yy[1]])]), -1),
            (st(vec![], vec![word(&x), word(&yy)]), 1),
        ];
        let mut acc = LocalFunctional::default();
        for (s, sign) in terms {
            acc = add(m, &acc, &qq(m, &identity, Some(&s), 0), sign);
        }
        acc
    };
    let m2 = sampled(2);
    let ch2 = ch(&m2);
    assert_eq!(flavoured_coordinates(&ch2, &m2).unwrap().len(), 6);
    let r = recorded_zero_decision(&m2, &ch2, &[], &DecisionRule::interim(), None, &independent());
    assert!(r.as_ref().is_err_and(|e| e.to_string().contains("the exact reduction says non-zero")), "{r:?}");
    let m5 = sampled(5);
    assert!(matches!(decided(&m5, &ch(&m5)), ZeroDecision::Dimensions { zero: false, .. }));
    // the per-class split of the vertex functions
    let parts = split_functional(&model, &sum).unwrap();
    let texts: Vec<String> = parts.iter().map(|(_, f, _)| f.to_string()).collect();
    // in key order (a key without a power of N_g first)
    assert_eq!(texts, vec!["[y_d y_d^dag]_(0,0)".to_owned(), "N_g^1 [y_u y_u^dag]_(0,0)".to_owned()]);
    // the pieces are those of flavour_split: on a class without a repeated flavoured field the
    // density's keys are the vertex functions' keys
    assert_eq!(flavour_split(&model, sum.density()).unwrap().texts(), texts);
}

/// A value divisible by the two standard primes. Both routes decide in the standard pair AND the independent
/// pair: the value is zero in the first, not in the second, and is refused `FieldsDisagree` by name on both.
#[test]
fn a_value_divisible_by_the_producing_primes_is_seen_only_on_independent_fields() {
    let big = Atom::num(PrimeField::standard().p() as i64) * Atom::num(PrimeField::second().p() as i64);
    let disagree = |r: Result<ZeroDecision, OrderError>| match r {
        Err(OrderError::Fields { refusal: feynkit_renorm::exact::FieldsRefusal::FieldsDisagree { .. }, .. }) => {}
        other => panic!("expected FieldsDisagree, got {other:?}"),
    };
    let model = sampled(4);
    let f = qq(&model, &identity, Some(&chain(&[("y_u", false), ("y_u", true)])), 0);
    let scaled = LocalFunctional::integrate(f.density().scale(model.fields(), &big).unwrap()).unwrap();
    disagree(recorded_zero_decision(&model, &scaled, &[], &DecisionRule::interim(), None, &independent()));
    let one = Model::builtin("sm_one_family").unwrap();
    let g = qq(&one, &identity, None, 0);
    let scaled = LocalFunctional::integrate(g.density().scale(one.fields(), &big).unwrap()).unwrap();
    disagree(recorded_zero_decision(&one, &scaled, &[], &DecisionRule::interim(), None, &ZeroFields::standard()));
    // the one-family model decides on its step's fields only (the two-prime numeric route on independent
    // fields is removed; the standard route above evaluates the independent pair too)
    let r = recorded_zero_decision(&one, &scaled, &[], &DecisionRule::interim(), None, &independent());
    assert!(matches!(r, Err(OrderError::ZeroFields(ZeroFieldsError::NotTheStep { .. }))), "{r:?}");
}

/// A NUMERIC model handed any fields but its step's (the standard pair) is refused `ZeroFieldsNotTheStep` by the
/// one zero decision, before any evaluation, for every field set off the standard pair; on the standard pair it
/// decides (control).
#[test]
fn a_numeric_model_off_the_standard_pair_is_refused_zero_fields_not_the_step() {
    let one = Model::builtin("sm_one_family").unwrap();
    let f = qq(&one, &identity, None, 0);
    let rule = DecisionRule::interim();
    assert!(recorded_zero_decision(&one, &f, &[], &rule, None, &ZeroFields::standard()).is_ok());
    // the field sets a numeric model decided on before the merge (the numeric route: 4, 8 and 10 in this crate's
    // tests), each now refused
    for k in [4usize, 8, 10] {
        let off = ZeroFields::after_reconstruction(k);
        let r = recorded_zero_decision(&one, &f, &[], &rule, None, &off);
        match r {
            Err(OrderError::ZeroFields(e @ ZeroFieldsError::NotTheStep { .. })) => {
                assert!(e.to_string().starts_with("ZeroFieldsNotTheStep:"), "{e}");
            }
            other => panic!("after_reconstruction({k}): expected ZeroFieldsNotTheStep, got {other:?}"),
        }
    }
}

#[test]
fn a_closed_delta_reaching_the_exact_reduction_of_a_symbolic_model_is_refused_at_the_split() {
    let model = sampled(4);
    let m = mass_piece(&model);
    let a = fresh(&flav(&model));
    let f = LocalFunctional::integrate(planted(&model, &m, &heads().delta.call((&a, &a)))).unwrap();
    let r = functional_is_zero_in(&f, &model, &independent());
    assert!(matches!(&r, Err(ReduceError::NumericFlavourTrace(t)) if t.site == "flavour_split"), "{r:?}");
    let r = flavoured_coordinates(&f, &model);
    assert!(matches!(&r, Err(ReduceError::NumericFlavourTrace(_))), "{r:?}");
}

/// The check runs on EVERY zero decision of a symbolic model, also when the object is zero as written, a total
/// derivative, or zero by Dirac algebra (every coordinate zero). On the producing fields alone each of them
/// would read as zero.
#[test]
fn every_zero_decision_of_a_symbolic_model_checks_its_fields() {
    let model = sampled(4);
    let f = model.fields();
    let not_independent = |r: &Result<bool, ReduceError>| {
        matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotIndependent { .. })))
    };
    // zero as written
    let zero = LocalFunctional::default();
    // a total derivative: int d_mu (B^mu H^dag H) Tr(y_u y_u^dag)
    let m = mass_piece(&model);
    let (a, b) = (fresh(&flav(&model)), fresh(&flav(&model)));
    let tr = parameter(&model, "y_u").unwrap().call((&a, &b)) * parameter(&model, "y_u").unwrap().call((&a, &b)).conj();
    let hh_tr = planted(&model, &m, &tr);
    let mu = fresh(&Space::Lorentz);
    let bb = Density::monomial(f, Atom::num(1), vec![Occurrence::new("B", vec![mu.clone()])]).unwrap();
    let td_density = hh_tr.product(f, &bb).unwrap().total_derivative(f, &mu).unwrap();
    assert!(!td_density.is_zero());
    let td = LocalFunctional::integrate(td_density).unwrap();
    // zero by Dirac algebra: Qbar PL PR Q [y_u y_u^dag]
    let pl_pr = |s: &Atom, t: &Atom| {
        let u = fresh(&Space::Spinor);
        heads().pl.call((s, &u)) * heads().pr.call((&u, t))
    };
    let dz = qq_with(&model, &pl_pr, &identity, Some(&chain(&[("y_u", false), ("y_u", true)])), 0);
    assert!(!dz.is_zero());
    for (name, g) in [("zero", &zero), ("total derivative", &td), ("Dirac zero", &dz)] {
        // the producing fields: refused by name on every entry point
        let r = functional_is_zero(g, &model);
        assert!(not_independent(&r), "{name}: {r:?}");
        let r = functional_is_zero_in(g, &model, &ZeroFields::standard());
        assert!(not_independent(&r), "{name}: {r:?}");
        let r = zero_in_check(&model, g, &[], "a check").unwrap_err();
        assert!(r.to_string().contains("ZeroFieldsNotIndependent"), "{name}: {r}");
        let r = zero_in_check_in(&model, g, &[], "a check", &ZeroFields::standard());
        assert!(matches!(r, Err(OrderError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{name}: {r:?}");
        // independent fields: zero
        assert_eq!(functional_is_zero_in(g, &model, &independent()), Ok(true), "{name}");
        assert_eq!(zero_in_check_in(&model, g, &[], "a check", &independent()).ok(), Some(true), "{name}");
    }
    // the key difference and the text zero (the numeric route's fields): refused on equal keys and a zero text
    let x = parameter(&model, "y_u").unwrap().call((&a, &b));
    let r = decide_key_difference(&x, &x, &model, true, "D = [4]", &DecisionRule::interim(), None);
    assert!(matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    let r = decide_text_zero(&Atom::num(0), &model, &mut |_| Ok((true, "D = [4]".into())));
    assert!(matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    // numeric control: the one-family route keeps its fields
    let one = Model::builtin("sm_one_family").unwrap();
    assert_eq!(functional_is_zero(&zero, &one), Ok(true));
    assert_eq!(zero_in_check(&one, &zero, &[], "a check").ok(), Some(true));
}

// ------------------------------------------------------------------------------------------------- the step's fields

/// The order step's zero decisions take the step's fields (`orders::step_zero_fields`): `brst::vanishes` on a
/// written zero of a symbolic model DECIDES it on the fields after the reconstructions' window (no refusal
/// recorded), a non-zero object is not zero; the construction wrapper on the producing pair still refuses (its
/// guard is live), and a construction refusing its fields is `FieldsRefused`, never kept as not zero; the
/// numeric model keeps its fast path.
#[test]
fn brst_vanishes_decides_on_the_step_fields_of_a_symbolic_model() {
    use feynkit_renorm::{
        brst::vanishes,
        orders::{ConstructionZero, kept_by_refusal, zero_in_construction},
    };
    let model = sampled(4);
    let numeric = Model::builtin("sm_one_family").unwrap();
    let zero = LocalFunctional::default();
    assert!(vanishes(&numeric, &zero).unwrap());
    assert!(zero_in_check_in(&model, &zero, &[], "control", &feynkit_renorm::orders::step_zero_fields(&model)).unwrap());
    let control = zero_in_construction(&model, &zero, "control");
    assert!(
        matches!(control, ConstructionZero::FieldsRefused(ref reason) if reason.contains("ZeroFieldsNotIndependent")),
        "{control:?}"
    );
    let before = kept_by_refusal().len();
    assert!(vanishes(&model, &zero).unwrap());
    let x = qq(&model, &identity, Some(&chain(&[("y_u", false), ("y_u", true)])), 0);
    assert!(!vanishes(&model, &x).unwrap());
    let records = kept_by_refusal();
    assert!(
        !records[before..].iter().any(|s| s.contains("brst::vanishes")),
        "no refusal recorded on the step's fields: {:?}",
        &records[before..]
    );
}

/// `brst::prune` on a symbolic model: a class that is zero by Dirac algebra is DROPPED, decided on the step's fields
/// (no refusal recorded), as on the one-family control.
#[test]
fn brst_prune_drops_a_zero_class_of_a_symbolic_model_on_the_step_fields() {
    use feynkit_renorm::{brst::prune, orders::kept_by_refusal};
    let pl_pr = |s: &Atom, t: &Atom| {
        let u = fresh(&Space::Spinor);
        heads().pl.call((s, &u)) * heads().pr.call((&u, t))
    };
    let model = sampled(4);
    let dz = qq_with(&model, &pl_pr, &identity, Some(&chain(&[("y_u", false), ("y_u", true)])), 0);
    let before = kept_by_refusal().len();
    assert!(prune(&model, &dz).unwrap().is_zero());
    let records = kept_by_refusal();
    assert!(!records[before..].iter().any(|s| s.contains("brst::prune")), "{:?}", &records[before..]);
    let one = Model::builtin("sm_one_family").unwrap();
    assert!(prune(&one, &qq_with(&one, &pl_pr, &identity, None, 0)).unwrap().is_zero());
}

/// `orders::written_zero`, the one written-zero short cut of the decision helpers: the field check first.
#[test]
fn the_written_zero_short_cut_takes_the_field_check_first() {
    use feynkit_renorm::orders::written_zero;
    let model = sampled(4);
    let zero = LocalFunctional::default();
    let x = qq(&model, &identity, Some(&chain(&[("y_u", false), ("y_u", true)])), 0);
    for f in [&zero, &x] {
        let r = written_zero(&model, f, &ZeroFields::standard());
        assert!(matches!(r, Err(ZeroFieldsError::NotIndependent { .. })), "{r:?}");
    }
    assert_eq!(written_zero(&model, &zero, &independent()), Ok(true));
    assert_eq!(written_zero(&model, &x, &independent()), Ok(false));
    let one = Model::builtin("sm_one_family").unwrap();
    assert_eq!(written_zero(&one, &zero, &ZeroFields::standard()), Ok(true));
}

/// `mu_ladder::order_l::same_text_value` (equal texts are a written zero: decided on the step's fields) and
/// `key_zero_tests` (its own two rules on the standard field and the second): the comparison decides on a symbolic
/// model, the key tests refuse it.
#[test]
fn the_mu_ladder_value_comparison_decides_and_the_key_tests_refuse_a_symbolic_model() {
    use feynkit_renorm::mu_ladder::order_l::{key_zero_tests, same_text_value};
    let model = sampled(4);
    let x = qq(&model, &identity, Some(&chain(&[("y_u", false), ("y_u", true)])), 0);
    let t = x.density().expression().to_canonical_string();
    assert_eq!(same_text_value(&model, &t, &t), Ok(Some(true)));
    let one = Model::builtin("sm_one_family").unwrap();
    let y = qq(&one, &identity, None, 0);
    let u = y.density().expression().to_canonical_string();
    assert_eq!(same_text_value(&one, &u, &u), Ok(Some(true)));
    let r = key_zero_tests(&model, "", &[], None, None, false, 1).unwrap_err();
    assert!(r.contains("ZeroFieldsNotIndependent"), "{r}");
}

/// The zero tests that take ONE field: `fingerprint::is_zero` (also on a written zero), `Fingerprinter::vanishes`,
/// `GroupEvaluator::vanishes_modulo_group`: a symbolic model on a producing field is refused; an independent field
/// decides; the numeric controls are unchanged.
#[test]
fn the_single_field_zero_tests_refuse_a_producing_field_of_a_symbolic_model() {
    use feynkit_renorm::{
        fingerprint::{FingerprintError, Fingerprinter, ISign, is_zero},
        groups::explicit::GroupEvaluator,
    };
    let model = sampled(4);
    let zero = LocalFunctional::default();
    let x = qq(&model, &identity, Some(&chain(&[("y_u", false), ("y_u", true)])), 0);
    let p = verification_prime(4);
    for f in [&zero, &x] {
        let r = is_zero(&model, f, PrimeField::standard(), &[4], 3);
        assert!(matches!(r, Err(FingerprintError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    }
    assert!(is_zero(&model, &zero, p.clone(), &[4], 3).unwrap());
    assert!(!is_zero(&model, &x, p.clone(), &[4], 3).unwrap());
    let fp = Fingerprinter::new(&model, PrimeField::second(), 4).unwrap();
    let r = fp.vanishes(&x, 3, 0);
    assert!(matches!(r, Err(FingerprintError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    assert!(!Fingerprinter::new(&model, p.clone(), 4).unwrap().vanishes(&x, 3, 0).unwrap());
    let one = Model::builtin("sm_one_family").unwrap();
    assert!(is_zero(&one, &zero, PrimeField::standard(), &[4], 3).unwrap());
    // the group evaluator
    let h = heads();
    let g = Atom::var(factor_symbol("G"));
    let (aa, i, j, k) = (h.adj.call((&g, 1)), h.fund.call((&g, 2)), h.fund.call((&g, 3)), h.fund.call((&g, 4)));
    let cas = h.t.call((&aa, &i, &k)) * h.t.call((&aa, &k, &j)) - Atom::num(4) / Atom::num(3) * h.delta.call((&i, &j));
    let open = [i.clone(), j.clone()];
    let ev = GroupEvaluator::for_model(&model, PrimeField::standard(), ISign::Plus).unwrap();
    let r = ev.vanishes_modulo_group(&cas, &open);
    assert!(matches!(r, Err(FingerprintError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    let ev = GroupEvaluator::for_model(&model, p, ISign::Plus).unwrap();
    assert!(ev.vanishes_modulo_group(&cas, &open).unwrap());
    let sm = Model::builtin("sm").unwrap();
    let ev = GroupEvaluator::for_model(&sm, PrimeField::standard(), ISign::Plus).unwrap();
    assert!(ev.vanishes_modulo_group(&cas, &open).unwrap());
}

/// The private decision helpers (their public paths need a full order context): the source of each takes its
/// written-zero short cut through `orders::written_zero` (the field check) before its decision, and the caller
/// that short-cut a written zero in front of `decided_zero` no longer does. A planted bare short cut is found.
#[test]
fn the_decision_helpers_take_their_written_zero_short_cut_through_the_field_check() {
    let src = |file: &str| std::fs::read_to_string(format!("{}/src/{file}", env!("CARGO_MANIFEST_DIR"))).unwrap();
    // the text of `fn <name>(` up to the first `<decision>(` after it
    fn window<'a>(text: &'a str, name: &str, decision: &str) -> &'a str {
        let start = text.find(&format!("fn {name}(")).unwrap_or_else(|| panic!("fn {name}"));
        let end = start + text[start..].find(decision).unwrap_or_else(|| panic!("{decision} in {name}"));
        &text[start..end]
    }
    fn guarded(w: &str) -> bool {
        match (w.find("written_zero("), w.find(".is_zero()")) {
            (Some(g), Some(z)) => g < z,
            (Some(_), None) => true,
            (None, _) => false,
        }
    }
    let order_loop = src("order_loop.rs");
    let tree_side = src("tree_side.rs");
    let antighost = src("antighost.rs");
    for (file, text, name, decision) in [
        ("order_loop.rs", &order_loop, "decided_zero", "certified_zero_in("),
        ("tree_side.rs", &tree_side, "zero_counted", "certified_zero_in("),
        ("antighost.rs", &antighost, "zero", "zero_in_check_in("),
    ] {
        assert!(guarded(window(text, name, decision)), "{file}::{name}: a written-zero short cut without the field check");
    }
    let w = window(&order_loop, "tree_poles_off_the_fit_classes", "decided_zero(");
    assert!(!w.contains(".is_zero()"), "tree_poles_off_the_fit_classes short-cuts a written zero");
    // control: a planted bare short cut is found
    let planted = "fn decided_zero(model: &Model, f: &LocalFunctional) -> Result<bool> {\n    if f.is_zero() {\n        return Ok(true);\n    }\n    crate::orders::certified_zero(model, f)\n}\n";
    assert!(!guarded(window(planted, "decided_zero", "certified_zero(")));
}

/// The certified zero decision at its boundary (`orders::zero_in_check_certified`) decides a SYMBOLIC model on its
/// step's fields (`orders::step_zero_fields`) (the standard pair alone is refused by `ng_cert::admit_fields` on a
/// symbolic model, `ZeroFieldsNotTheStep`). A non-zero functional of `sm_ng` is decided non-zero, not refused, and its
/// record names the fields of the one function (exact::decision_fields), whose independent pair is the step's pair.
#[test]
fn the_certified_zero_decision_of_a_symbolic_model_takes_the_steps_fields() {
    use feynkit_renorm::certificate::{self, Boundary, Evidence, Identity, Verdict};
    let model = sampled(4);
    let step = feynkit_renorm::orders::step_zero_fields(&model).primes();
    let one: Vec<u64> = feynkit_renorm::exact::decision_fields().iter().map(|f| f.field.p()).collect();
    assert_eq!(&one[2..], &step[..], "the step's pair is the independent pair of the one function");
    certificate::set_producer_fields(&certificate::engine_and_fit_window(0).unwrap());
    certificate::set_recording(true);
    let _ = certificate::take();
    let x = qq(&model, &identity, Some(&chain(&[("y_u", false), ("y_u", true)])), 0);
    let id = Identity::new(Boundary::OrderCheck, "scope-check", "test", "order_check", &["class0".to_owned()]);
    let r = feynkit_renorm::orders::zero_in_check_certified(&model, &x, &[], id, "order_check");
    let records = certificate::take();
    certificate::set_recording(false);
    assert!(!format!("{r:?}").contains("ZeroFieldsNotTheStep"), "{r:?}");
    assert_eq!(r.ok(), Some(false), "a non-zero functional of sm_ng is decided non-zero");
    let c = records
        .iter()
        .find(|c| c.identity.check == "order_check")
        .expect("the decision's record");
    assert!(matches!(c.verdict, Verdict::Fails), "{:?}", c.verdict);
    match &c.evidence {
        Evidence::Modular { fields, .. } => {
            assert!(!fields.is_empty());
            let primes: Vec<u64> = fields.iter().map(|f| f.prime).collect();
            assert_eq!(primes[..], one[..primes.len()], "the fields of the one function, in order: {primes:?}");
        }
        other => panic!("a modular record expected: {other:?}"),
    }
}
