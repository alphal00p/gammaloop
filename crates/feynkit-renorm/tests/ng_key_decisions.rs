//! The `sm_ng` versions of the forest-key decisions: `dirac_basis::decide_key_difference_in` and
//! `decide_text_zero_in` take the fields of the zero route (a symbolic model refuses a producing field before
//! anything is evaluated) and the legs of the keys, split the object by flavour on those legs and decide every
//! flavour-free piece; the numeric route is unchanged.

use feynkit_renorm::{
    dirac_basis::{
        DecisionRule, ReduceError, ZeroDecision, decide_key_difference, decide_key_difference_in, decide_text_zero,
        decide_text_zero_in,
    },
    exact::{ZeroFields, ZeroFieldsError},
    fields::Space,
    flavour::{Letter, Structure},
    functional::{Density, LocalFunctional, Occurrence, factor_symbol, fresh, heads, parameter, standard_legs},
    orders::TermBound,
    spec::{Model, SamplingSize},
};
use symbolica::atom::{Atom, AtomCore};

fn sampled(minimum: usize) -> Model {
    Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin: 0 }).unwrap()
}

/// The step's fields of `sm_ng` (`orders::step_zero_fields`): a symbolic decision admits no other (this fixture
/// named `after_reconstruction(4)` before).
fn independent() -> ZeroFields {
    ZeroFields::after_reconstruction(feynkit_renorm::orders::SYMBOLIC_STEP_PRIMES)
}

fn chain(letters: &[(&str, bool)]) -> Structure {
    Structure {
        chains: vec![(
            0,
            letters.iter().map(|(n, d)| Letter { name: (*n).to_owned(), dagger: *d }).collect(),
            0,
        )],
        traces: vec![],
    }
}

/// `Qbar_(s,i,w,a) PL(s,t) colour(i, j) Q_(t,j,w,b)` times the tensor of `st` on `(a, b)` and `N_g^k` (the
/// fixture of `tests/ng_zero_route.rs`; `st = None`: a model without flavour slots).
fn qq(model: &Model, colour: &dyn Fn(&Atom, &Atom) -> Atom, st: Option<&Structure>, k: u32) -> LocalFunctional {
    let h = heads();
    let g = factor_symbol("G");
    let (s, t) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    let (i, j) = (h.fund.call((Atom::var(g), 501)), h.fund.call((Atom::var(g), 502)));
    let w = h.fund.call((Atom::var(factor_symbol("W")), 503));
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
    let mut c = h.pl.call((&s, &t)) * colour(&i, &j);
    if let Some(st) = st {
        c *= feynkit_renorm::bases::flavour_expression(model, st, std::slice::from_ref(&a), std::slice::from_ref(&b))
            .unwrap();
        for _ in 0..k {
            c *= Atom::var(parameter(model, "N_g").unwrap());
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

/// The key (the vertex function on the standard legs of `Qbar Q`) of a functional.
fn key(model: &Model, f: &LocalFunctional) -> Atom {
    let legs = standard_legs(model.fields(), &["Qbar", "Q"]).unwrap();
    f.vertex_function(model.fields(), &legs, true).unwrap()
}

#[test]
fn the_sm_ng_key_decisions_refuse_a_producing_field_and_decide_per_flavour_piece() {
    let model = sampled(4);
    let legs = standard_legs(model.fields(), &["Qbar", "Q"]).unwrap();
    let interim = DecisionRule::interim();
    let uu = chain(&[("y_u", false), ("y_u", true)]);
    let dd = chain(&[("y_d", false), ("y_d", true)]);
    let a = key(&model, &qq(&model, &identity, Some(&uu), 0));
    let b = key(&model, &qq(&model, &identity, Some(&dd), 0));
    // a producing field (the standard pair) is refused before anything is evaluated, by both
    let r = decide_key_difference_in(&a, &b, &model, &legs, false, "D = [4]", &interim, None, &ZeroFields::standard());
    assert!(matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    let r = decide_text_zero_in(&a, &model, &legs, &mut |_| Ok((false, "D = [4]".into())), &ZeroFields::standard());
    assert!(matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    // the numeric-route functions cannot decide a symbolic model's keys (the guard at the group step): why these exist
    let r = decide_key_difference(&a, &b, &model, false, "D = [4]", &interim, None);
    assert!(matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    let r = decide_text_zero(&a, &model, &mut |_| Ok((false, "D = [4]".into())));
    assert!(matches!(r, Err(ReduceError::ZeroFields(ZeroFieldsError::NotIndependent { .. }))), "{r:?}");
    // equal keys
    let d = decide_key_difference_in(&a, &a, &model, &legs, true, "D = [4]", &interim, None, &independent()).unwrap();
    assert!(matches!(d, ZeroDecision::Dimensions { zero: true, .. }), "{d:?}");
    // two words: not equal; the dimension rule claiming equality is a disagreement, refused by name
    let d = decide_key_difference_in(&a, &b, &model, &legs, false, "D = [4]", &interim, None, &independent()).unwrap();
    assert!(matches!(d, ZeroDecision::Dimensions { zero: false, .. }), "{d:?}");
    let r = decide_key_difference_in(&a, &b, &model, &legs, true, "D = [4]", &interim, None, &independent());
    assert!(matches!(r, Err(ReduceError::Disagree { exact: false, by_dimensions: true, .. })), "{r:?}");
    // words that coincide at one family (y_u y_u^dag y_d y_d^dag and y_d y_d^dag y_u y_u^dag) are told apart
    let ud = chain(&[("y_u", false), ("y_u", true), ("y_d", false), ("y_d", true)]);
    let du = chain(&[("y_d", false), ("y_d", true), ("y_u", false), ("y_u", true)]);
    let x = key(&model, &qq(&model, &identity, Some(&ud), 0));
    let y = key(&model, &qq(&model, &identity, Some(&du), 0));
    let d = decide_key_difference_in(&x, &y, &model, &legs, false, "D = [4]", &interim, None, &independent()).unwrap();
    assert!(matches!(d, ZeroDecision::Dimensions { zero: false, .. }), "{d:?}");
    // the powers of N_g are told apart
    let a1 = key(&model, &qq(&model, &identity, Some(&uu), 1));
    let d = decide_key_difference_in(&a1, &a, &model, &legs, false, "D = [4]", &interim, None, &independent()).unwrap();
    assert!(matches!(d, ZeroDecision::Dimensions { zero: false, .. }), "{d:?}");
    // zero only by the group algebra inside one flavour piece (N_g^1 [y_u y_u^dag]): the text decision, the bound
    // handed to the dimension rule is the pieces' (no hatted object)
    let cas = key(&model, &qq(&model, &casimir, Some(&uu), 1));
    let mut seen: Option<TermBound> = None;
    let d = decide_text_zero_in(&cas, &model, &legs, &mut |b| {
        seen = Some(b);
        Ok((true, "D = [4]".into()))
    }, &independent())
    .unwrap();
    assert!(matches!(d, ZeroDecision::Dimensions { zero: true, .. }), "{d:?}");
    assert!(seen.is_some_and(|b| !b.hatted), "{seen:?}");
    // a non-zero piece of another word beside it: non-zero, and a dimension rule saying zero is refused
    let sum = &cas + &b;
    let d = decide_text_zero_in(&sum, &model, &legs, &mut |_| Ok((false, "D = [4]".into())), &independent()).unwrap();
    assert!(matches!(d, ZeroDecision::Dimensions { zero: false, .. }), "{d:?}");
    let r = decide_text_zero_in(&sum, &model, &legs, &mut |_| Ok((true, "D = [4]".into())), &independent());
    assert!(matches!(r, Err(ReduceError::Disagree { exact: false, by_dimensions: true, .. })), "{r:?}");
}

#[test]
fn the_numeric_route_decides_as_before_on_its_fields() {
    let one = Model::builtin("sm_one_family").unwrap();
    let legs = standard_legs(one.fields(), &["Qbar", "Q"]).unwrap();
    let interim = DecisionRule::interim();
    let cas = key(&one, &qq(&one, &casimir, None, 0));
    let id = key(&one, &qq(&one, &identity, None, 0));
    for (x, y, want) in [(&cas, &Atom::Zero, true), (&id, &Atom::Zero, false), (&id, &id, true)] {
        let old = decide_key_difference(x, y, &one, want, "D = [4]", &interim, None).unwrap();
        let new = decide_key_difference_in(x, y, &one, &legs, want, "D = [4]", &interim, None, &ZeroFields::standard())
            .unwrap();
        assert_eq!(format!("{old:?}"), format!("{new:?}"));
        let old = decide_text_zero(&(x - y), &one, &mut |_| Ok((want, "D = [4]".into()))).unwrap();
        let new =
            decide_text_zero_in(&(x - y), &one, &legs, &mut |_| Ok((want, "D = [4]".into())), &ZeroFields::standard())
                .unwrap();
        assert_eq!(format!("{old:?}"), format!("{new:?}"));
    }
}
