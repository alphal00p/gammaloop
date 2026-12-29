//! Tests of the open-slot algebra and the index bookkeeping
//! ([`super::open_slots`]): each case is a small prefactor with two open
//! slots, contracted by a full metric of a table; the bookkept value must
//! equal the present path's value (the scheme's algebra on the contracted
//! object), compared by [`super::prefactor::difference_is_zero`] with `eps`
//! and `eta` independent.

use eyre::Result;
use idenso::{
    dirac::{AGS, BMHV},
    epsilon::EPSILON_SYMBOL,
    gamma, gamma5,
    representations::Bispinor,
};
use spenso::{
    network::library::symbolic::ETS,
    structure::representation::{Minkowski, RepName},
    trace,
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, symbol,
};

use super::{
    open_slots::{Outcome, TableTerm, contract_term, normal_form, parse_factor, prefactor_results},
    prefactor::{
        SLOT_CHART, TABLE_CHART, difference_is_zero, external_dots_in_components, finish_labels,
        release_reserved_labels,
    },
};
use crate::{
    initialisation::test_initialise,
    utils::{GS, load_generic_model},
    uv::{
        BmhvSchemeSettings, BmhvSymbols, LorentzError, UVgenerationSettings, UvLorentzScheme,
        lorentz::LorentzCtx,
    },
};

fn bmhv_ctx() -> Result<LorentzCtx> {
    let settings = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            symbols: Some(BmhvSymbols {
                epsilon: "eps".into(),
                dimension: "d".into(),
                hat_dimension: "dh".into(),
                evanescent_tag: "eta".into(),
            }),
            ..Default::default()
        }),
        ..Default::default()
    };
    Ok(LorentzCtx::new(&settings, &load_generic_model("scalars"))?)
}

fn slot(i: i64) -> Atom {
    function!(GS.uvaind, SLOT_CHART, i)
}

fn full(label: &Atom) -> Atom {
    Minkowski {}.new_rep(GS.dim).to_symbolic([label.clone()])
}

fn q(n: i64, rep: Atom) -> Atom {
    function!(GS.emr_mom, n, rep)
}

/// The table term `g(mink(d, s_0), mink(d, s_1))` (no loop scalar, factor 1).
fn metric_table(lorentz: &LorentzCtx) -> TableTerm {
    let hat = lorentz.hatted_dimension().unwrap();
    let g = function!(ETS.metric, full(&slot(0)), full(&slot(1)));
    TableTerm {
        exponents: Vec::new(),
        args: vec![slot(0), slot(1)],
        metrics: vec![parse_factor(g.as_view(), hat)],
        coefficient: Atom::num(1),
        clean: true,
        rest: g.clone(),
        pairing: 0,
        objects: g,
    }
}

/// The value of `prefactor` contracted with the metric table by the new
/// path (bookkept terms regulated, fallback terms through the present
/// algebra), the present path's value, and the counts (bookkept, fallback).
fn both_paths(lorentz: &LorentzCtx, prefactor: &Atom) -> Result<(Atom, Atom, usize, usize)> {
    let hat = lorentz.hatted_dimension().unwrap();
    let table = metric_table(lorentz);
    let mut done = Vec::new();
    let mut fallback = Vec::new();
    for (coefficient, terms, _) in prefactor_results(lorentz, prefactor, 2)? {
        for term in terms.iter() {
            match contract_term(term, &coefficient, &table, hat) {
                Outcome::Zero => {}
                Outcome::Done(c, s) => done.push(c * s),
                Outcome::Fallback(w) => fallback.push(w),
            }
        }
    }
    let (n_done, n_fallback) = (done.len(), fallback.len());
    let mut new = lorentz.regulate_reduced(&Atom::add_many(done))?;
    if !fallback.is_empty() {
        new += lorentz.reduce_prefactor(&Atom::add_many(fallback))?;
    }
    let old = lorentz.reduce_prefactor(&(prefactor.clone() * &table.rest))?;
    Ok((new, old, n_done, n_fallback))
}

fn assert_equal(lorentz: &LorentzCtx, new: &Atom, old: &Atom) -> Result<()> {
    let difference = difference_is_zero(lorentz, &(new.clone() - old))?;
    assert!(
        difference.is_none(),
        "new {new}\nold {old}\ndifference {difference:?}"
    );
    Ok(())
}

#[test]
fn chiral_trace_with_a_split_pair_gives_the_same_tag() -> Result<()> {
    test_initialise().unwrap();
    let lorentz = bmhv_ctx()?;
    let x = Atom::var(symbol!("open_slots_tests::x"));
    let spin = idenso::bis!(4);
    let word = |chiral: bool| {
        let mut matrices = Vec::new();
        if chiral {
            matrices.push(gamma5!());
        }
        matrices.extend([
            gamma!(full(&slot(0))),
            gamma!(full(&x)),
            gamma!(full(&slot(1))),
            gamma!(full(&x)),
        ]);
        trace!(spin.clone(); matrices)
    };
    let prefactor = word(false) - word(true);
    let (new, old, done, fallback) = both_paths(&lorentz, &prefactor)?;
    assert!(done > 0, "the rules were not used");
    assert_eq!(fallback, 0);
    let eta = lorentz.evanescent_tag().unwrap();
    assert!(old.contains_symbol(eta), "the tag appears: {old}");
    assert_equal(&lorentz, &new, &old)?;
    // the check separates eta from eps: eta -> eps in the value is a difference
    let wrong = new.replace(Atom::var(eta)).with(Atom::var(GS.dim_epsilon));
    assert!(difference_is_zero(&lorentz, &(wrong - &old))?.is_some());
    Ok(())
}

#[test]
fn full_trace_alone_gives_four_plus_the_tag() -> Result<()> {
    test_initialise().unwrap();
    let lorentz = bmhv_ctx()?;
    let spin = idenso::bis!(4);
    let prefactor = trace!(spin; [gamma!(full(&slot(0))), gamma!(full(&slot(1)))]);
    let (new, old, done, _) = both_paths(&lorentz, &prefactor)?;
    assert!(done > 0);
    assert_equal(&lorentz, &new, &old)?;
    Ok(())
}

#[test]
fn bosonic_metric_closes_in_d_and_vectors_give_scalar_products() -> Result<()> {
    test_initialise().unwrap();
    let lorentz = bmhv_ctx()?;
    let g = function!(ETS.metric, full(&slot(0)), full(&slot(1)));
    let (new, old, done, fallback) = both_paths(&lorentz, &g)?;
    assert_eq!((done, fallback), (1, 0));
    assert_equal(&lorentz, &new, &old)?;
    // d, not 4 + dh: after the substitution 4 - 2 eps
    assert_eq!(
        new.expand(),
        (Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon)).expand()
    );
    let vectors = q(1, full(&slot(0))) * q(2, full(&slot(1)));
    let (new, old, done, fallback) = both_paths(&lorentz, &vectors)?;
    assert_eq!((done, fallback), (1, 0));
    assert_equal(&lorentz, &new, &old)?;
    Ok(())
}

#[test]
fn barred_and_hatted_parts_never_meet() -> Result<()> {
    test_initialise().unwrap();
    let lorentz = bmhv_ctx()?;
    let hat = lorentz.hatted_dimension().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let hat_rep = Minkowski {}.new_rep(hat);
    let (x, y) = (
        Atom::var(symbol!("open_slots_tests::y1")),
        Atom::var(symbol!("open_slots_tests::y2")),
    );
    // pbar_1^{s0} phat_2^{s1}: zero on g(s0, s1)
    let mixed = function!(BMHV.bar, full(&slot(0)), bar4.to_symbolic([x.clone()]))
        * q(1, bar4.to_symbolic([x.clone()]))
        * function!(BMHV.hat, full(&slot(1)), hat_rep.to_symbolic([y.clone()]))
        * q(2, hat_rep.to_symbolic([y.clone()]));
    let table = metric_table(&lorentz);
    let parsed = super::open_slots::prefactor_results(&lorentz, &mixed, 2)?;
    for (c, terms, _) in &parsed {
        for term in terms.iter() {
            assert!(matches!(contract_term(term, c, &table, hat), Outcome::Zero));
        }
    }
    // gbar(s0, s1) through two embeddings: trace 4; ghat: trace dh -> -2 eta
    let eta = lorentz.evanescent_tag().unwrap();
    for (embedding, rep, expected) in [
        (BMHV.bar, bar4, Atom::num(4)),
        (BMHV.hat, hat_rep, Atom::num(-2) * Atom::var(eta)),
    ] {
        let metric = function!(embedding, full(&slot(0)), rep.to_symbolic([x.clone()]))
            * function!(embedding, full(&slot(1)), rep.to_symbolic([x.clone()]));
        let (new, old, done, fallback) = both_paths(&lorentz, &metric)?;
        assert_eq!((done, fallback), (1, 0));
        assert_equal(&lorentz, &new, &old)?;
        assert_eq!(new.expand(), expected.expand());
    }
    Ok(())
}

#[test]
fn levi_civita_on_a_symmetric_pair_vanishes() -> Result<()> {
    test_initialise().unwrap();
    let lorentz = bmhv_ctx()?;
    let bar4 = Minkowski {}.new_rep(4);
    let [a, b, c, e] =
        ["a", "b", "c", "e"].map(|n| Atom::var(symbol!(format!("open_slots_tests::{n}"))));
    let prefactor = function!(
        *EPSILON_SYMBOL,
        bar4.to_symbolic([a.clone()]),
        bar4.to_symbolic([b.clone()]),
        bar4.to_symbolic([c.clone()]),
        bar4.to_symbolic([e.clone()])
    ) * function!(BMHV.bar, full(&slot(0)), bar4.to_symbolic([a.clone()]))
        * function!(BMHV.bar, full(&slot(1)), bar4.to_symbolic([b.clone()]))
        * q(1, bar4.to_symbolic([c.clone()]))
        * q(2, bar4.to_symbolic([e.clone()]));
    let (new, old, _, _) = both_paths(&lorentz, &prefactor)?;
    assert!(new.expand().is_zero(), "{new}");
    assert_equal(&lorentz, &new, &old)?;
    Ok(())
}

#[test]
fn normal_form_renames_bound_labels_only() -> Result<()> {
    test_initialise().unwrap();
    let spin = idenso::bis!(4);
    let (x, y) = (
        Atom::var(symbol!("open_slots_tests::x")),
        Atom::var(symbol!("open_slots_tests::z")),
    );
    let word = |label: &Atom| trace!(spin.clone(); [gamma!(full(&slot(0))), gamma!(full(label)), gamma!(full(&slot(1))), gamma!(full(label))]);
    let (kx, _) = normal_form(&word(&x)).unwrap();
    let (ky, _) = normal_form(&word(&y)).unwrap();
    assert_eq!(kx, ky, "equal up to a bound label: one key");
    // one label atom in two representations (spinor and colour of one end):
    // open in each, kept
    let shared = Atom::var(symbol!("open_slots_tests::end"));
    let bis = idenso::representations::Bispinor {}.new_rep(4);
    let other = Atom::var(symbol!("open_slots_tests::other"));
    let monomial = function!(
        idenso::dirac::AGS.gamma,
        bis.to_symbolic([shared.clone()]),
        bis.to_symbolic([other.clone()]),
        full(&slot(0))
    ) * function!(
        symbol!("open_slots_tests::colour_tensor"),
        idenso::representations::ColorFundamental {}
            .new_rep(3)
            .to_symbolic([shared.clone()])
    );
    let (_, normalized) = normal_form(&monomial).unwrap();
    assert!(
        normalized.contains_symbol(symbol!("open_slots_tests::end")),
        "{normalized}"
    );
    Ok(())
}

fn bmhv_ctx_with_split_limit(limit: usize) -> Result<LorentzCtx> {
    let settings = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            symbols: Some(BmhvSymbols {
                epsilon: "eps".into(),
                dimension: "d".into(),
                hat_dimension: "dh".into(),
                evanescent_tag: "eta".into(),
            }),
            max_split_gammas: limit,
            ..Default::default()
        }),
        ..Default::default()
    };
    Ok(LorentzCtx::new(&settings, &load_generic_model("scalars"))?)
}

/// A loop momentum inside an unknown function is refused by name, not evaluated as if it were
/// absent; the understood forms pass.
#[test]
fn a_loop_momentum_inside_an_unknown_function_is_refused() {
    test_initialise().unwrap();
    let s = &vakint::symbols::S;
    let term = |numerator: Atom| {
        vakint::VakintExpression(vec![vakint::VakintTerm {
            integral: Atom::var(symbol!("open_slots_tests::integral")),
            numerator,
            vectors: Vec::new(),
        }])
    };
    let unknown = function!(
        symbol!("open_slots_tests::foo"),
        function!(s.dot, function!(s.k, 1), function!(s.p, 1))
    );
    // `gamma(k) k^mu` has rank two in `k`, and the tensor reduction would see one of them
    let ends = [1, 2].map(|end| Bispinor {}.new_rep(4).to_symbolic([Atom::num(end)]));
    let full = Minkowski {}.new_rep(GS.dim);
    let momentum = function!(s.k, 1, full.to_symbolic([]));
    let slash = function!(AGS.gamma, &ends[0], &ends[1], momentum)
        * function!(s.k, 1, full.to_symbolic([Atom::num(3)]));
    for hidden in [unknown, slash] {
        let error = super::prefactor::collect(&term(hidden))
            .err()
            .expect("refused");
        assert!(
            error
                .to_string()
                .contains("a loop momentum inside a factor"),
            "{error}"
        );
    }
    let understood = function!(s.dot, function!(s.k, 1), function!(s.k, 1)).pow(Atom::num(2))
        * function!(s.dot, function!(s.p, 1), function!(s.k, 2));
    assert!(super::prefactor::collect(&term(understood)).is_ok());
}

/// (verifier `release`) A node value leaves with no label of the pipeline's
/// charts and fresh names for them, consistently within the value.
#[test]
fn node_values_release_the_pipeline_labels() {
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let open = Atom::var(symbol!("open_slots_tests::open"));
    let (a, b) = (
        slot(0),
        function!(GS.uvaind, super::open_slots::NORMAL_CHART, 1),
    );
    let value = function!(
        ETS.metric,
        bar4.to_symbolic([a.clone()]),
        bar4.to_symbolic([b.clone()])
    ) * q(1, bar4.to_symbolic([a.clone()]))
        * q(2, bar4.to_symbolic([b.clone()]))
        * q(3, bar4.to_symbolic([open.clone()]));
    let first = super::prefactor::release_reserved_labels(&value).unwrap();
    let second = super::prefactor::release_reserved_labels(&value).unwrap();
    let text = first.to_canonical_string();
    assert!(!text.contains("65535") && !text.contains("65533"), "{text}");
    assert!(
        first.contains_symbol(symbol!("open_slots_tests::open")),
        "{text}"
    );
    assert_ne!(first, second, "fresh names at each release");
    // consistent: the metric still joins the two vectors
    assert_eq!(
        super::open_slots::normal_form(&first).map(|(_, n)| n),
        super::open_slots::normal_form(&second).map(|(_, n)| n)
    );
}

/// The external scalar product `p1.p2` in components as Vakint's restored result holds it: the pair of the label
/// `uvind(7, 60001)`, a number that a sibling with the same topology order 7 has too.
fn external_pair() -> Atom {
    let s = &vakint::symbols::S;
    let dot = function!(s.dot, function!(s.p, 1), function!(s.p, 2));
    let pair = external_dots_in_components(&dot, 60_000);
    super::integrated::Integrated::restore_numerator(pair, 7)
}

/// Whether the excerpt `shown` of a refusal shows the label `text`, or is the start of a longer term of `value` that
/// holds it. A released slot has a new number each time ([`release_reserved_labels`]): these numbers are left out.
fn shows_the_term_of(shown: &str, text: &str, value: &Atom) -> bool {
    let unnumbered = |text: &str| -> String {
        text.split("::dummy(")
            .enumerate()
            .map(|(n, part)| match n {
                0 => part.to_owned(),
                _ => format!("::dummy({}", part.trim_start_matches(|c: char| c.is_ascii_digit())),
            })
            .collect()
    };
    let starts = |whole: String| {
        whole.contains(text)
            && whole.chars().count() > 400
            && shown.chars().count() == 400
            && unnumbered(&whole).starts_with(&unnumbered(shown))
    };
    let released = release_reserved_labels(value).expect("no name stands for two sums");
    shown.contains(text)
        || match released.as_view() {
            AtomView::Add(sum) => sum.iter().any(|term| starts(term.to_canonical_string())),
            whole => starts(whole.to_canonical_string()),
        }
}

/// A label `uvind(topology order, j)` of the restored numerator is refused by name, with the term that holds it, when a
/// node's value of the direct method is finished: an open one behind the algebra after the integration, alone and beside
/// a colour factor; the pair of an external scalar product that this algebra did not contract; one argument only; the
/// charts next to the four, once behind a slot and beside a longer term without a label, whose excerpt is not taken for
/// the one of the label. The tagged method keeps its path: the value comes back as it is.
#[test]
fn unreleased_label_of_a_finished_node_is_refused() -> Result<()> {
    test_initialise()?;
    let direct = crate::uv::open_contractions_tests::direct()?;
    let none = crate::uv::index_guards::Names::default();
    let tagged = bmhv_ctx()?;
    let restored = |value: Atom| super::integrated::Integrated::restore_numerator(value, 7);
    let open = function!(vakint::symbols::S.p, 1, 3);
    let coad = |n: i64| function!(symbol!("spenso::coad"), 8, function!(GS.hedgeaind, n, 1));
    let colour = function!(idenso::color::CS.f, coad(1), coad(2), coad(3));
    let x = Atom::var(symbol!("open_slots_tests::x"));
    let label = |chart: i64, j: i64| function!(GS.uvaind, chart, j);
    let hidden = q(1, full(&slot(0))) * q(2, full(&label(65_531, 0)));
    let other = q(3, full(&slot(1))) * q(4, full(&slot(2)));
    let excerpt = |value: &Atom| -> String {
        let released = release_reserved_labels(value).expect("no name stands for two sums");
        let released = released.to_canonical_string();
        released.chars().take(400).collect()
    };
    let (text, sum) = (label(65_531, 0).to_canonical_string(), &hidden + &other);
    assert!(shows_the_term_of(&excerpt(&hidden), &text, &sum));
    assert!(excerpt(&other).chars().count() == 400 && !excerpt(&hidden).contains(&text));
    assert!(!shows_the_term_of(&excerpt(&other), &text, &sum));
    for (value, label) in [
        (
            direct.after_integration(restored(open.clone() + &x))?,
            label(7, 3),
        ),
        (
            direct.after_integration(restored(colour * open))?,
            label(7, 3),
        ),
        (external_pair() + &x, label(7, 60_001)),
        (
            q(1, full(&function!(GS.uvaind, 7))),
            function!(GS.uvaind, 7),
        ),
        (sum, label(65_531, 0)),
        (q(1, full(&label(65_536, 1))), label(65_536, 1)),
    ] {
        let text = label.to_canonical_string();
        let error =
            finish_labels(&value, &direct, &none).expect_err("a label that the release keeps");
        match error.downcast_ref::<LorentzError>() {
            Some(LorentzError::UnreleasedLabel { label, term }) => {
                assert_eq!(*label, text);
                // the term is an excerpt of 400 characters, which can end before the label
                assert!(
                    shows_the_term_of(term, &text, &value) && !term.contains("open_slots_tests"),
                    "{term}"
                );
            }
            _ => panic!("{error:?}"),
        }
        if !value.to_canonical_string().contains("65535") {
            assert_eq!(finish_labels(&value, &tagged, &none)?, value);
        }
    }
    Ok(())
}

/// The labels of the four charts pass, and the finished value is the one of [`release_reserved_labels`] alone: the same
/// bytes once the fresh labels, numbered by a counter of the process, are counted from zero. A value without a label
/// comes back as it is, and so does an external scalar product once the algebra after the integration has contracted it.
#[test]
fn unreleased_label_check_accepts_the_four_charts() -> Result<()> {
    test_initialise()?;
    let direct = crate::uv::open_contractions_tests::direct()?;
    let none = crate::uv::index_guards::Names::default();
    let bar = |label: Atom| Minkowski {}.new_rep(4).to_symbolic([label]);
    let charts = [
        SLOT_CHART,
        TABLE_CHART,
        super::open_slots::NORMAL_CHART,
        super::open_slots::OPEN_CHART,
    ];
    let free = q(9, bar(Atom::var(symbol!("open_slots_tests::open"))));
    let value = charts
        .iter()
        .zip(1i64..)
        .fold(free.clone(), |product, (chart, n)| {
            product * q(n, bar(function!(GS.uvaind, *chart, n)))
        });
    let counted = |value: &Atom| {
        let mut fresh = Vec::new();
        value.as_view().visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == GS.dummyaind
            {
                fresh.push((isize::try_from(f.get(0)).unwrap(), part.to_owned()));
            }
            true
        });
        fresh.sort_by_key(|(n, _)| *n);
        assert_eq!(fresh.len(), charts.len(), "{value}");
        fresh
            .iter()
            .zip(0i64..)
            .fold(value.clone(), |value, ((_, label), n)| {
                value
                    .replace(label.clone())
                    .with(function!(GS.dummyaind, n))
            })
    };
    let before = release_reserved_labels(&value)?;
    let after = finish_labels(&value, &direct, &none)?;
    assert!(!after.contains_symbol(GS.uvaind), "{after}");
    assert_eq!(counted(&after), counted(&before));
    assert_eq!(finish_labels(&free, &direct, &none)?, free);
    let pair = external_pair();
    assert!(pair.contains_symbol(GS.uvaind), "{pair}");
    let contracted = direct.after_integration(pair)?;
    assert!(!contracted.is_zero());
    assert_eq!(finish_labels(&contracted, &direct, &none)?, contracted);
    Ok(())
}

/// (verifier `label`) Two different contractions between loop momenta keep
/// two different labels.
#[test]
fn loop_contractions_keep_distinct_labels() {
    test_initialise().unwrap();
    let s = &vakint::symbols::S;
    let (x, y) = (
        Atom::var(symbol!("open_slots_tests::lx")),
        Atom::var(symbol!("open_slots_tests::ly")),
    );
    let k = |i: i64, l: &Atom| function!(s.k, i, full(l));
    let monomial = k(1, &x) * k(2, &x) * k(1, &y) * k(3, &y);
    let written = super::prefactor::loop_labels_as_dot_dummies(&monomial);
    let mut dummies: Vec<Atom> = Vec::new();
    written.as_view().visitor(&mut |part| {
        if let symbolica::atom::AtomView::Fun(f) = part
            && f.get_symbol() == s.dot_dummy_ind
        {
            let d = part.to_owned();
            if !dummies.contains(&d) {
                dummies.push(d);
            }
            return false;
        }
        true
    });
    assert_eq!(dummies.len(), 2, "{written}");
}

/// (verifier `algerr`) A refusal of the scheme's algebra inside the memos
/// is returned every time, never stored as a value.
#[test]
fn a_refusal_of_the_algebra_is_never_memoised() -> Result<()> {
    test_initialise().unwrap();
    let lorentz = bmhv_ctx_with_split_limit(1)?;
    let x = Atom::var(symbol!("open_slots_tests::xr"));
    let spin = idenso::bis!(4);
    let word = trace!(spin; [gamma5!(), gamma!(full(&slot(0))), gamma!(full(&x)), gamma!(full(&slot(1))), gamma!(full(&x))]);
    for _ in 0..2 {
        assert!(prefactor_results(&lorentz, &word, 2).is_err());
        assert!(
            lorentz
                .reduce_prefactor(
                    &(word.clone() * function!(ETS.metric, full(&slot(0)), full(&slot(1))))
                )
                .is_err()
        );
    }
    Ok(())
}

/// The Levi-Civita tensor on a symmetric pair is zero (the rule the
/// pipeline applies after every algebra call).
#[test]
fn levi_civita_on_symmetric_pairs_is_recognised() {
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let [a, b, c, e] =
        ["sa", "sb", "sc", "se"].map(|n| Atom::var(symbol!(format!("open_slots_tests::{n}"))));
    let eps = function!(
        *EPSILON_SYMBOL,
        bar4.to_symbolic([a.clone()]),
        bar4.to_symbolic([b.clone()]),
        bar4.to_symbolic([c.clone()]),
        bar4.to_symbolic([e.clone()])
    );
    let vanishes = super::open_slots::vanishes_by_antisymmetry;
    let metric = eps.clone()
        * function!(
            ETS.metric,
            bar4.to_symbolic([a.clone()]),
            bar4.to_symbolic([b.clone()])
        );
    assert!(vanishes(metric.as_view()));
    let same =
        eps.clone() * q(1, bar4.to_symbolic([a.clone()])) * q(1, bar4.to_symbolic([c.clone()]));
    assert!(vanishes(same.as_view()));
    let different = eps * q(1, bar4.to_symbolic([a])) * q(2, bar4.to_symbolic([c]));
    assert!(!vanishes(different.as_view()));
}

/// A memo over its byte budget is cleared before the insert (the eviction
/// of every process-wide memo of the pipeline), and holds the new entry.
#[test]
fn a_memo_over_its_budget_is_cleared_before_the_insert() {
    let budget = super::open_slots::MemoBudget::new();
    let mut memo: std::collections::HashMap<u32, u32> = std::collections::HashMap::new();
    let cap = super::open_slots::memo_cap_bytes();
    super::open_slots::insert_within_budget(&mut memo, &budget, 1, 10, cap / 2);
    super::open_slots::insert_within_budget(&mut memo, &budget, 2, 20, cap / 4);
    assert_eq!(memo.len(), 2);
    super::open_slots::insert_within_budget(&mut memo, &budget, 3, 30, cap / 2);
    assert_eq!(memo.len(), 1, "cleared, then the new entry");
    assert_eq!(memo.get(&3), Some(&30));
    assert_eq!(budget.clears.load(std::sync::atomic::Ordering::Relaxed), 1);
}

/// A fixed component `cind(0)` / `find(0)` must never be contracted into a dimension trace (`4`),
/// zeroed by antisymmetry, or renamed by WL.
#[test]
fn concrete_component_index_is_not_traced_or_renamed() -> Result<()> {
    test_initialise().unwrap();
    let lorentz = bmhv_ctx()?;
    let hat = lorentz.hatted_dimension().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let c0 = function!(spenso::structure::abstract_index::AIND_SYMBOLS.cind, 0);
    let c1 = function!(spenso::structure::abstract_index::AIND_SYMBOLS.cind, 1);
    let g_c00 = function!(
        ETS.metric,
        bar4.to_symbolic([c0.clone()]),
        bar4.to_symbolic([c0.clone()])
    );
    assert!(matches!(
        parse_factor(g_c00.as_view(), hat).kind,
        super::open_slots::Kind::Opaque
    ));
    let parsed = super::open_slots::parse_monomial(&g_c00, hat);
    assert!(parsed.has_pow, "concrete slot must mark monomial unsupported for partial contraction");
    assert!(matches!(
        super::open_slots::contract_slots_partially(&parsed, &[], hat),
        super::open_slots::PartialContraction::Fallback
    ));
    assert!(normal_form(&g_c00).is_none());
    assert!(super::open_slots::all_labels_renamed_fast(&g_c00).is_none());
    assert!(super::open_slots::bound_normal_form(&g_c00).is_none());

    let [c, e] = ["bc", "be"].map(|n| Atom::var(symbol!(format!("open_slots_tests::{n}"))));
    let eps_concrete = function!(
        *EPSILON_SYMBOL,
        bar4.to_symbolic([c0.clone()]),
        bar4.to_symbolic([c1.clone()]),
        bar4.to_symbolic([c]),
        bar4.to_symbolic([e])
    ) * function!(
        ETS.metric,
        bar4.to_symbolic([c0]),
        bar4.to_symbolic([c1])
    );
    assert!(
        !super::open_slots::vanishes_by_antisymmetry(eps_concrete.as_view()),
        "fixed components are not summed and must not trigger antisymmetry zero"
    );
    Ok(())
}

/// Antisymmetry shortcut requires matching dimension and exact pairwise multiplicity == 2 in that
/// space.
#[test]
fn antisymmetry_shortcut_respects_dimension_and_multiplicity() {
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let full_d = Minkowski {}.new_rep(GS.dim);
    let [a, b, c, e] =
        ["xa", "xb", "xc", "xe"].map(|n| Atom::var(symbol!(format!("open_slots_tests::{n}"))));
    let eps = function!(
        *EPSILON_SYMBOL,
        bar4.to_symbolic([a.clone()]),
        bar4.to_symbolic([b.clone()]),
        bar4.to_symbolic([c.clone()]),
        bar4.to_symbolic([e.clone()])
    );
    let wrong_dim_metric = eps.clone()
        * function!(
            ETS.metric,
            full_d.to_symbolic([a.clone()]),
            full_d.to_symbolic([b.clone()])
        );
    assert!(
        !super::open_slots::vanishes_by_antisymmetry(wrong_dim_metric.as_view()),
        "metric in another dimension must not zero a barred Levi-Civita"
    );
    let triple_index = eps
        * function!(
            ETS.metric,
            bar4.to_symbolic([a.clone()]),
            bar4.to_symbolic([b])
        )
        * q(1, bar4.to_symbolic([a]));
    assert!(
        !super::open_slots::vanishes_by_antisymmetry(triple_index.as_view()),
        "invalid triple occurrence must be declined, not silently zeroed"
    );
}

/// `Add` alternatives infer free ports per summand, mismatched `Add` is declined, and dualizable
/// colour variance is checked.
#[test]
fn typed_slot_classifier_handles_add_alternatives_and_variance() {
    use idenso::representations::{Bispinor, ColorFundamental};
    use spenso::structure::abstract_index::AIND_SYMBOLS;
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let spin = Bispinor {}.new_rep(4);
    let x = Atom::var(symbol!("open_slots_tests::add_x"));
    let y = Atom::var(symbol!("open_slots_tests::add_y"));
    let a = Atom::var(symbol!("open_slots_tests::add_a"));
    let b = Atom::var(symbol!("open_slots_tests::add_b"));
    let i = Atom::var(symbol!("open_slots_tests::add_i"));
    let j = Atom::var(symbol!("open_slots_tests::add_j"));

    // Tr[(x gamma^a + y gamma^a) gamma^b]: `a` and `b` are BOTH open.
    let g_a = function!(
        idenso::dirac::AGS.gamma,
        spin.to_symbolic([i.clone()]),
        spin.to_symbolic([j.clone()]),
        bar4.to_symbolic([a.clone()])
    );
    let g_b = function!(
        idenso::dirac::AGS.gamma,
        spin.to_symbolic([j]),
        spin.to_symbolic([i]),
        bar4.to_symbolic([b.clone()])
    );
    let expr = (x * &g_a + y * &g_a) * &g_b;
    let open = super::open_slots::open_slot_interface(expr.as_view())
        .expect("matching Add alternatives must classify cleanly");
    assert_eq!(open.len(), 2, "both a and b must be open, got {open:?}");
    let (_, back) = super::open_slots::all_labels_renamed_fast(&expr)
        .expect("all_labels_renamed_fast must accept matching Add alternatives");
    let origs: std::collections::HashSet<Atom> = back.into_iter().map(|(_, v)| v).collect();
    assert!(origs.contains(&a) && origs.contains(&b));

    // Mismatched Add: gamma^a + gamma^b must be declined.
    let mismatch = g_a + g_b;
    assert!(super::open_slots::classify_typed_slots(mismatch.as_view(), false).is_none());

    // Dualizable colour slots: cof(3, k) * dind(cof(3, k)) is bound; cof * cof is declined.
    let cof = ColorFundamental {}.new_rep(3);
    let k = Atom::var(symbol!("open_slots_tests::col_k"));
    let valid_col = cof.to_symbolic([k.clone()]) * function!(AIND_SYMBOLS.dind, cof.to_symbolic([k.clone()]));
    let summary = super::open_slots::classify_typed_slots(valid_col.as_view(), false)
        .expect("complementary dualizable pair is valid");
    assert_eq!(summary.roles.len(), 1);
    assert!(matches!(
        summary.roles.values().next(),
        Some(super::open_slots::SlotRole::Bound)
    ));
    let invalid_col = function!(ETS.metric, cof.to_symbolic([k.clone()]), cof.to_symbolic([k]));
    assert!(
        super::open_slots::classify_typed_slots(invalid_col.as_view(), false).is_none(),
        "two base dualizable slots do not form a valid contraction"
    );
}

/// Distinct hatted dimensions (`dh1`, `dh2`) and high-to-low `max_split_gammas` caps never
/// cross-contaminate across calls or threads.
#[test]
fn two_hatted_dimensions_and_split_caps_do_not_leak() -> Result<()> {
    test_initialise().unwrap();
    let ctx_with = |hat_name: &str, max_split: usize| -> Result<LorentzCtx> {
        let settings = UVgenerationSettings {
            lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
                max_split_gammas: max_split,
                symbols: Some(BmhvSymbols {
                    epsilon: "eps".into(),
                    dimension: "d".into(),
                    hat_dimension: hat_name.into(),
                    evanescent_tag: "eta".into(),
                }),
                ..Default::default()
            }),
            ..Default::default()
        };
        Ok(LorentzCtx::new(&settings, &load_generic_model("scalars"))?)
    };
    let c1 = ctx_with("dh_m1_a", 100)?;
    let c2 = ctx_with("dh_m1_b", 100)?;
    let h1 = c1.hatted_dimension().unwrap();
    let h2 = c2.hatted_dimension().unwrap();
    let compact_vec = |h: Symbol| {
        function!(
            BMHV.hat,
            full(&slot(0)),
            function!(GS.emr_mom, 1, Minkowski {}.new_rep(h).to_symbolic([]))
        )
    };
    // Both orders and concurrent partial contraction must preserve own hat symbol.
    for (ctx, h, other) in [(&c1, h1, h2), (&c2, h2, h1), (&c1, h1, h2)] {
        let m = compact_vec(h) * function!(ETS.metric, full(&slot(0)), full(&slot(1)));
        let parsed = super::open_slots::parse_monomial(&m, h);
        match super::open_slots::contract_slots_partially(&parsed, &[], h) {
            super::open_slots::PartialContraction::Done(_, s)
            | super::open_slots::PartialContraction::Residual {
                lorentz_struct: s, ..
            } => {
                assert!(s.contains_symbol(h), "expected {h} in {s}");
                assert!(!s.contains_symbol(other), "foreign {other} leaked into {s}");
            }
            _ => panic!("expected contracted EmbedVector"),
        }
        let res = prefactor_results(ctx, &compact_vec(h), 1)?;
        assert!(!res.is_empty());
    }
    let t1 = std::thread::spawn(move || {
        for _ in 0..8 {
            let m = compact_vec(h1);
            let parsed = super::open_slots::parse_monomial(&m, h1);
            if let super::open_slots::PartialContraction::Done(_, s) =
                super::open_slots::contract_slots_partially(&parsed, &[], h1)
            {
                assert!(s.contains_symbol(h1) && !s.contains_symbol(h2));
            }
        }
    });
    let t2 = std::thread::spawn(move || {
        for _ in 0..8 {
            let m = compact_vec(h2);
            let parsed = super::open_slots::parse_monomial(&m, h2);
            if let super::open_slots::PartialContraction::Done(_, s) =
                super::open_slots::contract_slots_partially(&parsed, &[], h2)
            {
                assert!(s.contains_symbol(h2) && !s.contains_symbol(h1));
            }
        }
    });
    t1.join().unwrap();
    t2.join().unwrap();

    // High-to-low max_split_gammas: permissive call must not poison strict call.
    let loose = ctx_with("dh_m1_cap", 64)?;
    let strict = ctx_with("dh_m1_cap", 1)?;
    let x = Atom::var(symbol!("open_slots_tests::cap_x"));
    let spin = idenso::bis!(4);
    let word = trace!(spin; [gamma5!(), gamma!(full(&slot(0))), gamma!(full(&x)), gamma!(full(&slot(1))), gamma!(full(&x))]);
    assert!(prefactor_results(&loose, &word, 2).is_ok());
    assert!(
        prefactor_results(&strict, &word, 2).is_err(),
        "strict max_split_gammas=1 must not hit loose memo entry"
    );
    Ok(())
}

/// Signed WL label canonicalization round-trip on an antisymmetric Levi-Civita monomial preserves
/// exact sign for both even and odd permutations.
#[test]
fn signed_wl_canonicalization_roundtrip_on_antisymmetric_epsilon() {
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let [a, b, c, e] =
        ["wa", "wb", "wc", "we"].map(|n| Atom::var(symbol!(format!("open_slots_tests::{n}"))));
    let orig = function!(
        *EPSILON_SYMBOL,
        bar4.to_symbolic([a.clone()]),
        bar4.to_symbolic([b.clone()]),
        bar4.to_symbolic([c.clone()]),
        bar4.to_symbolic([e.clone()])
    );
    let odd = function!(
        *EPSILON_SYMBOL,
        bar4.to_symbolic([b.clone()]),
        bar4.to_symbolic([a.clone()]),
        bar4.to_symbolic([c.clone()]),
        bar4.to_symbolic([e.clone()])
    );
    for m in [&orig, &odd] {
        let (wl_sign, unsigned, open_back) = super::open_slots::all_labels_normal_form_signed(m);
        let (rest_sign, restored) =
            super::open_slots::restore_open_labels_signed(&unsigned, &open_back).unwrap();
        let rebuilt = (wl_sign * rest_sign * restored).expand();
        assert!(
            (&rebuilt - m).expand().is_zero(),
            "signed WL round-trip failed: m={m}, rebuilt={rebuilt}"
        );
    }
    let (s1, u1, _) = super::open_slots::all_labels_normal_form_signed(&orig);
    let (s2, u2, _) = super::open_slots::all_labels_normal_form_signed(&odd);
    assert_eq!(u1, u2, "even and odd permutations must share canonical unsigned key");
    assert!((s1 + s2).expand().is_zero(), "odd permutation must carry opposite sign");
}

/// Unified strict env switch parsers fail closed on unknown strings.
#[test]
fn strict_env_switch_parsers_fail_closed() {
    for good_true in ["1", "on", "ON", "true", "True", "yes", " YES "] {
        assert_eq!(super::parse_bool_env_value("TEST_VAR", good_true), Ok(true));
        assert_eq!(
            super::parse_tri_env_value("TEST_VAR", good_true),
            Ok(super::coefficient_alias::FastScalarMode::On)
        );
    }
    for good_false in ["0", "off", "OFF", "false", "False", "no", " NO "] {
        assert_eq!(super::parse_bool_env_value("TEST_VAR", good_false), Ok(false));
        assert_eq!(
            super::parse_tri_env_value("TEST_VAR", good_false),
            Ok(super::coefficient_alias::FastScalarMode::Off)
        );
    }
    assert_eq!(
        super::parse_tri_env_value("TEST_VAR", "shadow"),
        Ok(super::coefficient_alias::FastScalarMode::Shadow)
    );
    assert_eq!(
        super::parse_tri_env_value("TEST_VAR", "SHADOW"),
        Ok(super::coefficient_alias::FastScalarMode::Shadow)
    );
    for bad in ["", " ", "2", "maybe", "tru", "enabled", "disabled"] {
        assert!(
            super::parse_bool_env_value("TEST_VAR", bad).is_err(),
            "bool parser must reject {bad:?}"
        );
        assert!(
            super::parse_tri_env_value("TEST_VAR", bad).is_err(),
            "tri parser must reject {bad:?}"
        );
    }
    assert_eq!(super::parse_usize_env_value("TEST_USIZE", "4"), Ok(4));
    assert_eq!(super::parse_usize_env_value("TEST_USIZE", " 0 "), Ok(0));
    for bad_u in ["", " ", "-1", "abc", "4.5", "184467440737095516160"] {
        assert!(
            super::parse_usize_env_value("TEST_USIZE", bad_u).is_err(),
            "usize parser must reject {bad_u:?}"
        );
    }
}

/// `split_monomial` refuses concrete component indices (`cind`) BEFORE
/// splitting (contrasted with valid abstract contractions), refuses
/// cross-dimension collisions and invalid multiplicities, rejects huge power
/// exponents in O(1), and renames strictly inside typed Minkowski slots without
/// touching non-Minkowski slots sharing the same bare label.
#[test]
fn split_monomial_guards_concrete_dimensions_slots_and_huge_powers() {
    use idenso::representations::ColorAdjoint;
    use spenso::structure::abstract_index::AIND_SYMBOLS;
    test_initialise().unwrap();
    let s = &vakint::symbols::S;
    let d_rep = Minkowski {}.new_rep(GS.dim);
    let bar4 = Minkowski {}.new_rep(4);
    let coad = ColorAdjoint {}.new_rep(8);
    let term = |numerator: Atom| {
        vakint::VakintExpression(vec![vakint::VakintTerm {
            integral: Atom::var(symbol!("open_slots_tests::b2_integral")),
            numerator,
            vectors: Vec::new(),
        }])
    };

    // 1. Concrete component square `k(1, mink(D, cind(0)))^2` MUST be refused,
    //    while abstract contraction `k(1, mink(D, a))^2` succeeds cleanly.
    let cind0 = function!(AIND_SYMBOLS.cind, 0);
    let fixed_sq = function!(s.k, 1, d_rep.to_symbolic([cind0])).pow(Atom::num(2));
    assert!(
        super::prefactor::collect(&term(fixed_sq)).is_err(),
        "unsplit concrete component square k(1, mink(D, cind(0)))^2 must be refused"
    );
    let a = Atom::var(symbol!("open_slots_tests::b2_a"));
    let abstract_sq = function!(s.k, 1, d_rep.to_symbolic([a.clone()])).pow(Atom::num(2));
    assert!(
        super::prefactor::collect(&term(abstract_sq)).is_ok(),
        "abstract contraction k(1, mink(D, a))^2 must succeed"
    );

    // 2. Cross-dimension mismatch `k(1, mink(D, a)) * Q(0, mink(4, a))` refused.
    let cross_dim =
        function!(s.k, 1, d_rep.to_symbolic([a.clone()])) * q(0, bar4.to_symbolic([a.clone()]));
    assert!(
        super::prefactor::collect(&term(cross_dim)).is_err(),
        "cross-dimension shared Minkowski label must be refused"
    );

    // 3. Slot-scoped substitution: `coad(8, a)` is untouched when `mink(D, a)` is renamed.
    let col_tensor = function!(
        symbol!("open_slots_tests::col_T"),
        coad.to_symbolic([a.clone()])
    );
    let scoped_input = function!(s.k, 1, d_rep.to_symbolic([a.clone()]))
        * q(0, d_rep.to_symbolic([a.clone()]))
        * &col_tensor;
    let collected = super::prefactor::collect(&term(scoped_input))
        .expect("slot-scoped split with same-name colour label must succeed");
    assert_eq!(collected.len(), 1);
    assert_eq!(collected[0].groups.len(), 1);
    let (ref loop_t, slots, ref pref_a) = collected[0].groups[0];
    assert_eq!(slots, 1);
    assert!(
        pref_a.to_canonical_string().contains(&col_tensor.to_canonical_string()),
        "non-Minkowski colour slot must remain untouched: pref={pref_a}"
    );
    assert!(
        !loop_t.contains_symbol(symbol!("open_slots_tests::b2_a")),
        "loop Minkowski slot must be renamed: loop_t={loop_t}"
    );

    // 4. Compact huge exponent `k(1, mink(D, a))^1_000_000_000` refused instantaneously.
    let huge = function!(s.k, 1, d_rep.to_symbolic([a.clone()])).pow(Atom::num(1_000_000_000));
    assert!(
        super::prefactor::collect(&term(huge)).is_err(),
        "huge loop power exponent must be refused in O(1)"
    );

    // 5. Invalid multiplicity `(m_loop=1, m_pref=2)` and `Pow` in prefactor refused.
    let mult_1_2 = function!(s.k, 1, d_rep.to_symbolic([a.clone()]))
        * q(0, d_rep.to_symbolic([a.clone()]))
        * q(1, d_rep.to_symbolic([a.clone()]));
    assert!(super::prefactor::collect(&term(mult_1_2)).is_err());
    let pref_pow = function!(s.k, 1, d_rep.to_symbolic([a.clone()]))
        * q(0, d_rep.to_symbolic([a.clone()])).pow(Atom::num(2));
    assert!(super::prefactor::collect(&term(pref_pow)).is_err());
}

/// Option C root-channel determinism: isolated 4D/d/dh metric squares contract
/// to their space dimension, while non-isolated squares stay untouched, and
/// compact-vector Levi-Civita antisymmetric zeros are detected.
#[test]
fn isolated_metric_square_and_compact_epsilon_contraction() {
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let hat_sym = symbol!("open_slots_tests::dh");
    let d0 = Atom::var(symbol!("open_slots_tests::iso_d0"));
    let d1 = Atom::var(symbol!("open_slots_tests::iso_d1"));
    let ext = Atom::var(symbol!("open_slots_tests::iso_ext"));

    let g_sq = function!(
        ETS.metric,
        bar4.to_symbolic([d0.clone()]),
        bar4.to_symbolic([d1.clone()])
    )
    .pow(Atom::num(2));
    let isolated = &g_sq * q(0, bar4.to_symbolic([ext.clone()]));
    let (scale, rem) = super::open_slots::contract_isolated_metric_squares(&isolated, hat_sym);
    assert_eq!(scale, Atom::num(4));
    assert_eq!(rem, q(0, bar4.to_symbolic([ext.clone()])));

    // If `d0` also appears in another factor, it is NOT isolated and must NOT contract.
    let coupled = &g_sq * q(0, bar4.to_symbolic([d0.clone()]));
    let (scale2, rem2) = super::open_slots::contract_isolated_metric_squares(&coupled, hat_sym);
    assert_eq!(scale2, Atom::num(1));
    assert_eq!(rem2, coupled);

    // Compact vector argument in epsilon paired with contracted Q(0, mink(4, u1)) vanishes.
    let u0 = Atom::var(symbol!("open_slots_tests::eps_u0"));
    let u1 = Atom::var(symbol!("open_slots_tests::eps_u1"));
    let u2 = Atom::var(symbol!("open_slots_tests::eps_u2"));
    let q0_compact = function!(GS.emr_mom, 0, bar4.to_symbolic([]));
    let compact_zero = q(0, bar4.to_symbolic([u1.clone()]))
        * q(0, bar4.to_symbolic([u2.clone()]))
        * function!(
            *idenso::epsilon::EPSILON_SYMBOL,
            q0_compact,
            bar4.to_symbolic([u0]),
            bar4.to_symbolic([u1]),
            bar4.to_symbolic([u2])
        );
    assert!(
        super::open_slots::vanishes_by_antisymmetry(compact_zero.as_view()),
        "compact Q(0, mink(4)) contracted with Q(0, u1)*Q(0, u2) in epsilon must vanish"
    );
}

/// Trace ports: `trace_output_interface_compatible` refuses bar<->hat flips and missing ports on
/// any summand, while accepting valid full->{4, hat} BMHV splitting per summand.
#[test]
fn trace_output_interface_rejects_bar_hat_flip_and_accepts_full_split() {
    test_initialise().unwrap();
    let full_dim = Atom::var(GS.dim);
    let model_full_sym = symbol!("open_slots_tests::port_model_d");
    let model_full_dim = Atom::var(model_full_sym);
    let hat_sym = symbol!("open_slots_tests::port_dh");
    let hat_dim = Atom::var(hat_sym);
    let d_rep = Minkowski {}.new_rep(GS.dim);
    let model_d_rep = Minkowski {}.new_rep(model_full_sym);
    let bar4 = Minkowski {}.new_rep(4);
    let hat_rep = Minkowski {}.new_rep(hat_sym);
    let mu = Atom::var(symbol!("open_slots_tests::port_mu"));
    let full_dims = [full_dim.as_view(), model_full_dim.as_view()];

    // Input with barred port `mink(4, mu)`: flipping to hatted `mink(dh, mu)` MUST be refused.
    let bar_input = q(0, bar4.to_symbolic([mu.clone()]));
    let input_open = super::open_slots::open_slot_interface(bar_input.as_view()).unwrap();
    let hat_output = q(0, hat_rep.to_symbolic([mu.clone()]));
    assert!(
        !super::open_slots::trace_output_interface_compatible(
            &input_open,
            hat_output.as_view(),
            &full_dims,
            hat_dim.as_view(),
        ),
        "bar -> hat flip must be refused"
    );

    // Input with full port `mink(dim, mu)` or `mink(model_d, mu)`: splitting into `mink(4, mu) + mink(dh, mu)` accepted.
    let full_input = q(0, d_rep.to_symbolic([mu.clone()]));
    let full_open = super::open_slots::open_slot_interface(full_input.as_view()).unwrap();
    let split_output = q(0, bar4.to_symbolic([mu.clone()])) + q(0, hat_rep.to_symbolic([mu.clone()]));
    assert!(
        super::open_slots::trace_output_interface_compatible(
            &full_open,
            split_output.as_view(),
            &full_dims,
            hat_dim.as_view(),
        ),
        "valid full -> bar + hat split must be accepted"
    );
    let model_full_input = q(0, model_d_rep.to_symbolic([mu.clone()]));
    let model_full_open =
        super::open_slots::open_slot_interface(model_full_input.as_view()).unwrap();
    assert!(
        super::open_slots::trace_output_interface_compatible(
            &model_full_open,
            split_output.as_view(),
            &full_dims,
            hat_dim.as_view(),
        ),
        "valid model_full -> bar + hat split must be accepted"
    );

    // Output missing port on one summand (`q(0, mink(4, mu)) + 1`) MUST be refused.
    let missing_port = q(0, bar4.to_symbolic([mu.clone()])) + Atom::num(1);
    assert!(
        !super::open_slots::trace_output_interface_compatible(
            &full_open,
            missing_port.as_view(),
            &full_dims,
            hat_dim.as_view(),
        ),
        "summand dropping an open port must be refused"
    );
    // the ports that went from the full space to a part of it are counted: two summands, twice accepted
    let moved = idenso::watch::counter(super::open_slots::PORT_IN_ANOTHER_SPACE[0]);
    assert!(moved.load(std::sync::atomic::Ordering::Relaxed) >= 4);
}

#[test]
fn classify_typed_slots_with_add_bound_accepts_disjoint_and_refuses_collisions() {
    crate::initialisation::test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let mu = Atom::var(symbol!("add_bound_test::mu"));
    let nu = Atom::var(symbol!("add_bound_test::nu"));
    let a = Atom::var(symbol!("add_bound_test::a"));
    let b = Atom::var(symbol!("add_bound_test::b"));

    let g = |s1: Atom, s2: Atom| function!(ETS.metric, s1, s2);

    // Valid sum with summand-local bound index `a` in summand 1 and matching open `{mu, nu}`.
    let valid = g(bar4.to_symbolic([mu.clone()]), bar4.to_symbolic([nu.clone()]))
        * q(1, bar4.to_symbolic([a.clone()]))
        * q(2, bar4.to_symbolic([a.clone()]))
        + q(1, bar4.to_symbolic([mu.clone()])) * q(2, bar4.to_symbolic([nu.clone()]));
    assert!(
        super::open_slots::classify_typed_slots(valid.as_view(), false).is_none(),
        "flat renamer classifier must still decline Add-local bound dummies"
    );
    let summary = super::open_slots::classify_typed_slots_with_add_bound(valid.as_view(), false)
        .expect("interface validator must accept disjoint Add-local bound dummies");
    assert_eq!(summary.roles.len(), 2);

    // Same local dummy `a` reused across two summands of the SAME Add is valid.
    let same_add_reuse = q(1, bar4.to_symbolic([a.clone()])) * q(2, bar4.to_symbolic([a.clone()]))
        + q(3, bar4.to_symbolic([a.clone()])) * q(4, bar4.to_symbolic([a.clone()]));
    assert!(
        super::open_slots::classify_typed_slots_with_add_bound(same_add_reuse.as_view(), false)
            .is_some(),
        "same local bound dummy in different summands of one Add is valid"
    );

    // Collision with an outer slot (`a` bound in Add and also open outside) MUST be refused.
    let outer_collision =
        (q(1, bar4.to_symbolic([a.clone()])) * q(2, bar4.to_symbolic([a.clone()])) + Atom::num(1))
            * q(3, bar4.to_symbolic([a.clone()]));
    assert!(
        super::open_slots::classify_typed_slots_with_add_bound(outer_collision.as_view(), false)
            .is_none(),
        "Add-local bound dummy colliding with an outer slot must be refused"
    );

    // Collision between two sibling Mul factors' Add-local bound dummies MUST be refused.
    let sibling_collision =
        (q(1, bar4.to_symbolic([a.clone()])) * q(2, bar4.to_symbolic([a.clone()])) + Atom::num(1))
            * (q(3, bar4.to_symbolic([a.clone()])) * q(4, bar4.to_symbolic([a.clone()]))
                + Atom::num(2));
    assert!(
        super::open_slots::classify_typed_slots_with_add_bound(sibling_collision.as_view(), false)
            .is_none(),
        "two sibling Mul Add factors sharing a local bound dummy must be refused"
    );

    // Mismatched open interfaces across summands MUST still be refused.
    let mismatch = g(bar4.to_symbolic([mu.clone()]), bar4.to_symbolic([b.clone()]))
        * q(1, bar4.to_symbolic([a.clone()]))
        * q(2, bar4.to_symbolic([a.clone()]))
        + q(1, bar4.to_symbolic([mu.clone()])) * q(2, bar4.to_symbolic([nu.clone()]));
    assert!(
        super::open_slots::classify_typed_slots_with_add_bound(mismatch.as_view(), false).is_none(),
        "mismatched open interfaces must still be refused"
    );
}

/// The bound-only freshening of a reduced structure before its product with
/// an inert spectator whose labels are forbidden
/// (`open_slots::freshen_colliding_bound_labels`). Both labels collide: the
/// bound `a` (two occurrences) is renamed to ONE fresh label, the open `b` (the
/// interface the spectator contracts with) is kept.
#[test]
fn open_and_bound_collision_renames_the_bound_slot_and_keeps_the_open_one() {
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let m4 = |label: &Atom| bar4.to_symbolic([label.clone()]);
    let [a, b] =
        ["n1_ob_a", "n1_ob_b"].map(|n| Atom::var(symbol!(format!("open_slots_tests::{n}"))));
    let structure = q(1, m4(&a)) * q(2, m4(&a)) * q(3, m4(&b));
    let forbidden: std::collections::HashSet<_> = [a.as_view(), b.as_view()].into_iter().collect();
    let freshened = super::open_slots::freshen_colliding_bound_labels(&structure, &forbidden)
        .expect("a proven bound slot is renamed and an open slot kept, never declined");
    let labels = super::open_slots::collect_slot_labels(freshened.as_view());
    assert!(labels.contains(&b), "the open slot b is kept: {freshened}");
    assert!(
        !labels.contains(&a),
        "the bound slot a is renamed: {freshened}"
    );
    assert_eq!(
        labels.len(),
        2,
        "one fresh label for both occurrences of a: {freshened}"
    );
    let summary = super::open_slots::classify_typed_slots(freshened.as_view(), true)
        .expect("the freshened structure still classifies");
    let bound = summary
        .roles
        .values()
        .filter(|r| matches!(r, super::open_slots::SlotRole::Bound))
        .count();
    assert_eq!(bound, 1, "a stays one bound pair: {freshened}");
}

/// A real collision on a structure whose slots do NOT classify (`a` three
/// times) is declined (`None`); the old bound-only mode renamed every colliding
/// label there, open ones included.
#[test]
fn a_classification_failure_with_an_overlap_is_declined() {
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let m4 = |label: &Atom| bar4.to_symbolic([label.clone()]);
    let a = Atom::var(symbol!("open_slots_tests::n1_cf_a"));
    let triple = q(1, m4(&a)) * q(2, m4(&a)) * q(3, m4(&a));
    assert!(
        super::open_slots::classify_typed_slots(triple.as_view(), true).is_none(),
        "SETUP: a slot three times does not classify"
    );
    let forbidden: std::collections::HashSet<_> = [a.as_view()].into_iter().collect();
    assert_eq!(
        super::open_slots::freshen_colliding_bound_labels(&triple, &forbidden),
        None
    );
}

/// A colliding slot inside a `Pow` (classified apart and kept unrenamed)
/// is not proved safe: declined, never returned unchanged (which could capture
/// a dummy of the spectator).
#[test]
fn a_colliding_pow_slot_is_declined() {
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let m4 = |label: &Atom| bar4.to_symbolic([label.clone()]);
    let [a, b] =
        ["n1_pow_a", "n1_pow_b"].map(|n| Atom::var(symbol!(format!("open_slots_tests::{n}"))));
    let structure = q(1, m4(&a)).pow(Atom::num(2)) * q(3, m4(&b));
    let summary = super::open_slots::classify_typed_slots(structure.as_view(), true)
        .expect("SETUP: the structure classifies with its Pow slot apart");
    assert!(
        summary.in_pow_keys.iter().any(|k| k.label == a),
        "SETUP: a is a Pow slot"
    );
    let forbidden: std::collections::HashSet<_> = [a.as_view()].into_iter().collect();
    assert_eq!(
        super::open_slots::freshen_colliding_bound_labels(&structure, &forbidden),
        None
    );
}

/// Disjoint passage. With no internal label forbidden the structure comes
/// back unchanged, even when its slots do not classify; a concrete label
/// (`cind`) or an `OPEN_CHART` label is never a collision; a colliding OPEN
/// slot alone is kept as it is.
#[test]
fn disjoint_labels_pass_unchanged() {
    use spenso::structure::abstract_index::AIND_SYMBOLS;
    test_initialise().unwrap();
    let bar4 = Minkowski {}.new_rep(4);
    let m4 = |label: &Atom| bar4.to_symbolic([label.clone()]);
    let [a, b, z] = ["n1_dp_a", "n1_dp_b", "n1_dp_z"]
        .map(|n| Atom::var(symbol!(format!("open_slots_tests::{n}"))));
    let freshen = super::open_slots::freshen_colliding_bound_labels;
    let triple = q(1, m4(&a)) * q(2, m4(&a)) * q(3, m4(&a));
    let only_z: std::collections::HashSet<_> = [z.as_view()].into_iter().collect();
    assert_eq!(
        freshen(&triple, &only_z),
        Some(triple.clone()),
        "disjoint, not classifying"
    );
    let c0 = function!(AIND_SYMBOLS.cind, 0);
    let concrete = q(1, m4(&c0)) * q(2, m4(&a)) * q(3, m4(&a));
    let only_c0: std::collections::HashSet<_> = [c0.as_view()].into_iter().collect();
    assert_eq!(
        freshen(&concrete, &only_c0),
        Some(concrete.clone()),
        "a concrete label"
    );
    let open_label = function!(GS.uvaind, super::open_slots::OPEN_CHART, 0);
    let open_chart = q(1, m4(&open_label)) * q(3, m4(&b));
    let only_open: std::collections::HashSet<_> = [open_label.as_view()].into_iter().collect();
    assert_eq!(
        freshen(&open_chart, &only_open),
        Some(open_chart.clone()),
        "an OPEN_CHART label"
    );
    let open_only = q(3, m4(&b));
    let only_b: std::collections::HashSet<_> = [b.as_view()].into_iter().collect();
    assert_eq!(
        freshen(&open_only, &only_b),
        Some(open_only.clone()),
        "a colliding open slot"
    );
}

/// A LATE decline. A contribution's pairs are staged; pair 2 declines after
/// pair 1 was kept, so the staged results are dropped and pair 3 is never read.
/// The commit then runs the whole contribution's fallback exactly once, beside
/// an earlier contribution's entry: nothing duplicated (pair 1's staged result
/// is absent), nothing lost. Without a decline the staged results are committed
/// and the fallback never runs.
#[test]
fn a_late_decline_runs_the_whole_fallback_once() -> Result<()> {
    use super::prefactor::{PairOutcome, commit_contribution, stage_pairs};
    use std::collections::HashMap;
    test_initialise().unwrap();
    let [s0, s1, s2, s3] = ["n1_lf_s0", "n1_lf_s1", "n1_lf_s2", "n1_lf_s3"]
        .map(|n| Atom::var(symbol!(format!("open_slots_tests::{n}"))));
    let mut pairing_done: HashMap<Atom, Vec<Atom>> = HashMap::new();
    pairing_done
        .entry(s0.clone())
        .or_default()
        .push(Atom::num(7));
    let mut read = Vec::new();
    let staged = stage_pairs([1, 2, 3], |i| {
        read.push(i);
        match i {
            1 => PairOutcome::Keep(s1.clone(), Atom::num(1)),
            2 => PairOutcome::Decline,
            _ => PairOutcome::Keep(s3.clone(), Atom::num(3)),
        }
    });
    assert_eq!(read, vec![1, 2], "no pair is read after the decline");
    assert!(staged.is_none(), "a decline drops the staged results");
    let mut runs = 0;
    commit_contribution(&mut pairing_done, staged, || {
        runs += 1;
        Ok::<_, eyre::Report>(vec![
            (s1.clone(), Atom::num(10)),
            (s2.clone(), Atom::num(20)),
        ])
    })?;
    assert_eq!(runs, 1, "the whole-contribution fallback runs exactly once");
    let expected: HashMap<Atom, Vec<Atom>> = HashMap::from([
        (s0.clone(), vec![Atom::num(7)]),
        (s1.clone(), vec![Atom::num(10)]),
        (s2.clone(), vec![Atom::num(20)]),
    ]);
    assert_eq!(
        pairing_done, expected,
        "the earlier entry kept, the fallback's results once, no staged result"
    );
    let staged = stage_pairs([1, 2], |i| {
        if i == 1 {
            PairOutcome::Keep(s3.clone(), Atom::num(3))
        } else {
            PairOutcome::Skip
        }
    });
    commit_contribution(&mut pairing_done, staged, || {
        runs += 1;
        Ok::<_, eyre::Report>(Vec::new())
    })?;
    assert_eq!(runs, 1, "no decline: the fallback never runs");
    assert_eq!(pairing_done.get(&s3), Some(&vec![Atom::num(3)]));
    assert_eq!(pairing_done.len(), 4);
    Ok(())
}
