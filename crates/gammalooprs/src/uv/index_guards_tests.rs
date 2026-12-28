//! The guards of [`super::index_guards`]: each refuses its planted case by name, at the function where the name is
//! given or the product is split, and lets a right input pass unchanged.

use std::collections::BTreeMap;

use eyre::{Result, eyre};
use idenso::{
    dirac::{AGS, BMHV},
    epsilon::EPSILON_SYMBOL,
    index_watch::{self, Reading},
    representations::Bispinor,
    tensor::inference::TensorInferenceError,
};
use spenso::{
    chain,
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::{
        abstract_index::AbstractIndex,
        representation::{Minkowski, RepName},
        slot::{DummyAind, ParseableAind},
    },
    trace,
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, symbol,
};
use vakint::{VakintExpression, VakintTerm};

use crate::{
    initialisation::test_initialise,
    numerator::aind::Aind,
    utils::GS,
    uv::{
        LorentzError,
        approx::{
            coefficient_alias,
            integrated::{Integrated, TermRewrites, series_guarded, simplify},
            local_4d,
            open_slots::{self, PartialContraction, RTerm, TableTerm},
            prefactor,
        },
        blocks,
        index_guards::{
            self, Held, Names, PutBack, Site, SplitProduct, Store, Watch, admit, at_node, counts,
            fresh_names, node_starts, pending, siblings, stored_projection,
        },
        index_squares_tests::number,
        lorentz::{SpectatorAliases, change_stored_projections, compact_vectors_in_components},
        open_contractions,
        open_contractions_tests::direct,
    },
};

/// `mink(4, label)`, `mink(d, label)`, `dummy(n)` and a momentum in a slot.
fn bar(label: &Atom) -> Atom {
    Minkowski {}.new_rep(4).to_symbolic([label.clone()])
}

fn full(label: &Atom) -> Atom {
    Minkowski {}.new_rep(GS.dim).to_symbolic([label.clone()])
}

fn dummy(n: i64) -> Atom {
    function!(GS.dummyaind, n)
}

fn q(n: i64, slot: Atom) -> Atom {
    function!(GS.emr_mom, n, slot)
}

fn epsilon(slots: [Atom; 4]) -> Atom {
    let [a, b, c, d] = slots;
    function!(*EPSILON_SYMBOL, a, b, c, d)
}

fn x() -> Atom {
    Atom::var(symbol!("index_guards_tests::x"))
}

/// A term as a refusal shows it.
fn excerpt(term: &Atom) -> String {
    term.to_canonical_string().chars().take(400).collect()
}

/// The parts of the refusal that `result` must be.
pub(in crate::uv) fn refused<T: std::fmt::Debug>(
    result: Result<T>,
) -> (&'static str, String, String, String, String) {
    let error = result.expect_err("a planted clash must be refused");
    match error.downcast_ref::<LorentzError>() {
        Some(LorentzError::IndexName {
            guard,
            graph,
            node,
            label,
            term,
        }) => (
            guard,
            graph.clone(),
            node.clone(),
            label.clone(),
            term.clone(),
        ),
        _ => panic!("another error: {error:?}"),
    }
}

/// Guard 1, the smallest case of two siblings: the parser of each node starts at the same number, so the values of two
/// disjoint subgraphs both sum over `dummy(1000003)`, which their product then holds four times. The finished value of
/// each is refused with graph, node, label and term; also when the label stands below a power only, where the node's
/// normal form does not rename it. A name that stood in the integrand before the parser passes, and so does one given
/// by a site in this node, but not in the next one; the counts say what was seen.
#[test]
fn a_name_of_the_parser_in_a_finished_value_is_refused() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let name = dummy(1_000_003);
    let sum = q(1, bar(&name)) * q(2, bar(&name));
    let square = q(1, bar(&name)).pow(2);
    let nested = function!(BMHV.bar, full(&x()), bar(&name)) * q(1, bar(&name));
    let sibling = q(3, bar(&name)) * q(4, bar(&name));
    let mut standing = 0;
    (sum.clone() * &sibling).as_view().visitor(&mut |part| {
        standing += u64::from(part == name.as_view());
        true
    });
    assert_eq!(standing, 4);
    for (own_node, value, held) in [
        ("{A}", sum.clone(), &sum),
        ("{B}", sibling.clone(), &sibling),
        ("{A}", square.clone(), &square),
        ("{A}", nested.clone(), &nested),
        ("{A}", x() + square.clone(), &square),
    ] {
        let watch = Watch::start("G");
        at_node(own_node);
        node_starts(&Names::default(), &Names::of([value.as_view()]));
        let (guard, graph, node, label, term) = refused(prefactor::finish_labels(
            &value,
            &lorentz,
            &Names::default(),
        ));
        assert_eq!(
            (guard, graph.as_str(), node.as_str()),
            ("leftover_name", "G", own_node)
        );
        assert_eq!(label, name.to_canonical_string());
        assert_eq!(term, excerpt(held), "the term, not the value");
        let leftover = counts().leftover;
        assert_eq!(
            (
                leftover.asked,
                leftover.parser_names,
                leftover.values_with_names
            ),
            (1, 1, 1)
        );
        // a caller that drops the refusal does not lose it
        assert_eq!(refused(watch.finish()).3, label);
    }
    // the node's own normal form keeps a label below a power, and renames the other
    let (_, normal) =
        open_slots::bound_normal_form_signed(&(square.clone() * q(3, bar(&x())) * q(4, bar(&x()))));
    assert!(Names::of([normal.as_view()]).contains(&name), "{normal}");
    let (_, normal) = open_slots::bound_normal_form_signed(&sum);
    assert!(!Names::of([normal.as_view()]).contains(&name), "{normal}");

    let watch = Watch::start("G");
    let written = Names::of([(sum.clone() + &square).as_view()]);
    node_starts(&written, &written);
    // it gets a name of its own, so that the value of another node may hold the old one
    for value in [&sum, &square] {
        let finished = prefactor::finish_labels(value, &lorentz, &written)?;
        let mut names = std::collections::BTreeSet::new();
        finished.as_view().visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == GS.dummyaind
            {
                names.insert(part.to_owned());
            }
            true
        });
        let names: Vec<_> = names.into_iter().collect();
        assert!(names.len() == 1 && names[0] != name, "{finished}");
        assert_eq!(
            &finished.replace(names[0].clone()).with(name.clone()),
            value
        );
    }
    let given = fresh_names(Site::Spectator, 1, [sum.as_view()])?;
    let own = q(1, bar(&given[0])) * q(2, bar(&given[0]));
    assert_eq!(
        prefactor::finish_labels(&own, &lorentz, &Names::default())?,
        own
    );
    // in the next node the same name is another node's
    node_starts(&Names::default(), &Names::default());
    let leftover = counts().leftover;
    assert_eq!(
        (
            leftover.asked,
            leftover.parser_names,
            leftover.names_of_integrand,
            leftover.names_of_sites
        ),
        (3, 0, 2, 1)
    );
    assert_eq!(
        refused(prefactor::finish_labels(&own, &lorentz, &Names::default())).0,
        "leftover_name"
    );
    drop(watch);
    // without a watch nobody would clear a refusal kept for later: the next value is not refused for this one
    refused(prefactor::finish_labels(&sum, &lorentz, &Names::default()));
    assert_eq!(
        prefactor::finish_labels(&x(), &lorentz, &Names::default())?,
        x()
    );
    // a name that a site and the parser of the same node both gave: nobody can say whose sum it is
    let _watch = Watch::start("G");
    let mut after = 0;
    while after <= 1_000_000 {
        let Aind::Dummy(n) = Aind::new_dummy() else {
            return Err(eyre!("dummy(N)"));
        };
        after = n as i64 + 1;
    }
    let parsed = Atom::add_many(
        &(after..after + 20_000)
            .map(|n| q(n, bar(&dummy(n))))
            .collect::<Vec<_>>(),
    );
    node_starts(&Names::default(), &Names::of([parsed.as_view()]));
    let both = &fresh_names(Site::Spectator, 1, [x().as_view()])?[0];
    let own = q(1, bar(both)) * q(2, bar(both));
    assert_eq!(
        refused(prefactor::finish_labels(&own, &lorentz, &Names::default())).3,
        both.to_canonical_string()
    );
    Ok(())
}

/// Guard 2: the Taylor step sets `Q1(x)^2` aside, as a closed factor, and contracts `Q2(x) Q3(x)` alone: the label
/// stands four times and nothing counts it. The function returns a value without the guard's word (that is the silent
/// form: `Q1.Q1 Q2.Q3`), and the guard refuses it, also for a squared metric, for a vector whose scaled part is
/// expanded, and beside an open metric. Right inputs pass, with the value of the same product contracted as a whole
/// after its first factor got labels of its own: the square beside other labels, one label in two representations or
/// in two spaces (two indices for the algebra).
#[test]
fn a_label_in_a_square_set_aside_and_in_an_open_factor_is_refused() -> Result<()> {
    test_initialise()?;
    let algebra = direct()?.local_algebra();
    let t = Atom::var(GS.rescale);
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let (a, b) = (label(1), label(2));
    let square = q(1, full(&a)).pow(2);
    let metric = |a: &Atom, b: &Atom| function!(ETS.metric, full(a), full(b));
    let scaled = |n: i64, a: &Atom| q(n, full(a)) / &t + q(n + 10, full(a));
    for (product, expected) in [
        (square.clone() * q(2, full(&a)) * q(3, full(&a)), &a),
        (square.clone() * scaled(2, &a) * q(3, full(&a)), &a),
        (metric(&a, &b).pow(2) * q(2, full(&b)) * q(3, full(&b)), &b),
        (
            square.clone() * q(2, full(&b)) * metric(&a, &b) * q(3, full(&a)),
            &a,
        ),
    ] {
        let watch = Watch::start("G");
        at_node("{A}");
        let (guard, graph, node, label, term) =
            refused(local_4d::taylor_at_unit_scale(&product, &algebra, 0));
        assert_eq!(
            (guard, graph.as_str(), node.as_str()),
            ("split_product", "G", "{A}")
        );
        assert_eq!(label, expected.to_canonical_string(), "{product}");
        assert!(term.contains(&label), "{term}");
        let split = counts().split;
        assert_eq!((split.asked, split.compared), (1, 1));
        assert!(split.labels_aside_in_powers > 0);
        drop(watch);
    }

    let coad = |n: i64| function!(symbol!("spenso::coad"), 8, label(n));
    let colour = |n: i64| function!(idenso::color::CS.f, coad(n), coad(3), coad(4)).pow(2);
    let c = label(5);
    let own = q(1, full(&c)).pow(2);
    let _watch = Watch::start("G");
    let mut compared = 0;
    for (first, first_alone, others, aside) in [
        (
            square.clone(),
            own.clone(),
            q(2, full(&b)) * q(3, full(&b)),
            true,
        ),
        (square.clone(), own, scaled(2, &b) * scaled(3, &b), true),
        (colour(1), colour(5), q(2, full(&a)) * q(3, full(&a)), true),
        (
            q(1, bar(&a)).pow(2),
            q(1, bar(&c)).pow(2),
            q(2, full(&a)) * q(3, full(&a)),
            true,
        ),
        (
            Atom::num(1),
            Atom::num(1),
            q(2, full(&a)) * q(3, full(&a)),
            false,
        ),
    ] {
        let product = first * &others;
        let value = local_4d::taylor_at_unit_scale(&product, &algebra, 0)?;
        assert!(!value.is_zero(), "{product}");
        let whole = local_4d::contract_to_dots(&(first_alone * &others), &algebra)?;
        let whole = whole
            .series(GS.rescale, Atom::Zero, 0)
            .map_err(|error| eyre!("{error}"))?
            .to_atom()
            .replace(GS.rescale)
            .with(Atom::num(1));
        // the sum over the colour index stays written, with the name of the square alone
        let whole = number(&whole)?.replace(c.clone()).with(a.clone());
        let difference = number(&value)? - whole;
        assert!(difference.expand().is_zero(), "{product}: {difference}");
        compared += u64::from(aside);
        assert_eq!(counts().split.compared, compared, "{product}");
    }
    assert_eq!(counts().split.in_two_spaces, 1);
    pending()?;
    Ok(())
}

/// An index that is summed within the terms of a sum, and stands in another factor too,
/// `(Q1(x)^2 + Q2(x)^2) Q3(x) Q4(x)`. The level of the product does not show it, so it is compared by itself. The step
/// sets the closed sum aside and does not multiply it out: its value is that of the same product with a name of its own
/// for every sum, and the name is only used twice. The graph is refused all the same. Where the name stays in two sums,
/// the last series would multiply them out and refuses the step too. Two names pass.
#[test]
fn a_label_summed_inside_a_closed_sum_is_compared_too() -> Result<()> {
    test_initialise()?;
    let algebra = direct()?.local_algebra();
    let t = Atom::var(GS.rescale);
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let [a, b, c] = [1, 2, 5].map(label);
    let v = |n: i64, x: &Atom| q(n, full(x));
    let squares = |x: &Atom| v(21, x).pow(2) + v(22, x).pow(2);
    let pairs = |x: &Atom| v(23, x) * v(24, x) + v(25, x) * v(26, x);
    let graded = |x: &Atom| v(21, x).pow(2) / &t + v(22, x).pow(2);
    let metric = |a: &Atom, b: &Atom| function!(ETS.metric, full(a), full(b));
    type Product<'a> = &'a dyn Fn(&Atom, &Atom) -> Atom;
    let two: Product<'_> = &|x, y| v(3, x) * v(4, y);
    // the sum over `x` beside the one over `y`; whether the value may be multiplied out
    let products: [(&str, Product<'_>, bool); 6] = [
        ("squares", &|x, y| squares(x) * two(y, y), true),
        ("pairs", &|x, y| pairs(x) * two(y, y), true),
        (
            "graded",
            &|x, y| graded(x) * (v(3, y) / &t + v(13, y)) * v(4, y),
            true,
        ),
        (
            "in an open sum",
            &|x, y| v(3, x).pow(2) * (v(4, &a) + metric(&a, y) * v(5, y)) * v(6, &a),
            true,
        ),
        (
            "two closed sums",
            &|x, y| squares(x) * pairs(y) * two(&a, &a),
            false,
        ),
        (
            "a square and a closed sum",
            &|x, y| squares(x) * v(5, y).pow(2) * two(&a, &a),
            false,
        ),
    ];
    for (name, product, whole) in products {
        let watch = Watch::start("G");
        at_node("{A}");
        let clash = product(&b, &b);
        let value = local_4d::taylor_at_unit_scale(&clash, &algebra, 1);
        let split = counts().split;
        println!("inside | {name} | {split:?}");
        assert_eq!((split.asked, split.compared_inside), (1, 1), "{name}");
        assert_eq!(split.inside_and_elsewhere, 1, "{name}");
        at_node("{B}");
        let (guard, graph, node, found, term) = refused(watch.finish());
        assert_eq!(
            (guard, graph.as_str(), node.as_str()),
            ("split_product_inside", "G", "{A}"),
            "{name}"
        );
        assert_eq!(found, b.to_canonical_string(), "{name}");
        assert!(term.contains(&found), "{term}");

        let watch = Watch::start("G");
        let apart = local_4d::taylor_at_unit_scale(&product(&c, &b), &algebra, 1)?;
        let split = counts().split;
        assert_eq!(
            (split.compared_inside, split.inside_and_elsewhere),
            (1, 0),
            "{name}"
        );
        watch.finish()?;
        assert!(!apart.is_zero(), "{name}");
        // the two values are one once the name of the sum is its own again
        println!("inside | {name} | {value:?} | {apart}");
        if whole {
            assert_eq!(number(&value?)?, number(&apart)?, "{name}");
        } else {
            let (guard, _, node, found, _) = refused(value);
            assert_eq!(
                (guard, node.as_str()),
                ("series of the Taylor step", "{A}"),
                "{name}"
            );
            assert_eq!(found, full(&b).to_canonical_string(), "{name}");
        }
    }
    Ok(())
}

/// One label in two factors that are both set aside, and summed in a sum whose square is set aside: the step refuses
/// each, and lets the same product with names of its own pass. If the scale stands in the sum, its orders would be read
/// first, and that is refused. A fourth power the algebra refuses before the guard.
#[test]
fn one_label_in_two_factors_set_aside_is_refused() -> Result<()> {
    test_initialise()?;
    let algebra = direct()?.local_algebra();
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let pair = |n: i64, a: i64| q(n, full(&label(a))) * q(n + 1, full(&label(a)));
    let square = |n: i64, a: i64| q(n, full(&label(a))).pow(2);
    let scale = Atom::var(GS.rescale);
    let sum = |a: i64| pair(1, a) / &scale + pair(3, a);
    let closed = |a: i64| pair(1, a) + pair(3, a);
    for (case, guard, clash, apart) in [
        (
            "two squares",
            "split_product",
            square(1, 1) * square(2, 1),
            square(1, 1) * square(2, 2),
        ),
        (
            "a fourth power",
            "the algebra",
            square(1, 1).pow(2),
            square(1, 1) * square(1, 2).expand(),
        ),
        (
            "the square of a sum",
            "split_product",
            closed(1).pow(2),
            closed(1) * closed(2),
        ),
        (
            "the square of a sum with the scale",
            "order of a factor",
            sum(1).pow(2),
            sum(1) * sum(2),
        ),
    ] {
        let _watch = Watch::start("G");
        let result = local_4d::taylor_at_unit_scale(&clash, &algebra, 0);
        if case == "a fourth power" {
            let error = format!("{:#}", result.expect_err(case));
            assert!(
                error.contains("occurs on more than two compatible"),
                "{error}"
            );
        } else {
            assert_eq!(refused(result).0, guard, "{case}");
            let _watch = Watch::start("G");
            local_4d::taylor_at_unit_scale(&apart, &algebra, 0)?;
            pending()?;
        }
    }
    Ok(())
}

/// Guard 3, the names `dummy(N)`: a counter that gives one name twice, or one that stands in the value, is refused
/// before the name is put in. Without the refusal the Levi-Civita tensor with its two equal labels is zero as soon as
/// Symbolica builds it: the term is gone and nothing is left to count (shown on the same replacement). Two labels with
/// two fresh names pass, and the value is the renamed one.
#[test]
fn a_fresh_name_given_twice_or_standing_already_is_refused() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let free = |n: i64| bar(&function!(GS.hedgeaind, n, 1));
    let d = |n: usize| AbstractIndex::new_dummy_at(n).to_atom();
    let value =
        epsilon([bar(&d(1)), bar(&d(2)), free(3), free(4)]) * q(1, bar(&d(1))) * q(2, bar(&d(2)));
    assert!(!value.is_zero());
    let one_name = value
        .replace(d(1))
        .with(dummy(7))
        .replace(d(2))
        .with(dummy(7));
    assert!(one_name.is_zero(), "{one_name}");

    // the counter gives one name twice, in one call or in two of one node; in the next node it is another one's
    for calls in [vec![vec![7, 7]], vec![vec![7, 8], vec![9, 7]]] {
        let watch = Watch::start("G");
        let mut results = calls.iter().map(|call| {
            let names: Vec<Atom> = call.iter().map(|n| dummy(*n)).collect();
            admit(Site::Spectator, &names, [value.as_view()])
        });
        for _ in 1..calls.len() {
            results.next().expect("a call")?;
        }
        let (guard, _, _, label, _) = refused(results.next().expect("the last call"));
        assert_eq!(
            (guard, label),
            ("name_given_twice", dummy(7).to_canonical_string())
        );
        drop(watch);
    }
    let watch = Watch::start("G");
    admit(Site::Spectator, &[dummy(7)], [value.as_view()])?;
    node_starts(&Names::default(), &Names::default());
    admit(Site::Spectator, &[dummy(7)], [value.as_view()])?;
    watch.finish()?;

    let watch = Watch::start("G");
    let finished = prefactor::finish_labels(&value, &lorentz, &Names::default())?;
    assert!(!finished.is_zero());
    assert_eq!(Names::of([finished.as_view()]).len(), 2);
    let release = &counts().given[&Site::Release];
    assert_eq!(
        (release.asked, release.names, release.with_epsilon),
        (1, 2, 1)
    );
    watch.finish()?;

    // the next names of the counter stand in the value already: every number near the counter's
    let start = i64::try_from(
        match fresh_names(Site::Release, 1, [x().as_view()])?[0].as_view() {
            AtomView::Fun(f) => f.get(0),
            _ => return Err(eyre!("dummy(N)")),
        },
    )
    .map_err(|_| eyre!("N"))?;
    let taken = (0..20_000)
        .map(|n| q(n, bar(&dummy(start + n))))
        .collect::<Vec<_>>();
    let taken = Atom::add_many(&taken);
    let watch = Watch::start("G");
    let (guard, ..) = refused(fresh_names(
        Site::Spectator,
        2,
        [value.as_view(), taken.as_view()],
    ));
    assert_eq!(guard, "name_given_twice");
    let spectator = value.clone() + &taken;
    assert_eq!(
        refused(prefactor::release_reserved_labels(&spectator)).0,
        "name_given_twice"
    );
    drop(watch);

    // the two sites that rename a stored result: the refusal of the first is an error, of the second waits
    let labels = [d(1)];
    let forbidden = labels
        .iter()
        .chain([&taken])
        .map(|label| label.as_view())
        .collect();
    let watch = Watch::start("G");
    let bound = q(1, bar(&d(1))) * q(2, bar(&d(1)));
    assert_eq!(
        refused(open_slots::freshen_colliding_internal_labels(
            &bound, &forbidden, false
        ))
        .0,
        "name_given_twice"
    );
    drop(watch);
    let watch = Watch::start("G");
    assert_eq!(
        open_slots::freshen_colliding_bound_labels(&bound, &forbidden),
        None
    );
    assert_eq!(
        refused(prefactor::finish_labels(&x(), &lorentz, &Names::default())).0,
        "name_given_twice"
    );
    drop(watch);
    let watch = Watch::start("G");
    let forbidden = labels.iter().map(|label| label.as_view()).collect();
    let renamed =
        open_slots::freshen_colliding_bound_labels(&bound, &forbidden).expect("a fresh name");
    assert_eq!(
        open_slots::bound_normal_form(&renamed),
        open_slots::bound_normal_form(&bound)
    );
    watch.finish()
}

/// Guard 3, labels put back into a stored value: one that stands there already as a summed one, or that comes back for
/// two labels of the chart, is refused before it is put in; the Levi-Civita tensor would be zero without a word (shown
/// on the same replacement). One label for the spinor and the colour index of a line passes.
#[test]
fn a_label_put_back_onto_a_standing_one_is_refused() -> Result<()> {
    test_initialise()?;
    let chart = |n: i64| function!(GS.uvaind, open_slots::OPEN_CHART, n);
    let (a, b, d) = (dummy(5), dummy(6), AbstractIndex::new_dummy_at(7).to_atom());
    let stored = epsilon([bar(&chart(0)), bar(&chart(1)), bar(&d), bar(&dummy(9))]) * q(1, bar(&d));
    for (back, twice) in [([d.clone(), b.clone()], &d), ([a.clone(), a.clone()], &a)] {
        let silent = stored
            .replace(chart(0))
            .with(back[0].clone())
            .replace(chart(1))
            .with(back[1].clone());
        assert!(silent.is_zero(), "{silent}");
        let watch = Watch::start("G");
        let (guard, _, _, label, _) =
            refused(open_slots::restore_open_labels_signed(&stored, &back));
        assert_eq!(
            (guard, label),
            ("label_put_in_twice", twice.to_canonical_string())
        );
        drop(watch);
    }
    let watch = Watch::start("G");
    let (sign, value) = open_slots::restore_open_labels_signed(&stored, &[a.clone(), b.clone()])?;
    assert_eq!(
        sign * value,
        stored
            .replace(chart(0))
            .with(a.clone())
            .replace(chart(1))
            .with(b.clone())
    );
    let line = |spin: &Atom, colour: &Atom| {
        function!(
            symbol!("index_guards_tests::f"),
            function!(symbol!("spenso::bis"), 4, spin),
            { function!(symbol!("spenso::cof"), 3, colour) }
        )
    };
    let (_, value) = open_slots::restore_open_labels_signed(
        &line(&chart(0), &chart(1)),
        &[a.clone(), a.clone()],
    )?;
    assert_eq!(value, line(&a, &a));
    assert_eq!(
        counts().put_back,
        BTreeMap::from([(Store::Monomial, PutBack { asked: 2, slots: 4 })])
    );
    watch.finish()
}

/// Guard 3, a metric whose label goes into a Levi-Civita tensor: `g(a, b) eps(a, b, m, n) Q1(b) Q2(b)` has four `b`.
/// Removing the metric makes the tensor zero, and the term would be gone; refused, also when one of the other two
/// stands in a factor that the contraction does not know. `g(a, b) eps(a, b, m, n)` alone is a contraction, and is
/// zero; `g(a, b) eps(a, c, m, n)` with an open `b` passes.
#[test]
fn a_metric_that_puts_a_label_twice_into_the_epsilon_tensor_is_refused() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let hat = lorentz
        .hatted_dimension()
        .ok_or_else(|| eyre!("no hatted space"))?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let (a, b) = (label(1), label(2));
    let metric = function!(ETS.metric, bar(&a), bar(&b));
    let levi = |c: &Atom| epsilon([bar(&a), bar(c), bar(&label(3)), bar(&label(4))]);
    let contract = |value: &Atom| {
        open_slots::contract_parsed_partially(
            &open_slots::parse_monomial(value, hat),
            &open_slots::parse_monomial(&Atom::num(1), hat),
            hat,
        )
    };
    let word = function!(symbol!("index_guards_tests::f"), bar(&b)) * q(1, bar(&b));
    for others in [q(1, bar(&b)) * q(2, bar(&b)), word] {
        let watch = Watch::start("G");
        let outcome = contract(&(&metric * levi(&b) * others));
        assert!(matches!(outcome, PartialContraction::Fallback));
        let (guard, _, _, label, _) = refused(watch.finish());
        assert_eq!(
            (guard, label),
            ("label_put_in_twice", b.to_canonical_string())
        );
    }
    let watch = Watch::start("G");
    assert!(matches!(
        contract(&(&metric * levi(&b))),
        PartialContraction::Zero
    ));
    assert_eq!(counts().into_epsilon, 1);
    let outcome = contract(&(&metric * levi(&label(5))));
    assert!(!matches!(
        outcome,
        PartialContraction::Zero | PartialContraction::Fallback
    ));
    assert_eq!(counts().into_epsilon, 2);
    watch.finish()
}

/// Guard 3, the names `component(N)`: a vector inside an embedding or a Levi-Civita tensor below a square gets a name in
/// each copy, `PiBar(x, c) Q1(c) PiBar(x, c') Q1(c')`, also when the square is inside a sum, and the value stays the
/// same. Below another power it is refused before the name is put in, and so is a new name that stands in the value
/// already. The same object to the first power passes with one name for each vector, also beside the square of another
/// object and beside names given before, and so does a square without a vector to be written.
#[test]
fn a_component_name_is_given_to_each_copy_of_a_square() -> Result<()> {
    test_initialise()?;
    let compact = |n: i64| q(n, Minkowski {}.new_rep(4).to_symbolic([]));
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let embedded = |n: i64| function!(BMHV.bar, full(&label(1)), compact(n));
    let levi = epsilon([bar(&label(1)), bar(&label(2)), compact(1), compact(2)]);
    // an input that the forest cannot write: the second vector has a coefficient that is zero once it is multiplied out
    let s = Atom::var(symbol!("index_guards_tests::s"));
    let zero = &s * (&s + 1) - s.pow(2) - &s;
    assert!(!zero.is_zero() && zero.expand().is_zero());
    let whole = q(1, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
    let hidden = epsilon([
        bar(&label(1)),
        bar(&label(2)),
        bar(&label(3)),
        &whole + zero * compact(2),
    ]);
    let component: Symbol = symbol!("gammalooprs_uv_bmhv::component");
    for (value, names) in [
        (embedded(1).pow(2), 2),
        (levi.clone().pow(2), 4),
        (
            (x() + embedded(1).pow(2)) * q(3, full(&label(2))) * q(5, full(&label(2))),
            2,
        ),
        ((embedded(1) + embedded(2)).pow(2), 4),
    ] {
        let watch = Watch::start("G");
        let written = compact_vectors_in_components(&value)?;
        assert_eq!(counts().component.names, names, "{value}");
        assert!(written.contains_symbol(component), "{written}");
        let twice = index_watch::repeated(written.as_view(), Reading::Given(&|_| true));
        assert!(twice.is_none(), "{written}: {twice:?}");
        assert_eq!(number(&written)?, number(&value)?, "{value}");
        watch.finish()?;
    }
    // a sum of vectors of two spaces: the new slot could belong to one of them only
    let mixed = epsilon([
        bar(&label(1)),
        bar(&label(2)),
        bar(&label(3)),
        &whole + compact(2),
    ]);
    for value in [&hidden, &mixed, &(x() + mixed.clone().pow(2))] {
        let _watch = Watch::start("G");
        let guard = refused(compact_vectors_in_components(value)).0;
        assert_eq!(guard, "component_in_two_spaces", "{value}");
    }
    {
        let power = embedded(1).pow(-1);
        let watch = Watch::start("G");
        let (guard, _, _, label, term) = refused(compact_vectors_in_components(&power));
        assert_eq!(guard, "name_in_both_copies");
        assert_eq!(label, power.to_canonical_string());
        assert_eq!(term, excerpt(&power));
        assert_eq!(counts().component.names, 0);
        drop(watch);
    }
    let watch = Watch::start("G");
    let right = embedded(1) * &levi * q(3, full(&label(3))).pow(2);
    let written = compact_vectors_in_components(&right)?;
    assert!(written.contains_symbol(component), "{written}");
    let square = q(3, full(&label(3))).pow(2);
    assert_eq!(compact_vectors_in_components(&square)?, square);
    let component = counts().component;
    assert_eq!(
        (
            component.asked,
            component.with_names,
            component.names,
            component.with_labels_in_powers
        ),
        (2, 1, 3, 1)
    );
    // written again: no compact vector is left, so no name is given
    assert_eq!(compact_vectors_in_components(&written)?, written);
    // one more vector beside the names of the first time
    let again = compact_vectors_in_components(&(&written * embedded(4)))?;
    assert!(again.contains_symbol(symbol!("gammalooprs_uv_bmhv::component")));
    assert_eq!(counts().component.names, 4);
    watch.finish()?;

    // the next names of the counter stand in the value already
    let mut last = 0;
    again.as_view().visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && f.get_symbol() == symbol!("gammalooprs_uv_bmhv::component")
        {
            last = last.max(i64::try_from(f.get(0)).unwrap_or(0));
        }
        true
    });
    let taken: Vec<Atom> = (last..last + 20_000)
        .map(|n| {
            q(
                n,
                bar(&function!(symbol!("gammalooprs_uv_bmhv::component"), n)),
            )
        })
        .collect();
    let _watch = Watch::start("G");
    let (guard, ..) = refused(compact_vectors_in_components(
        &(embedded(1) + Atom::add_many(&taken)),
    ));
    assert_eq!(guard, "name_given_twice");
    Ok(())
}

/// Run by `the_square_of_an_epsilon_with_sums_behind_the_algebra`, in a process of its own: a broken condition 1 ends it.
#[test]
#[ignore = "can end its process"]
fn the_square_of_an_epsilon_child() -> Result<()> {
    let Ok(case) = std::env::var("INDEX_GUARDS_CHILD") else {
        return Ok(());
    };
    test_initialise()?;
    let lorentz = direct()?;
    let (space, kind) = case.split_once(' ').ok_or_else(|| eyre!("{case}"))?;
    let dimension = match space {
        "full" => Atom::var(GS.dim),
        "hatted" => Atom::var(lorentz.hatted_dimension().ok_or_else(|| eyre!("dh"))?),
        _ => Atom::num(4),
    };
    let vector = |n: i64| q(n, Minkowski {}.to_symbolic([dimension.clone()]));
    let sum = |n: i64| vector(n) + vector(n + 4);
    let slot = |n: i64| {
        let label = function!(GS.hedgeaind, n, 1);
        Minkowski {}.to_symbolic([dimension.clone(), label])
    };
    let square = match kind {
        "one vector" => epsilon([slot(1), slot(2), slot(3), vector(1)]),
        "one sum" => epsilon([slot(1), slot(2), slot(3), sum(1)]),
        "one multiple" => epsilon([slot(1), slot(2), slot(3), vector(1) * 2]),
        "minus one vector" => epsilon([slot(1), slot(2), slot(3), -vector(1)]),
        "a sum and a vector" => epsilon([slot(1), slot(2), sum(1), vector(2)]),
        "two sums" => epsilon([slot(1), slot(2), sum(1), sum(2)]),
        "sums" => epsilon([1, 2, 3, 4].map(sum)),
        "multiples" => epsilon([1, 2, 3, 4].map(|n| vector(n) * 2)),
        "three sums" => epsilon([sum(1), sum(2), sum(3), vector(4)]),
        _ => epsilon([1, 2, 3, 4].map(vector)),
    }
    .pow(2);
    let watch = Watch::start("G");
    let result = lorentz.after_integration(square.clone());
    let component = counts().component;
    let rules: Vec<_> = watch
        .asked_since_start()
        .into_iter()
        .filter(|(name, times)| *times > 0 && name.contains("epsilon"))
        .collect();
    println!("COUNTS {component:?} {rules:?}");
    match result {
        Ok(value) => {
            let component = symbol!("gammalooprs_uv_bmhv::component");
            let own = |label: AtomView<'_>| matches!(label, AtomView::Fun(f) if f.get_symbol() == component);
            index_watch::check("a test", value.as_view(), &own);
            println!(
                "VALUE, one name in two sums: {:?} | {}",
                index_watch::take_found().map(|found| (found.slot.to_string(), found.times)),
                value.to_canonical_string()
            );
            watch.finish()
        }
        Err(error) => {
            println!("ERROR {error:?}");
            let (guard, _, _, label, _) = refused::<Atom>(Err(error));
            println!("REFUSED {guard} | {label}");
            Ok(())
        }
    }
}

/// Guard 3 behind the algebra of a node: the square of a Levi-Civita tensor with a sum in all four places stays a
/// square there, and its vectors then get names, one for each copy. Every outcome but a value that holds one name in
/// both is allowed; `full sums` and `hatted sums` must give a value.
#[test]
fn the_square_of_an_epsilon_with_sums_behind_the_algebra() {
    let mut kept = Vec::new();
    for space in ["full", "hatted", "barred"] {
        for kind in [
            "sums",
            "multiples",
            "three sums",
            "vectors",
            "one vector",
            "one sum",
            "one multiple",
            "minus one vector",
            "a sum and a vector",
            "two sums",
        ] {
            let case = format!("{space} {kind}");
            let child = std::process::Command::new(std::env::current_exe().unwrap())
                .args(["--ignored", "--exact", "--nocapture"])
                .arg("uv::index_guards_tests::the_square_of_an_epsilon_child")
                .env("INDEX_GUARDS_CHILD", &case)
                .output()
                .unwrap();
            let said = String::from_utf8_lossy(&child.stdout).into_owned();
            let stopped = String::from_utf8_lossy(&child.stderr).into_owned();
            let line = |of: &str, start: &str| {
                of.lines()
                    .find(|line| line.starts_with(start))
                    .map(|line| line.chars().take(700).collect::<String>())
            };
            let outcome = line(&said, "REFUSED")
                .or_else(|| line(&said, "VALUE"))
                .or_else(|| line(&stopped, "STOPPED BY NAME"))
                .unwrap_or_else(|| format!("nothing said: {said} {stopped}"));
            println!(
                "epsilon | {case} | {:?} | {outcome} | {:?}",
                child.status.code(),
                line(&said, "COUNTS")
            );
            kept.push((case, child.status.code(), outcome));
        }
    }
    for (case, code, outcome) in &kept {
        let expected = match case.as_str() {
            "full sums" | "hatted sums" => {
                *code == Some(0) && outcome.starts_with("VALUE, one name in two sums: None")
            }
            _ => {
                outcome.starts_with("REFUSED")
                    || outcome.starts_with("VALUE, one name in two sums: None")
                    || *code == Some(86) && outcome.starts_with("STOPPED BY NAME")
            }
        };
        assert!(expected, "{case}: {code:?} {outcome}");
    }
}

/// What stands behind that case without the detectors: the vectors in components with one name in both copies. The
/// algebra behind the next integration and the key writer refuse such a value themselves.
#[test]
fn a_square_with_one_component_name_is_refused_when_it_is_read_again() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let hat = lorentz.hatted_dimension().ok_or_else(|| eyre!("dh"))?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let name = |n: i64| function!(symbol!("gammalooprs_uv_bmhv::component"), 900_000 + n);
    for dimension in [Atom::num(4), Atom::var(GS.dim), Atom::var(hat)] {
        let slot = |label: Atom| Minkowski {}.to_symbolic([dimension.clone(), label]);
        for dressed in 1..=4 {
            for sum in [true, false] {
                let mut places = [1, 2, 3, 4].map(|n| slot(label(n)));
                let mut vectors = Atom::num(1);
                for n in 0..dressed {
                    let place = slot(name(n));
                    let vector = if sum {
                        q(n, place.clone()) + q(n + 4, place.clone())
                    } else {
                        q(n, place.clone()) * 2
                    };
                    vectors *= vector;
                    places[n as usize] = place;
                }
                let value = (epsilon(places) * vectors).pow(2);
                let case = format!("{dimension}, {dressed} dressed, sums: {sum}");
                let read = lorentz.after_integration(value.clone());
                let keys = lorentz.canonical_keys(&BTreeMap::from([((0, 0), value)]));
                for (place, result) in [
                    ("after_integration", read.map(|value| value.to_string())),
                    ("canonical_keys", keys.map(|keys| format!("{keys:?}"))),
                ] {
                    let said = match &result {
                        Ok(value) => format!("VALUE {value}"),
                        Err(error) => format!("{error:#}"),
                    };
                    let said: String = said.chars().take(300).collect();
                    println!("again | {case} | {place} | {said}");
                    let refusal = match place {
                        "canonical_keys" => "index name (canonical keys)",
                        _ => "on more than two compatible",
                    };
                    assert!(said.contains(refusal), "{case}, {place}: {said}");
                }
            }
        }
    }
    Ok(())
}

/// What a caller of `compact_vectors_in_components` hands over: epsilons in one product with the copies of a power, the
/// terms of a sum apart; vectors in them, bare and dressed; embeddings. And how the rounds of the algebra end: a pair
/// with a dressed argument beside an index is deferred, a bare pair is opened.
#[test]
fn what_a_caller_holds_is_read() -> Result<()> {
    test_initialise()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let p = |n: i64| q(n, Minkowski {}.new_rep(4).to_symbolic([]));
    let of = |vector: Atom| epsilon([bar(&label(1)), bar(&label(2)), bar(&label(3)), vector]);
    let embedded = |vector: Atom| function!(BMHV.bar, full(&label(1)), vector);
    let (open, bare, sum) = (of(bar(&label(4))), of(p(1)), of(p(1) + p(2)));
    let read = |value: Atom| {
        let held = Held::of(value.as_view());
        let one = [held.epsilon, held.epsilon_with_vector, held.epsilon_dressed];
        let two = [
            held.two_epsilons,
            held.two_epsilons_with_vector,
            held.two_epsilons_dressed,
        ];
        let powers = [held.power_of_epsilon, held.power_of_epsilon_with_vector];
        let embeddings = [
            held.embedding,
            held.embedding_with_vector,
            held.embedding_dressed,
            held.power_of_embedding_with_vector,
        ];
        assert_eq!(held.values, 1);
        (one, two, powers, embeddings)
    };
    let (no, none) = ([0; 3], [0; 4]);
    assert_eq!(read(x() * p(1)), (no, no, [0; 2], none));
    assert_eq!(read(&bare + x() * &sum), ([1; 3], no, [0; 2], none));
    assert_eq!(
        read(&open * of(p(3)) + &sum),
        ([1; 3], [1, 1, 0], [0; 2], none)
    );
    assert_eq!(read(open.pow(2)), ([1, 0, 0], [1, 0, 0], [1, 0], none));
    assert_eq!(
        read(x() + bare.clone().pow(2)),
        ([1, 1, 0], [1, 1, 0], [1; 2], none)
    );
    assert_eq!(read((x() + &sum).pow(2)), ([1; 3], [1; 3], [1; 2], none));
    assert_eq!(
        read(of(p(1) * 2) * of(-p(3))),
        ([1; 3], [1; 3], [0; 2], none)
    );
    assert_eq!(
        read(embedded(p(1)) * &sum),
        ([1; 3], no, [0; 2], [1, 1, 0, 0])
    );
    assert_eq!(
        read(function!(BMHV.bar, full(&label(1)), bar(&label(2))).pow(2)),
        (no, no, [0; 2], [1, 0, 0, 0])
    );
    assert_eq!(read(embedded(p(1) + p(2)).pow(2)), (no, no, [0; 2], [1; 4]));
    // by the line that calls
    let watch = Watch::start("G");
    compact_vectors_in_components(&sum)?;
    let line = line!() - 1;
    let callers = counts().component.by_caller;
    assert_eq!(
        callers.keys().collect::<Vec<_>>(),
        [&format!("line {line}")]
    );
    assert_eq!(callers[&format!("line {line}")].epsilon_dressed, 1);
    watch.finish()?;

    let lorentz = direct()?;
    let rounds = |value: Atom| {
        let watch = Watch::start("G");
        let value = lorentz.after_integration(value);
        let rounds = index_watch::seen().map(|seen| seen.rounds);
        drop(watch);
        (value.is_ok(), rounds.unwrap_or_default())
    };
    // The pair rule leaves a dressed pair as it stands, and the round still ends as complete: only the count of the
    // pairs left shows it. The vectors in components then have a name for each copy.
    for (value, left) in [(bare.pow(2), 0), (sum.pow(2), 1)] {
        let (ok, rounds) = rounds(value);
        println!("rounds | {ok} | {rounds:?}");
        assert_eq!((ok, rounds.capped, rounds.deferred), (true, 0, 0));
        assert_eq!(rounds.two_epsilons_left.min(1), left);
    }
    Ok(())
}

/// The detectors of one name in the copies of a square, each on the function that rewrites it: the algebra on the square
/// of a trace with a full letter, Spenso's writing of a trace with spinor indices, and the key writer's split of a full
/// vector. Each gives the copies names of their own and the value of the same expression with a name for every sum; the
/// counts say that both were read. A value with one name in both copies, handed to the detector of the place, is refused
/// with the place, the graph and the node.
#[test]
fn a_square_gets_names_for_each_copy_at_its_place() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let barred = q(1, Minkowski {}.new_rep(4).to_symbolic([]));
    let word = |n: i64| {
        let letter =
            |slot: Atom| function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, slot);
        let letters = vec![letter(full(&label(n))), letter(barred.clone())];
        trace!(Bispinor {}.new_rep(4).to_symbolic([]); letters)
    };
    let vector = |n: i64| q(1, full(&label(n)));
    type Place<'a> = &'a dyn Fn(&Atom) -> Result<Atom>;
    let algebra: Place<'_> = &|value| lorentz.after_integration(value.clone());
    let unfolded: Place<'_> = &|value| Integrated::materialize_tensor_view(value.as_view());
    let split: Place<'_> = &|value| {
        Ok(blocks::split_full(
            value,
            GS.dim,
            lorentz.hatted_dimension().ok_or_else(|| eyre!("dh"))?,
        ))
    };
    for (name, place, square, product) in [
        (
            "tensor_rules",
            algebra,
            word(1).pow(2),
            word(1) * word(2) * metric_with(&label(1), &label(2)),
        ),
        (
            "materialize_tensor",
            unfolded,
            word(1).pow(2),
            word(1) * word(2) * metric_with(&label(1), &label(2)),
        ),
        ("split_full", split, vector(1).pow(2), vector(2).pow(2)),
    ] {
        let watch = Watch::start("G");
        at_node("{A}");
        let clash = (q(1, full(&label(3))) * q(2, full(&label(3)))).pow(2);
        let _ = index_guards::copies(name, clash.as_view(), &|_| true);
        at_node("{B}");
        let (guard, graph, node, ..) = refused(watch.finish());
        assert_eq!((guard, graph.as_str(), node.as_str()), (name, "G", "{A}"));
        let mut values = Vec::new();
        for value in [&square, &product] {
            let watch = Watch::start("G");
            values.push(place(value)?);
            let seen = index_watch::seen().ok_or_else(|| eyre!("no watch"))?;
            let counts = &seen.places[name];
            assert!(
                counts.asked > 0 && counts.with_given > 0,
                "{name} {counts:?}"
            );
            assert_eq!((counts.powers_of_sums, counts.found), (0, 0), "{name}");
            watch.finish()?;
        }
        println!("each copy | {name} | {} | {}", values[0], values[1]);
        assert_eq!(number(&values[0])?, number(&values[1])?, "{name}");
        assert_eq!(number(&values[0])?, number(&square)?, "{name}");
    }
    Ok(())
}

/// A gamma matrix with a tensor of two slots as its argument, one barred and one full. Neither slot alone is the space of
/// the matrix, so no rule may take one for it. The check of the ports refuses the text by name before the algebra, at
/// every entrance. The same trace with one momentum in each matrix passes. By hand, with barred matrices `gb(m)`:
/// `gb(m) pb gb(m) = -2 pb` and `gb(m) ph gb(m) = -4 ph`, so that `tr(gb(m) p gb(m) q) = 4 (-2 pb.qb - 4 ph.qh)`.
/// A control: the check of the ports is older than the rules for embeddings.
#[test]
fn a_gamma_with_a_tensor_of_two_slots_is_refused_before_the_algebra() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let hat = lorentz.hatted_dimension().ok_or_else(|| eyre!("dh"))?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let without_index = |dimension: Atom| Minkowski {}.to_symbolic([dimension]);
    let full = without_index(Atom::var(GS.dim));
    let letter = |slot: Atom| function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, slot);
    let sandwich = |first: &Atom, second: &Atom| {
        let barred = letter(bar(&label(1)));
        let letters = vec![
            barred.clone(),
            letter(first.clone()),
            barred,
            letter(second.clone()),
        ];
        trace!(Bispinor {}.new_rep(4).to_symbolic([]); letters)
    };
    let [first, second] = [
        spenso::tensor_symbol!("index_guards_tests::first_of_two_slots"),
        spenso::tensor_symbol!("index_guards_tests::second_of_two_slots"),
    ]
    .map(|head| function!(head, bar(&label(2)), &full));
    let end = |n: i64| Bispinor {}.new_rep(4).to_symbolic([label(n)]);
    let five = function!(AGS.gamma5, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    let open_word = chain!(end(21), end(22); vec![five, letter(first.clone())]);

    let algebra = lorentz.local_algebra();
    type Place<'a> = &'a dyn Fn(&Atom) -> Result<Atom>;
    let behind: Place<'_> = &|value| lorentz.after_integration(value.clone());
    let local: Place<'_> = &|value| local_4d::contract_to_dots(value, &algebra);
    let keys: Place<'_> = &|value| {
        let keys = lorentz.canonical_keys(&BTreeMap::from([((0, 0), value.clone())]))?;
        Ok(Atom::add_many(keys.into_values().collect::<Vec<_>>()))
    };
    let places = [
        ("after_integration", behind),
        ("contract_to_dots", local),
        ("canonical_keys", keys),
    ];
    for (name, text) in [
        ("a trace", sandwich(&first, &second)),
        ("an open word behind gamma5", open_word),
    ] {
        for (place, run) in places {
            let error = run(&text).expect_err(name);
            println!("two slots | {name} | {place} | {error:#}");
            assert!(
                matches!(
                    error.downcast_ref::<TensorInferenceError>(),
                    Some(TensorInferenceError::InvalidBuiltinSignature {
                        factory: "gamma",
                        ..
                    })
                ),
                "{name}, {place}: {error:#}"
            );
        }
    }

    let dot = |dimension: Atom| {
        let slot = without_index(dimension);
        function!(SPENSO_TAG.dot, q(1, slot.clone()), q(2, slot))
    };
    let right = dot(Atom::num(4)) * -8 + dot(Atom::var(hat)) * -16;
    let text = sandwich(&q(1, full.clone()), &q(2, full.clone()));
    for (place, run) in places {
        // the text minus its value by hand, as the key writer has a form of its own
        let left = run(&(&text - &right))?;
        println!("one slot | {place} | {left}");
        assert!(
            left.is_zero() || number(&left)?.is_zero(),
            "{place}: {left}"
        );
    }
    Ok(())
}

/// The square of an open sum with a closed pair in one term, `(a p(y) + b r(y) s(x) u(x))^2`: alone, with a name of its
/// own for `x` in each copy, beside a number, and beside another pair. `y` joins the two copies, and `x` is summed in
/// each of them. So by hand it is `a^2 p.p + 2 a b p.r s.u + b^2 r.r (s.u)^2`; one name `x` for both copies would give
/// `s.s u.u` in the place of `(s.u)^2`.
/// A control: the two entrances give each copy its names without the rule of the collector.
#[test]
fn the_square_of_an_open_sum_keeps_the_pair_of_each_copy() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let algebra = lorentz.local_algebra();
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let [a, b, m] = [
        symbol!("index_guards_tests::a"),
        symbol!("index_guards_tests::b"),
        symbol!("index_guards_tests::m"),
    ]
    .map(Atom::var);
    for dimension in [Atom::num(4), Atom::var(GS.dim)] {
        let at = |n: i64, name: i64| {
            let slot = Minkowski {}.to_symbolic([dimension.clone(), label(name)]);
            q(n, slot)
        };
        let dot = |i: i64, j: i64| {
            let slot = Minkowski {}.to_symbolic([dimension.clone()]);
            function!(SPENSO_TAG.dot, q(i, slot.clone()), q(j, slot))
        };
        // p, r, s and u are the momenta 1 to 4; y is the label 1, x the label 2 or 3
        let copy = |x: i64| &a * at(1, 1) + &b * at(2, 1) * at(3, x) * at(4, x);
        let square = copy(2).pow(2);
        let right = a.clone().pow(2) * dot(1, 1)
            + &a * &b * dot(1, 2) * dot(3, 4) * 2
            + b.clone().pow(2) * dot(2, 2) * dot(3, 4).pow(2);
        for (name, text, right) in [
            ("alone", square.clone(), right.clone()),
            ("a name in each copy", copy(2) * copy(3), right.clone()),
            ("beside a number", &square + &m, &right + &m),
            (
                "beside another pair",
                &square * at(5, 4) * at(6, 4),
                &right * dot(5, 6),
            ),
        ] {
            let right = number(&right)?;
            for (place, value) in [
                (
                    "contract_to_dots",
                    local_4d::contract_to_dots(&text, &algebra)?,
                ),
                (
                    "after_integration",
                    lorentz.after_integration(text.clone())?,
                ),
            ] {
                println!("open sum | {dimension} | {name} | {place} | {value}");
                assert_eq!(
                    number(&value)?,
                    right,
                    "{dimension}, {name}, {place}: {value}"
                );
            }
        }
    }
    Ok(())
}

/// The open indices of factors that are multiplied, by their spaces: a port in one space in both factors is no finding,
/// one in `4` beside `d` is, also if it stands so in one term only; summed indices are none. Nothing is refused.
#[test]
fn the_spaces_of_the_ports_are_counted() -> Result<()> {
    test_initialise()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let summed = q(7, bar(&label(9))) * q(8, bar(&label(9)));
    let parent = q(3, full(&label(1))) * q(4, full(&label(2))) * q(5, full(&label(3)));
    let child = q(1, full(&label(1))) * (q(1, full(&label(2))) + q(2, bar(&label(2)))) * &summed;
    let watch = Watch::start("G");
    index_guards::ports("one", [child.as_view(), parent.as_view()]);
    index_guards::ports("two", [summed.as_view(), parent.as_view()]);
    index_guards::port_spaces("three", child.as_view());
    let counts = counts().ports;
    println!("ports | {counts:?}");
    let full = Atom::var(GS.dim).to_string();
    let apart = [(format!("4 and {full} with {full}"), 1)];
    assert_eq!((counts["one"].asked, counts["one"].open), (1, 2));
    assert_eq!(counts["one"].spaces, BTreeMap::from(apart));
    assert_eq!((counts["two"].open, counts["two"].spaces.len()), (0, 0));
    assert_eq!(counts["three"].open, 2);
    assert_eq!(counts["three"].spaces[&format!("mink 4 and {full}")], 1);
    watch.finish()
}

/// The finished value of a node: a label of a square in two other factors of a term, and a sum closed below a square,
/// are found before anything is renamed. Two labels pass.
#[test]
fn a_label_that_stands_four_times_in_a_finished_value_is_refused() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let vector = |n: i64, x: i64| q(n, full(&function!(GS.hedgeaind, x, 1)));
    let term = |x: i64| vector(1, 1).pow(2) * vector(2, x) * vector(3, x);
    let closed = |x: i64| vector(1, x) * vector(2, x);
    let finish = |value: &Atom| prefactor::finish_labels(value, &lorentz, &Names::default());
    for (clash, apart) in [
        (term(1), term(2)),
        (term(1) + closed(3), term(2) + closed(3)),
        (closed(1) * closed(1), closed(1) * closed(2)),
    ] {
        let _watch = Watch::start("G");
        assert_eq!(refused(finish(&clash)).0, "node_value", "{clash}");
        let watch = Watch::start("G");
        finish(&apart)?;
        let seen = index_watch::seen().ok_or_else(|| eyre!("no watch"))?;
        assert_eq!(seen.places["node_value"].asked, 1);
        watch.finish()?;
    }
    Ok(())
}

/// How the detectors count: the copies of a power, the most of the terms of a sum, functions as products; a sum inside
/// the base of a power is the copy's own unless its name was given by the place.
#[test]
fn the_detectors_count_the_copies_of_a_power() -> Result<()> {
    test_initialise()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let pair = |a: i64, b: i64| q(a, full(&label(1))) * q(b, full(&label(1)));
    let all: Reading<'_> = Reading::Given(&|_| true);
    let head = symbol!("index_guards_tests::f");
    for (value, given, any) in [
        (pair(1, 2), false, false),
        (q(1, full(&label(1))).pow(2), false, false),
        (pair(1, 2).pow(2), true, true),
        (metric_with(&label(1), &label(2)).pow(4), true, true),
        ((pair(1, 2) + x()).pow(2), true, false),
        ((pair(1, 2) + pair(3, 4)) * x(), false, false),
        ((pair(1, 2) + x()) * q(3, full(&label(1))), true, false),
        (function!(head, pair(1, 2)).pow(2), true, false),
        (
            function!(head, pair(1, 2)) * q(3, full(&label(1))),
            true,
            true,
        ),
        ((x() + q(1, full(&label(1)))).pow(3), true, true),
        (
            q(1, full(&label(1))).pow(2) * q(2, bar(&label(1))).pow(2),
            false,
            false,
        ),
    ] {
        let found = |reading| index_watch::repeated(value.as_view(), reading).is_some();
        assert_eq!((found(all), found(Reading::Any)), (given, any), "{value}");
    }
    Ok(())
}

/// The values of two disjoint subgraphs share no index: not a summed one, also where a sum hides it from the product,
/// and no open one.
/// The names of a row in both notations, `mink(d, x)` and Vakint's bare `x`, with the copies of a power, a sum in the row
/// and the names of its slots.
#[test]
fn one_name_in_a_whole_row_is_counted() -> Result<()> {
    test_initialise()?;
    let s = &vakint::symbols::S;
    let (a, b) = (dummy(7), dummy(8));
    let p = |n: i64, name: &Atom| function!(s.p, n, name.clone());
    let k = |n: i64, name: &Atom| function!(s.k, n, name.clone());
    let g = |one: &Atom, two: &Atom| function!(s.g, one.clone(), two.clone());
    let compact = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
    let none: [Atom; 0] = [];
    let slot = [a.clone()];
    for (what, slots, row, summed, clash) in [
        (
            "two products",
            &none[..],
            p(1, &a) * p(2, &a) * p(3, &b) * p(4, &b),
            true,
            false,
        ),
        (
            "a name three times",
            &none[..],
            p(1, &a) * p(2, &a) * g(&a, &b),
            true,
            true,
        ),
        (
            "the square of a metric",
            &none[..],
            g(&a, &b).pow(2),
            true,
            false,
        ),
        (
            "a loop momentum squared and its name",
            &none[..],
            k(1, &a).pow(2) * p(2, &a),
            true,
            true,
        ),
        (
            "in a slot and bare",
            &none[..],
            q(1, full(&a)) * p(2, &a) * k(1, &a),
            true,
            true,
        ),
        (
            "an inverse square and its name",
            &none[..],
            p(1, &a).pow(-2) * p(2, &a),
            true,
            true,
        ),
        (
            "once in each term of a sum",
            &none[..],
            (p(1, &a) + p(2, &a)) * p(3, &a),
            true,
            false,
        ),
        (
            "twice in one term of a sum",
            &none[..],
            (p(1, &a) * p(2, &a) * p(3, &b) + p(3, &b)) * p(4, &a),
            true,
            true,
        ),
        ("a slot and a vector", &slot[..], p(1, &a), true, false),
        (
            "a slot and a product",
            &slot[..],
            p(1, &a) * p(2, &a),
            true,
            true,
        ),
        ("an open name", &none[..], p(1, &a), false, false),
        (
            "compact vectors",
            &none[..],
            p(1, &compact) * p(2, &compact) * p(3, &compact) * k(1, &compact),
            false,
            false,
        ),
    ] {
        let _watch = Watch::start("G");
        let result = index_guards::whole_row("names of a table row", slots, row.as_view());
        let silent = counts().silent["names of a table row"].clone();
        let seen = (silent.asked, silent.with_summed, silent.refused);
        assert_eq!(seen, (1, u64::from(summed), u64::from(clash)), "{what}");
        match clash {
            false => assert!(result.is_ok(), "{what}: {result:?}"),
            true => assert_eq!(refused(result).0, "names of a table row", "{what}"),
        }
    }
    Ok(())
}

#[test]
fn one_index_in_the_values_of_two_siblings_is_refused() -> Result<()> {
    test_initialise()?;
    let pair = |n: i64, name: &Atom| q(n, bar(name)) * q(n + 1, bar(name));
    let end = |n: i64| full(&function!(GS.hedgeaind, n, 1));
    let first = q(1, end(1)) * (pair(1, &dummy(7)) + x());
    for (second, clash) in [
        (q(5, end(2)) * (pair(5, &dummy(8)) + x()), None),
        // another dimension is another index for the algebra
        (
            q(5, end(2)) * q(6, full(&dummy(7))) * q(7, full(&dummy(7))),
            None,
        ),
        // hidden in a sum in both values: each reads as closed
        (q(5, end(2)) * (pair(5, &dummy(7)) + x()), Some(dummy(7))),
        (q(5, end(2)) * pair(5, &dummy(7)).pow(2), Some(dummy(7))),
        (
            q(5, end(1)) * pair(5, &dummy(8)),
            Some(function!(GS.hedgeaind, 1, 1)),
        ),
    ] {
        let _watch = Watch::start("G");
        let result = siblings([first.as_view(), second.as_view()]);
        assert_eq!(
            (
                counts().siblings.asked,
                counts().siblings.with_indices_in_two
            ),
            (1, 1)
        );
        match clash {
            None => result?,
            Some(label) => {
                let (guard, _, _, found, _) = refused(result);
                assert_eq!((guard, found), ("siblings", label.to_canonical_string()));
                assert!(pending().is_err());
            }
        }
    }
    Ok(())
}

/// Two sums over one name, or one below a power, are refused where the forest multiplies a value out or expands it in
/// a series, each case at the function itself. Names apart pass, and so do the squares of vectors.
#[test]
fn two_sums_of_one_name_are_refused_before_they_are_multiplied_out() -> Result<()> {
    test_initialise()?;
    let algebra = direct()?.local_algebra();
    let t = Atom::var(GS.rescale);
    let name = |n: i64| function!(GS.hedgeaind, n, 1);
    let pair = |n: i64| q(1, bar(&name(n))) * q(2, bar(&name(n)));
    let sum = |n: i64| pair(n) + x();
    let square = sum(1).pow(2);
    let beside = sum(1) * q(3, bar(&name(1))) * q(4, bar(&name(1)));
    let below = sum(1).pow(-1);
    let apart = sum(1) * sum(2) * q(3, bar(&name(3))).pow(2);

    let numerator = |value: &Atom| {
        let term = VakintTerm {
            integral: x(),
            numerator: value.clone(),
            vectors: Vec::new(),
        };
        prefactor::collect(&VakintExpression(vec![term])).map(|_| ())
    };
    let coefficient = |value: &Atom| coefficient_alias::regular_form(value, 1).map(|_| ());
    let epsilon = |value: &Atom| series_guarded(value, 1, &[GS.dim]).map(|_| ());
    // an open factor with the text inside, so that the step expands it
    let taylor = |value: &Atom| {
        let open = q(5, bar(&name(7))) * (value + &t) + q(6, bar(&name(7)));
        let product = open * q(8, bar(&name(7)));
        local_4d::taylor_at_unit_scale(&product, &algebra, 0).map(|_| ())
    };
    let places: [(&str, bool, &dyn Fn(&Atom) -> Result<()>); 4] = [
        ("numerator", false, &numerator),
        ("coefficient", true, &coefficient),
        ("series in epsilon", true, &epsilon),
        ("series of the Taylor step", true, &taylor),
    ];
    for (place, is_series, at) in places {
        for (value, wrong) in [
            (&square, true),
            (&beside, true),
            (&below, is_series),
            (&apart, false),
        ] {
            let _watch = Watch::start("G");
            at_node("{A}");
            let result = at(value);
            // the Taylor step asks for the order of a factor first; the base of an inverse power is left to its series
            let place = if place == "series of the Taylor step" && value != &below && wrong {
                "order of a factor"
            } else {
                place
            };
            assert!(counts().multiplied_out[place] > 0, "{place}");
            if wrong {
                let (guard, graph, node, label, term) = refused(result);
                assert_eq!(
                    (guard, graph.as_str(), node.as_str(), label),
                    (place, "G", "{A}", bar(&name(1)).to_canonical_string()),
                    "{value}"
                );
                assert!(!term.is_empty());
                assert!(pending().is_err());
            } else {
                result?;
                pending()?;
            }
        }
    }
    Ok(())
}

/// `contraction` refuses an index in a denominator as `guard`, by name and before it contracts. Refused, with `P = p1.p2`:
/// `(3 P + 5 P)^-1` with names of its own for each `P`, where the two terms become one product and the power would be
/// written on each of its factors; the same to the power -2; and `(c + P)^-1` beside a sum with the names of `P`, where
/// the outer sum could be closed inside the bracket. The value of `(8 P)^-1 p3.p4`, with `P` written without a name,
/// passes and is right.
fn no_index_in_a_denominator(
    guard: &str,
    contraction: &dyn Fn(&Atom) -> Result<Atom>,
) -> Result<()> {
    let slot = |i: i64| bar(&function!(GS.hedgeaind, i, 1));
    let dot = |n: i64, m: i64| {
        let compact = |n| q(n, Minkowski {}.new_rep(4).to_symbolic([]));
        function!(SPENSO_TAG.dot, compact(n), compact(m))
    };
    // `n.m` over the names `i` and `i + 1`
    let sum = |n: i64, m: i64, i: i64| {
        q(n, slot(i)) * function!(ETS.metric, slot(i), slot(i + 1)) * q(m, slot(i + 1))
    };
    let base = sum(1, 2, 1) * 3 + sum(1, 2, 3) * 5;
    for wrong in [
        base.pow(-1) * sum(3, 4, 5),
        base.pow(-2) * sum(3, 4, 5),
        (x() + sum(1, 2, 1)).pow(-1) * sum(3, 4, 1),
    ] {
        let _watch = Watch::start("G");
        at_node("{A}");
        let (found, graph, node, label, term) = refused(contraction(&wrong));
        assert_eq!(
            (found, graph.as_str(), node.as_str()),
            (guard, "G", "{A}"),
            "{wrong}"
        );
        let below = idenso::copies::in_a_denominator(wrong.as_view());
        assert_eq!(Some(label), below.map(|slot| slot.to_canonical_string()));
        assert!(!term.is_empty());
        assert!(pending().is_err());
    }
    let watch = Watch::start("G");
    let right = (dot(1, 2) * 8).pow(-1) * sum(3, 4, 1);
    let by_hand = dot(3, 4) / (dot(1, 2) * 8);
    assert!(!contraction(&right)?.is_zero());
    // the text minus its value by hand, as the key writer has a form of its own
    let left = contraction(&(&right - &by_hand))?;
    println!("in a denominator | {guard} | {left}");
    assert!(
        left.is_zero() || number(&left)?.is_zero(),
        "{guard}: {left}"
    );
    watch.finish()
}

#[test]
fn an_index_in_a_denominator_is_refused_by_simplify() -> Result<()> {
    test_initialise()?;
    let algebra = direct()?.pre_integration_algebra();
    no_index_in_a_denominator("index in a denominator, simplify", &|value| {
        simplify(value, &algebra)
    })
}

#[test]
fn an_index_in_a_denominator_is_refused_by_the_metric_contraction() -> Result<()> {
    test_initialise()?;
    no_index_in_a_denominator("index in a denominator, contract_metrics", &|value| {
        TermRewrites::contract_metrics(value.as_view())
    })
}

#[test]
fn an_index_in_a_denominator_is_refused_by_the_local_contraction() -> Result<()> {
    test_initialise()?;
    let algebra = direct()?.local_algebra();
    no_index_in_a_denominator("index in a denominator, contract_to_dots", &|value| {
        local_4d::contract_to_dots(value, &algebra)
    })
}

#[test]
fn an_index_in_a_denominator_is_refused_by_the_key_writer() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    no_index_in_a_denominator("index in a denominator, canonical", &|value| {
        let keys = lorentz.canonical_keys(&BTreeMap::from([((0, 0), value.clone())]))?;
        Ok(Atom::add_many(keys.into_values().collect::<Vec<_>>()))
    })
}

/// The physical projection reads the base of a power once. `ghat(a, b)^2` is `dh`, and `g(a, b)^2` is `d`: neither may
/// be dropped or made four, and the square of any other tensor is refused by name. Squares of vectors, of their
/// embeddings and of barred metrics are right as they are. Each text twice: nothing wrong may be kept from the first call.
#[test]
fn an_index_summed_over_the_copies_of_a_tensor_is_refused_by_the_projection() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let hatted = |n: i64| {
        Minkowski {}
            .new_rep(symbol!("UFO::dh"))
            .to_symbolic([label(n)])
    };
    let vector = |dimension: Atom| q(1, Minkowski {}.to_symbolic([dimension]));
    let open = q(3, full(&label(9)));
    let dimension = |slot: Atom| match slot.as_view() {
        AtomView::Fun(slot) => slot.get(0).to_owned(),
        _ => unreachable!("{slot} is a slot"),
    };
    // the third entry: the number that the square is
    for (square, found, number) in [
        (
            function!(ETS.metric, hatted(1), hatted(2)).pow(2),
            false,
            Some(dimension(hatted(1))),
        ),
        (
            function!(ETS.metric, full(&label(1)), full(&label(2))).pow(2),
            false,
            Some(dimension(full(&label(1)))),
        ),
        (
            function!(
                spenso::tensor_symbol!("index_guards_tests::t"),
                full(&label(1)),
                full(&label(2))
            )
            .pow(2),
            true,
            None,
        ),
        (q(1, full(&label(1))).pow(2), false, None),
        (q(1, bar(&label(1))).pow(2), false, None),
        (
            function!(BMHV.bar, full(&label(1)), vector(Atom::num(4))).pow(2),
            false,
            None,
        ),
        (
            function!(
                BMHV.hat,
                full(&label(1)),
                vector(Atom::var(symbol!("UFO::dh")))
            )
            .pow(2),
            false,
            None,
        ),
        (Atom::num(1), false, Some(Atom::num(1))),
    ] {
        for _ in 0..2 {
            let watch = Watch::start("G");
            let value = lorentz.projected_raw(&(&square * &open));
            let place = index_watch::seen()
                .and_then(|seen| seen.places.get("physical_projection").cloned());
            println!("projection | {square} | {value:?} | {place:?}");
            let refused = pending();
            assert_eq!(refused.is_err(), found, "{square}: {value:?}");
            assert_eq!(value.is_err(), found, "{square}: {value:?}");
            if let Err(error) = refused {
                assert!(error.to_string().contains("physical_projection"), "{error}");
            }
            if let Some(number) = &number {
                let right = (number * lorentz.projected_raw(&open)?).expand();
                assert_eq!(value?, right, "{square}");
            }
            drop(watch);
        }
    }
    Ok(())
}

/// Powers of Dirac words are counted whatever their exponent, and nothing else is.
#[test]
fn the_powers_of_dirac_words_are_counted() -> Result<()> {
    test_initialise()?;
    let word = trace!(Bispinor {}.new_rep(4).to_symbolic([]), AGS.gamma);
    let label = function!(GS.hedgeaind, 1, 1);
    let two = Atom::num(2);
    for (value, words) in [
        (word.pow(2), 1),
        (word.pow(-1), 1),
        (word.pow(Atom::var(symbol!("index_guards_tests::n"))), 1),
        ((&word + &two).pow(2) * &word, 1),
        (&word * &two, 0),
        (q(1, full(&label)).pow(2), 0),
    ] {
        let _watch = Watch::start("G");
        index_watch::look("a place", value.as_view());
        let seen = index_watch::seen().expect("the watch is on");
        let place = &seen.places["a place"];
        assert_eq!(
            (place.asked, place.powers_of_words, place.found),
            (1, words, 0),
            "{value}"
        );
    }
    Ok(())
}

/// A stored projection with a Spenso dummy is refused when it is read again, and only then; one without passes. On the
/// real function: `P` of a constant with a barred vector, twice.
#[test]
fn a_stored_projection_with_a_spenso_dummy_is_refused() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let watch = Watch::start("G");
    let d = AbstractIndex::new_dummy_at(4_711).to_atom();
    let monomial = q(1, full(&x()));
    let held = function!(BMHV.bar, bar(&x()), bar(&d)) * q(1, bar(&d));
    stored_projection(held.as_view(), monomial.as_view(), false)?;
    // a dummy that the monomial itself holds, and so the store's key, is the monomial's own
    let own = q(1, bar(&d)) * q(2, bar(&d));
    stored_projection((&own * &x()).as_view(), own.as_view(), true)?;
    assert_eq!(counts().stored.dummy_of_monomial, 1);
    let (guard, _, _, label, term) =
        refused(stored_projection(held.as_view(), monomial.as_view(), true));
    assert_eq!((guard, label), ("stored_dummy", d.to_canonical_string()));
    assert_eq!(term, monomial.to_canonical_string());
    drop(watch);
    let watch = Watch::start("G");
    let constant = q(71_001, full(&x())) * q(71_002, full(&function!(GS.hedgeaind, 5, 1)));
    let first = lorentz.projected_constant(&constant)?;
    assert_eq!(lorentz.projected_constant(&constant)?, first);
    assert!(!first.is_zero());
    let stored = counts().stored;
    assert_eq!(
        (stored.asked, stored.computed, stored.computed_with_dummy),
        (1, 1, 0)
    );
    watch.finish()
}

/// The labels that the split of the Taylor step compares: at the level of the product, by representation; a sum shows
/// its open labels, not those summed inside it; nothing below a function is hidden, and concrete components are none.
#[test]
fn the_split_compares_the_labels_of_the_product() -> Result<()> {
    test_initialise()?;
    let _watch = Watch::start("G");
    let (a, b) = (function!(GS.hedgeaind, 1, 1), function!(GS.hedgeaind, 2, 1));
    let sum = q(1, full(&a)) + metric_with(&a, &b) * q(2, full(&b));
    let square = q(3, full(&a)).pow(2);
    let inner = q(3, full(&b)).pow(2);
    let clash = |aside: &Atom, open: &Atom| {
        let mut split = SplitProduct::default();
        split.factor(aside.as_view(), false);
        split.factor(open.as_view(), true);
        split.check().is_err()
    };
    assert!(clash(&square, &sum), "the open label of a sum");
    assert!(!clash(&inner, &sum), "the label summed inside a term");
    assert!(
        clash(&square, &function!(symbol!("index_guards_tests::f"), &sum)),
        "below a function"
    );
    assert!(
        !clash(&q(3, bar(&a)).pow(2), &q(1, full(&a))),
        "in another dimension"
    );
    let concrete = function!(spenso::structure::abstract_index::AIND_SYMBOLS.cind, 0);
    assert!(
        !clash(&q(1, bar(&concrete)).pow(2), &q(2, bar(&concrete))),
        "a component"
    );
    Ok(())
}

fn metric_with(a: &Atom, b: &Atom) -> Atom {
    function!(ETS.metric, full(a), full(b))
}

/// The places without a planted case on their own function so far: the embedding of a loop momentum whose index
/// stands four times, which is refused before the detector is asked; the passes of the reduction, which give each copy
/// of the square of a trace names of its own; and the two entries, which only count.
#[test]
fn the_other_places_see_their_case_on_their_own_function() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let loop_momentum = |slot: Atom| function!(vakint::symbols::S.k, 1, slot);
    let pair = |n: i64| loop_momentum(bar(&label(n))) * q(1, bar(&label(n)));
    let embed =
        |value: &Atom| lorentz.before_canonicalize(value.clone(), &mut SpectatorAliases::default());
    let place = |name: &str| {
        index_watch::seen()
            .and_then(|seen| seen.places.get(name).cloned())
            .unwrap_or_default()
    };
    // how often the detector is asked and finds the case: the algebra refuses both planted values before it is asked
    let more = |n: i64| q(2, bar(&label(n))) * q(3, bar(&label(n)));
    for (value, asked, found) in [
        ((pair(1) + x()).pow(2), 0, 0),
        (pair(1) * more(1), 0, 0),
        (pair(1) * more(2), 1, 0),
        ((pair(1) + x()) * (pair(2) + x()), 1, 0),
        (loop_momentum(bar(&label(1))).pow(2), 1, 0),
    ] {
        let watch = Watch::start("G");
        let embedded = embed(&value);
        let seen = place("embed_loop_momenta");
        println!("embed | {value} | {embedded:?} | {seen:?}");
        assert_eq!((seen.asked, seen.found), (asked, found), "{value}");
        if asked == 0 {
            let error = format!("{:#}", embedded.expect_err("one name in two sums"));
            assert!(
                error.contains("index name (embed_loop_momenta)")
                    || error.contains("on more than two compatible"),
                "{error}"
            );
            drop(watch);
        } else {
            embedded?;
            watch.finish()?;
        }
    }

    let letter = |slot: Atom| function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, slot);
    let word = |a: i64, b: i64| {
        let letters = vec![letter(full(&label(a))), letter(full(&label(b)))];
        trace!(Bispinor {}.new_rep(4).to_symbolic([]); letters)
    };
    let metric = |a: i64, b: i64| metric_with(&label(a), &label(b));
    // the algebra after the integration writes `d` as `4 - 2 eps`
    let half = -Atom::var(lorentz.hatted_dimension().ok_or_else(|| eyre!("dh"))?) / 2;
    let in_dh = |value: Atom| value.replace(GS.dim_epsilon).with(half.clone()).expand();
    let mut values = Vec::new();
    for (value, words) in [
        (word(1, 2) * word(3, 4) * metric(1, 3) * metric(2, 4), 0),
        (word(1, 2).pow(2), 1),
    ] {
        let watch = Watch::start("G");
        let reduced = lorentz.after_integration(value.clone());
        let [entry, last, passes] =
            ["algebra_entry", "plan_reduction", "plan_reduction_pass"].map(place);
        println!("reduction | {value} | {reduced:?} | {entry:?} | {last:?} | {passes:?}");
        assert_eq!(entry.powers_of_words, words, "{value}");
        // the product is reduced in one pass
        assert!(words > 0 || (passes.asked, last.asked) == (1, 1), "{value}");
        watch.finish()?;
        let watch = Watch::start("G");
        let unfolded = Integrated::materialize_tensor_view(value.as_view());
        let entry = place("materialize_entry");
        println!("unfolding | {value} | {unfolded:?} | {entry:?}");
        assert_eq!((entry.asked, entry.powers_of_words), (1, words), "{value}");
        watch.finish()?;
        values.push([number(&reduced?)?, number(&unfolded?)?].map(in_dh));
    }
    assert!(!values[0][0].is_zero());
    assert_eq!(values[0][0], values[0][1]);
    assert_eq!(values[0], values[1]);
    Ok(())
}

/// The three stores and the renaming that had none: a stored projection that came to hold a Spenso dummy; a stored value
/// of a prefactor and of its fallback with a label that is put back; a summed index with a label in two spaces, whose
/// new name stands in the term already. Each on the function that reads the store or gives the name.
#[test]
fn a_changed_store_and_a_name_for_two_spaces_are_refused() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let hat = lorentz
        .hatted_dimension()
        .ok_or_else(|| eyre!("no hatted space"))?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let (a, b) = (label(1), label(2));

    let d = AbstractIndex::new_dummy_at(4_712).to_atom();
    let constant = q(71_003, full(&x())) * q(71_004, full(&label(5)));
    let watch = Watch::start("G");
    lorentz.projected_constant(&constant)?;
    lorentz.projected_constant(&constant)?;
    watch.finish()?;
    assert!(change_stored_projections(&|value| value * q(9, bar(&d))) > 0);
    let watch = Watch::start("G");
    let (guard, _, _, found, _) = refused(lorentz.projected_constant(&constant));
    assert_eq!((guard, found), ("stored_dummy", d.to_canonical_string()));
    drop(watch);

    let word = q(81_001, bar(&a)) * q(81_002, bar(&b));
    let term = std::sync::Arc::new(vec![RTerm {
        coefficient: Atom::num(1),
        factors: Vec::new(),
        written_coefficient: Atom::num(1),
        written: word.clone(),
        slots_ok: true,
    }]);
    let table = TableTerm {
        exponents: Vec::new(),
        args: Vec::new(),
        metrics: Vec::new(),
        coefficient: Atom::num(1),
        clean: true,
        rest: Atom::num(1),
        pairing: 0,
        objects: Atom::num(1),
    };
    let prefactor = || open_slots::prefactor_results(&lorentz, &word, 0).map(|terms| terms.len());
    let fallback =
        || open_slots::reduced_fallback(&lorentz, &term, 0, &table).map(|terms| terms.len());
    let watch = Watch::start("G");
    assert_eq!((prefactor()?, fallback()?), (1, 1));
    // the second time both values are the stored ones
    assert_eq!(
        (
            open_slots::change_stored(&Atom::clone)[0] > 0,
            prefactor()?,
            fallback()?
        ),
        (true, 1, 1)
    );
    let put_back = counts().put_back;
    println!("stores | {put_back:?}");
    for store in [Store::Prefactor, Store::Fallback] {
        assert_eq!(
            put_back[&store],
            PutBack { asked: 2, slots: 4 },
            "{store:?}"
        );
    }
    watch.finish()?;
    let sizes = open_slots::change_stored(&|value| value * q(9, bar(&b)));
    assert!(sizes.iter().all(|size| *size > 0), "{sizes:?}");
    type Reader<'a> = &'a dyn Fn() -> Result<usize>;
    let readers: [Reader<'_>; 2] = [&prefactor, &fallback];
    for read in readers {
        let watch = Watch::start("G");
        let (guard, _, _, found, _) = refused(read());
        assert_eq!(
            (guard, found),
            ("label_put_in_twice", b.to_canonical_string())
        );
        drop(watch);
    }

    // `a` summed in four dimensions, and in `d`: two indices; Spenso would take them for one
    let two_spaces = q(1, bar(&a)) * q(2, bar(&a)) * q(3, full(&a)) * q(4, full(&a));
    let watch = Watch::start("G");
    let ready = open_contractions::readable(two_spaces.clone(), hat).map_err(|why| eyre!(why))?;
    assert_ne!(ready, two_spaces);
    let given = &counts().given[&Site::TwoSpaces];
    println!("two spaces | {ready} | {given:?}");
    assert_eq!((given.asked, given.names), (1, 2));
    watch.finish()?;
    let start = match fresh_names(Site::Release, 1, [x().as_view()])?[0].as_view() {
        AtomView::Fun(f) => i64::try_from(f.get(0)).map_err(|_| eyre!("N"))?,
        _ => return Err(eyre!("dummy(N)")),
    };
    let taken = (0..2_000).map(|n| dummy(start + n));
    let taken = taken
        .fold(
            symbolica::atom::FunctionBuilder::new(symbol!("index_guards_tests::taken")),
            |f, name| f.add_arg(name),
        )
        .finish();
    let watch = Watch::start("G");
    let result = open_contractions::readable(two_spaces * taken, hat);
    println!("two spaces | {:?}", result.as_ref().map(|_| ()));
    assert!(result.is_err());
    assert_eq!(refused(watch.finish()).0, "name_given_twice");
    Ok(())
}

/// Two loops of four propagators joined by two lines, with more slots than the threshold: a pairing of the integrated
/// momenta is contracted into the two traces first (`contract_slots_partially`), which makes them one word squared. The
/// counter at `Residual` must see that power (`words`), and the
/// counter on the first line of the algebra must see it behind every entrance that hands its value on as it is. The one
/// entrance that writes its value in canonical form first takes the copies apart: no power gets to the algebra there.
#[test]
fn a_word_squared_by_the_partial_contraction_is_counted() -> Result<()> {
    two_loops_at_residual(true)
}

/// The same two loops without the plant: written as separate matrices, each loop with spinor names of its own, as
/// a graph has them. The same contraction gives them the same Lorentz names; the counters must see two equal loops
/// and no word, at `Residual` and behind every entrance.
#[test]
fn the_same_two_loops_as_separate_matrices_are_no_word() -> Result<()> {
    two_loops_at_residual(false)
}

fn two_loops_at_residual(collected: bool) -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let hat = lorentz
        .hatted_dimension()
        .ok_or_else(|| eyre!("no hatted space"))?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let slot = |n: i64| function!(GS.uvaind, prefactor::SLOT_CHART, n);
    let letter = |slot: Atom| function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, slot);
    // `n`: the loop, for the spinor names of the separate matrices
    let word = |n: i64, slots: [Atom; 4]| {
        if collected {
            return trace!(Bispinor {}.new_rep(4).to_symbolic([]); slots.map(letter).to_vec());
        }
        let spin = |k: i64| Bispinor {}.to_symbolic([Atom::num(4), label(100 * n + k % 4)]);
        (0..4)
            .zip(slots)
            .map(|(k, slot)| function!(AGS.gamma, spin(k), spin(k + 1), slot))
            .fold(Atom::num(1), |all, one| all * one)
    };
    let place = |name: &str| {
        index_watch::seen()
            .and_then(|seen| seen.places.get(name).cloned())
            .unwrap_or_default()
    };
    // the slot of an integrated momentum in the word: full itself, or barred behind an embedding
    let embedded = |n: i64| function!(BMHV.bar, full(&slot(n)), bar(&label(50 + n)));
    for (name, value) in [
        (
            "full letters",
            word(
                1,
                [
                    full(&label(1)),
                    full(&slot(0)),
                    full(&label(2)),
                    full(&slot(1)),
                ],
            ) * word(
                2,
                [
                    full(&label(1)),
                    full(&slot(2)),
                    full(&label(2)),
                    full(&slot(3)),
                ],
            ),
        ),
        (
            "barred letters behind embeddings",
            word(
                1,
                [
                    bar(&label(1)),
                    bar(&label(50)),
                    bar(&label(2)),
                    bar(&label(51)),
                ],
            ) * word(
                2,
                [
                    bar(&label(1)),
                    bar(&label(52)),
                    bar(&label(2)),
                    bar(&label(53)),
                ],
            ) * (0..4)
                .map(embedded)
                .fold(Atom::num(1), |all, one| all * one),
        ),
    ] {
        let parsed = open_slots::parse_monomial(&value, hat);
        let contracted = open_slots::contract_slots_partially(&parsed, &[(0, 2), (1, 3)], hat);
        let PartialContraction::Residual { lorentz_struct, .. } = contracted else {
            panic!("{name}: the traces are left for the algebra");
        };
        let power = matches!(lorentz_struct.as_view(), AtomView::Pow(_));
        println!("contraction | {name} | a power {power} | {lorentz_struct}");
        assert_eq!(power, collected, "{name}: {lorentz_struct}");
        index_watch::word_powers::words("Residual", lorentz_struct.as_view());
        let shown = |value: Result<Atom>| match value {
            Ok(value) => value.to_string(),
            Err(why) => format!("refused: {why:#}").chars().take(300).collect(),
        };
        // `reduce_prefactor` and `after_integration` share a memo, so each has a value of its own
        let integrated = if name == "full letters" {
            "reduce_prefactor"
        } else {
            "after_integration"
        };
        for (entrance, power_expected) in [
            ("open_slot_algebra", true),
            (integrated, true),
            ("reduce_lorentz_monomial_cached", false),
        ] {
            let watch = Watch::start("G");
            let reduced = match entrance {
                "open_slot_algebra" => shown(lorentz.open_slot_algebra(&lorentz_struct)),
                "reduce_prefactor" => shown(lorentz.reduce_prefactor(&lorentz_struct)),
                "after_integration" => shown(lorentz.after_integration(lorentz_struct.clone())),
                _ => format!(
                    "{:?}",
                    lorentz.reduce_lorentz_monomial_cached(&lorentz_struct)
                ),
            };
            let entry = place("algebra_entry");
            let refused = pending();
            println!("algebra | {name} | {entrance} | {reduced} | {entry:?} | {refused:?}");
            assert!(entry.asked > 0, "{name}, {entrance}");
            assert_eq!(
                entry.powers_of_words > 0,
                power_expected && collected,
                "{name}, {entrance}"
            );
            drop(watch);
        }
    }
    Ok(())
}

/// The counter of sums at the start of the algebra, and the counter of what the canonical form answers. Planted: two
/// different sums with one name inside, a power of such a sum, a sum of vectors as a letter and in an epsilon. The
/// entrance `open_slot_algebra` hands them on as they are; `reduce_prefactor` multiplies a product of sums out before,
/// and leaves a power as written. Beside them the same sums with a name each, and a plain product.
#[test]
fn sums_at_the_start_of_the_algebra_are_counted() -> Result<()> {
    use index_watch::word_powers::{TWO_SUMS, count_here, counted};
    count_here();
    test_initialise()?;
    let lorentz = direct()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let compact = |n: i64| q(n, Minkowski {}.new_rep(4).to_symbolic([]));
    let pair = |n: i64, a: i64, b: i64| q(a, bar(&label(n))) * q(b, bar(&label(n)));
    let levi = |n: i64| {
        q(1, bar(&label(n))) * epsilon([bar(&label(n)), compact(2), compact(3), compact(4)])
    };
    let letter = |slot: Atom| function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, slot);
    let word = |letters: Vec<Atom>| trace!(Bispinor {}.new_rep(4).to_symbolic([]); letters);
    let one = Atom::num(1);
    let two = Atom::num(2);
    let inside = "a sum with a tensor inside a product";
    let shared = "an index more than twice, multiplied out";
    // name, value, texts with such a sum, with two of them in a product, with an index more than twice; as
    // `open_slot_algebra` hands them on
    let cases = [
        (
            "two different sums, one name",
            (levi(1) + &one) * (levi(1) + &two),
            [true, true, true],
        ),
        (
            "two different sums, a name each",
            (levi(1) + &one) * (levi(2) + &two),
            [true, true, false],
        ),
        (
            "a power of a sum",
            (pair(1, 1, 2) + &one).pow(2),
            [true, false, true],
        ),
        (
            "a sum of vectors as a letter",
            word(vec![letter(compact(1) + compact(2)), letter(compact(3))]),
            [true, false, false],
        ),
        (
            "a sum of vectors in an epsilon",
            epsilon([compact(1) + compact(2), compact(3), compact(4), compact(5)]),
            [true, false, false],
        ),
        ("a product", pair(1, 1, 2) * pair(2, 3, 4), [false; 3]),
    ];
    let start = |kind: &str| {
        counted("sums at the start of the algebra")
            .get(kind)
            .copied()
            .unwrap_or_default()
    };
    let kinds = ["texts", inside, TWO_SUMS, shared];
    let run = |name: &str, entrance: &str, value: &Atom| {
        let before = kinds.map(start);
        let watch = Watch::start("G");
        let reduced = match entrance {
            "open_slot_algebra" => lorentz.open_slot_algebra(value),
            _ => lorentz.reduce_prefactor(value),
        };
        let refused = pending();
        // the end of the watch writes the counts and empties them
        let now = kinds.map(start);
        drop(watch);
        let new = [0, 1, 2, 3].map(|k| now[k] - before[k]);
        let reduced = reduced.map_or_else(|why| format!("refused: {why:#}"), |v| v.to_string());
        println!(
            "START | {name} | {entrance} | texts, with a sum, with two sums in a product, with an index more than twice {new:?} | {refused:?} | {reduced}"
        );
        assert!(new[0] > 0, "{name}: no text was counted");
        [1, 2, 3].map(|k| new[k] > 0)
    };
    for (name, value, wanted) in &cases {
        assert_eq!(run(name, "open_slot_algebra", value), *wanted, "{name}");
    }
    // the product of two sums through an entrance that multiplies it out first: no sum gets to the algebra. A power of
    // a sum stays a power there (`tensor_monomials`), so it does
    for (name, value, _) in &cases[..2] {
        assert_eq!(run(name, "reduce_prefactor", value), [false; 3], "{name}");
    }
    let (name, value, wanted) = &cases[2];
    assert_eq!(run(name, "reduce_prefactor", value), *wanted, "{name}");

    let place = "reduce_lorentz_monomial_cached, the canonical form";
    let inner = word([1, 2, 3, 1, 2, 4].map(|n| letter(bar(&label(n)))).to_vec());
    let plain = word([1, 2].map(|n| letter(bar(&label(n)))).to_vec());
    for (name, value, answer) in [
        (
            "a word squared, names inside",
            inner.pow(2),
            "contracted more than once",
        ),
        (
            "two different sums, one name",
            (levi(1) + &one) * (levi(1) + &two),
            "contracted more than once",
        ),
        ("a word squared, no name inside", plain.pow(2), "a key"),
    ] {
        let before = counted(place);
        let reduced = lorentz.reduce_lorentz_monomial_cached(&value);
        let now = counted(place);
        let new: Vec<&String> = now
            .iter()
            .filter(|(kind, times)| before.get(*kind) != Some(*times))
            .map(|(kind, _)| kind)
            .collect();
        println!(
            "CANONICAL | {name} | {new:?} | {:?}",
            reduced.map(|_| ()).map_err(|e| e.to_string())
        );
        assert_eq!(new.len(), 1, "{name}");
        assert!(new[0].contains(answer), "{name}: {new:?}");
    }
    Ok(())
}

/// The counts of [`index_watch::word_powers`] that went up while `work` ran: place, kind, by how much. Kinds with their
/// callers are left out.
fn new_counts<T>(work: impl FnOnce() -> T) -> (T, BTreeMap<(&'static str, String), u64>) {
    use index_watch::word_powers::counted;
    const PLACES: [&str; 11] = [
        "sums at the start of the algebra",
        "sums at the end of plan_reduction",
        "sums at the start of physical_projection",
        "tensor_rule_pass",
        "rewrite_expression",
        "integrated::simplify, the first call",
        "integrated::simplify, the second call",
        "reduce_prefactor, its list",
        "labels put back, the monomial",
        "labels put back, the prefactor",
        "labels put back, the fallback",
    ];
    let before = PLACES.map(counted);
    let result = work();
    let mut new = BTreeMap::new();
    for (place, before) in PLACES.into_iter().zip(before) {
        for (kind, times) in counted(place) {
            let more = times - before.get(&kind).copied().unwrap_or(0);
            if more > 0 && !kind.contains(" | ") {
                new.insert((place, kind), more);
            }
        }
    }
    (result, new)
}

/// What no graph has shown so far, planted: sums with a tensor under a power, in an argument of a function under a power,
/// and two in a product, with compact vectors and with names inside. Each goes through every entrance of the algebra, with
/// momenta of its own, as some entrances share a memo. The start of the algebra must see it, or the entrance multiplies
/// it out before, which the line shows; and the two places that enter the base of a power once must see one that they
/// change.
#[test]
fn planted_sums_are_seen_behind_every_entrance() -> Result<()> {
    index_watch::word_powers::count_here();
    test_initialise()?;
    let lorentz = direct()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let compact = |n: i64| q(n, Minkowski {}.new_rep(4).to_symbolic([]));
    let dot = |a: i64, b: i64| function!(SPENSO_TAG.dot, compact(a), compact(b));
    let letter = |slot: Atom| function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, slot);
    let word = |letters: Vec<Atom>| trace!(Bispinor {}.new_rep(4).to_symbolic([]); letters);
    let one = Atom::num(1);
    // a momentum in `d` dimensions: an epsilon wants one dimension in all its arguments
    let whole = |n: i64| q(n, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
    let minus = || function!(AGS.projm, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    let barred =
        |names: &[i64]| -> Vec<Atom> { names.iter().map(|n| letter(bar(&label(*n)))).collect() };
    let line = |names: &[i64]| {
        let end = |n: i64| Bispinor {}.new_rep(4).to_symbolic([label(n)]);
        chain!(end(21), end(22); barred(names))
    };
    type Plant<'a> = (&'static str, Box<dyn Fn(i64) -> Atom + 'a>);
    // `m` is the first of the momenta of a plant; the names are the same in all
    let plants: [Plant<'_>; 12] = [
        (
            "scalar products, a power",
            Box::new(|m| (dot(m, m + 1) + dot(m + 2, m + 3)).pow(2) * q(m + 4, bar(&label(9)))),
        ),
        (
            "vectors in an epsilon, a power",
            Box::new(|m| {
                let sum = compact(m) + compact(m + 1);
                epsilon([sum, compact(m + 2), compact(m + 3), compact(m + 4)]).pow(2)
            }),
        ),
        (
            "two sums, one name",
            Box::new(|m| {
                let sum = |k: i64| {
                    let last = [compact(m + 1), compact(m + 2), compact(m + 3)];
                    let [a, b, c] = last;
                    q(m, bar(&label(1))) * epsilon([bar(&label(1)), a, b, c]) + Atom::num(k)
                };
                sum(1) * sum(2)
            }),
        ),
        (
            "a barred name inside, a power",
            Box::new(|m| (q(m, bar(&label(1))) * q(m + 1, bar(&label(1))) + &one).pow(2)),
        ),
        (
            "a full name inside, in an epsilon, a power",
            Box::new(|m| {
                let tensor = epsilon([full(&label(1)), full(&label(2)), whole(m), whole(m + 1)]);
                let vectors = q(m + 2, full(&label(1))) * q(m + 3, full(&label(2)));
                (tensor * vectors + dot(m, m + 1)).pow(2)
            }),
        ),
        (
            "a trace with a barred name inside, a power",
            Box::new(|m| {
                let trace = word(vec![letter(bar(&label(1))), letter(compact(m))]);
                (trace * q(m + 1, bar(&label(1))) + dot(m, m + 2)).pow(2)
            }),
        ),
        (
            "a trace with full letters inside, a power",
            Box::new(|m| {
                let letters = [full(&label(1)), compact(m), full(&label(1)), compact(m + 1)];
                (word(letters.map(letter).to_vec()) + dot(m, m + 1)).pow(2)
            }),
        ),
        (
            "a word squared, its letters open in the copies",
            Box::new(|m| word(barred(&[1, 2, 3, 4])).pow(2) * dot(m, m + 1)),
        ),
        (
            "a word with full letters squared, open in the copies",
            Box::new(|m| {
                let letters = [1, 2].map(|n| letter(full(&label(n))));
                word(letters.to_vec()).pow(2) * dot(m, m + 1)
            }),
        ),
        // two letters between a pair leave `4 g(12, 1) tr(2 3 12 4)`, with 12 summed inside
        (
            "a barred word that keeps a name, a power",
            Box::new(|m| word(barred(&[11, 12, 1, 11, 2, 3, 12, 4])).pow(2) * dot(m, m + 1)),
        ),
        (
            "a chiral trace beside an open line",
            Box::new(|m| {
                let mut letters = vec![minus(), letter(compact(m))];
                letters.extend(barred(&[1, 2, 3]));
                word(letters) * line(&[2, 1, 3])
            }),
        ),
        (
            "a chiral trace beside a sum of open lines",
            Box::new(|m| {
                let mut letters = vec![minus(), letter(compact(m)), letter(compact(m + 1))];
                letters.extend(barred(&[1, 2, 3, 4]));
                let vectors = q(m + 2, bar(&label(1))) * q(m + 3, bar(&label(2)));
                word(letters) * (line(&[2, 1, 4, 3]) + vectors * line(&[3, 4]))
            }),
        ),
    ];
    type Entrance<'a> = (&'static str, Box<dyn Fn(&Atom) -> Result<String> + 'a>);
    let entrances: [Entrance<'_>; 10] = [
        (
            "open_slot_algebra",
            Box::new(|v| Ok(lorentz.open_slot_algebra(v)?.to_string())),
        ),
        (
            "reduce_prefactor",
            Box::new(|v| Ok(lorentz.reduce_prefactor(v)?.to_string())),
        ),
        (
            "reduce_prefactor_independent",
            Box::new(|v| Ok(lorentz.reduce_prefactor_independent(v)?.to_string())),
        ),
        (
            "reduce_prefactor_unregulated",
            Box::new(|v| Ok(format!("{:?}", lorentz.reduce_prefactor_unregulated(v)?))),
        ),
        (
            "reduce_lorentz_monomial_cached",
            Box::new(|v| Ok(format!("{:?}", lorentz.reduce_lorentz_monomial_cached(v)?))),
        ),
        (
            "after_integration",
            Box::new(|v| Ok(lorentz.after_integration(v.clone())?.to_string())),
        ),
        (
            "canonical_keys",
            Box::new(|v| {
                let keys = BTreeMap::from([((0, 0), v.clone())]);
                Ok(format!("{:?}", lorentz.canonical_keys(&keys)?))
            }),
        ),
        (
            "projected_constant",
            Box::new(|v| Ok(lorentz.projected_constant(v)?.to_string())),
        ),
        (
            "settled",
            Box::new(|v| Ok(lorentz.settled(v.clone())?.to_string())),
        ),
        (
            "prefactor_results",
            Box::new(|v| {
                Ok(format!(
                    "{:?}",
                    open_slots::prefactor_results(&lorentz, v, 0)?.len()
                ))
            }),
        ),
    ];
    let mut seen = BTreeMap::new();
    for (e, (entrance, run)) in entrances.iter().enumerate() {
        for (k, (name, plant)) in plants.iter().enumerate() {
            let value = plant(1_000 * (e as i64 + 1) + 10 * k as i64);
            let watch = Watch::start("G");
            let (result, new) = new_counts(|| run(&value));
            let refused = pending().map_or_else(|why| format!("{why:#}"), |()| "none".to_owned());
            drop(watch);
            let result = result.unwrap_or_else(|why| format!("error: {why:#}"));
            let cut = |text: String| {
                text.replace('\n', " ")
                    .chars()
                    .take(300)
                    .collect::<String>()
            };
            println!(
                "PLANT | {name} | {entrance} | detectors: {} | {}",
                cut(refused),
                cut(result)
            );
            for ((place, kind), times) in &new {
                println!("COUNT | {name} | {entrance} | {place} | {kind} | {times}");
            }
            seen.insert((*entrance, *name), new);
        }
    }
    let at = |entrance: &str, name: &str, place: &str, words: &[&str]| {
        let new = &seen[&(entrance, name)];
        new.keys()
            .any(|(at, kind)| *at == place && words.iter().all(|word| kind.contains(word)))
    };
    let start = "sums at the start of the algebra";
    for (name, words) in [
        (
            "scalar products, a power",
            ["the base of a power", "with vectors only"],
        ),
        (
            "vectors in an epsilon, a power",
            ["an argument of", "with vectors only"],
        ),
        (
            "two sums, one name",
            [index_watch::word_powers::TWO_SUMS, ""],
        ),
        (
            "a barred name inside, a power",
            ["the base of a power", "with an index"],
        ),
    ] {
        assert!(at("open_slot_algebra", name, start, &words), "{name}");
    }
    for name in ["two sums, one name", "a barred name inside, a power"] {
        let words = ["an index more than twice, multiplied out"];
        assert!(at("open_slot_algebra", name, start, &words), "{name}");
    }
    // a base that a rule changes is entered once for each copy, in the rules and in the planner: no index stands more
    // than twice behind any rule
    let apart = "each copy by itself";
    let drawn = "a name drawn yes, an index more than twice behind it no";
    let kept = "a name drawn no, an index more than twice behind it no";
    let mut behind = seen.values().flat_map(BTreeMap::keys);
    assert!(!behind.any(|(_, kind)| kind.contains("behind it yes")));
    for (name, place, words) in [
        (
            "a full name inside, in an epsilon, a power",
            "tensor_rule_pass",
            ["a power of a sum", apart, drawn],
        ),
        (
            "a word with full letters squared, open in the copies",
            "tensor_rule_pass",
            ["a power of a trace", apart, drawn],
        ),
        (
            "a barred word that keeps a name, a power",
            "rewrite_expression",
            ["a power of a trace", apart, kept],
        ),
    ] {
        assert!(at("open_slot_algebra", name, place, &words), "{name}");
    }
    // what the planner leaves, and what the projection gets
    for (entrance, place) in [
        ("open_slot_algebra", "sums at the end of plan_reduction"),
        (
            "projected_constant",
            "sums at the start of physical_projection",
        ),
    ] {
        let words = ["an argument of", "with vectors only"];
        assert!(
            at(entrance, "vectors in an epsilon, a power", place, &words),
            "{place}"
        );
    }
    let words = ["the base of a power", "with vectors only"];
    assert!(at(
        "open_slot_algebra",
        "scalar products, a power",
        "sums at the end of plan_reduction",
        &words
    ));
    Ok(())
}

/// The labels put back behind the algebra: a name that Spenso will draw next stands in the input already. The algebra
/// does not see it (every label is renamed before), draws the same name for the epsilon, and the old one is put back
/// beside it, on the engine's own path, no stored value changed. In the same space the guard refuses it at each of the
/// two calls; in another space (the name in `d`, the drawn one in four dimensions) it is not refused, and the counter
/// sees it.
#[test]
fn a_name_of_spenso_that_meets_the_next_one_is_refused() -> Result<()> {
    index_watch::word_powers::count_here();
    test_initialise()?;
    let lorentz = direct()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let whole = |n: i64| q(n, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
    let table = TableTerm {
        exponents: Vec::new(),
        args: Vec::new(),
        metrics: Vec::new(),
        coefficient: Atom::num(1),
        clean: true,
        rest: Atom::num(1),
        pairing: 0,
        objects: Atom::num(1),
    };
    let (beside, refusal) = ("one name put back AND standing", "REFUSED");
    let mut seen = BTreeMap::new();
    let mut m = 0;
    for ahead in 0..24 {
        for entrance in ["monomial", "prefactor", "fallback"] {
            for space in ["the same space", "another space"] {
                let next = spenso::structure::abstract_index::dummy_counter() + ahead;
                let name = AbstractIndex::new_dummy_at(next).to_atom();
                m += 10;
                let tensor = epsilon([full(&label(1)), whole(m), whole(m + 1), whole(m + 2)]);
                let slot = if space == "the same space" {
                    bar(&name)
                } else {
                    full(&name)
                };
                let value = tensor * q(m + 3, slot);
                let watch = Watch::start("G");
                let (result, new) = new_counts(|| -> Result<String> {
                    if entrance == "monomial" {
                        let reduced = lorentz.reduce_lorentz_monomial_cached(&value)?;
                        return Ok(format!("{reduced:?}"));
                    }
                    if entrance == "prefactor" {
                        let terms = open_slots::prefactor_results(&lorentz, &value, 0)?;
                        return Ok(terms.len().to_string());
                    }
                    let term = std::sync::Arc::new(vec![RTerm {
                        coefficient: Atom::num(1),
                        factors: Vec::new(),
                        written_coefficient: Atom::num(1),
                        written: value.clone(),
                        slots_ok: true,
                    }]);
                    let terms = open_slots::reduced_fallback(&lorentz, &term, 0, &table)?;
                    Ok(terms.len().to_string())
                });
                drop(watch);
                let text = match &result {
                    Ok(text) => text.clone(),
                    Err(why) => format!("error: {why:#}"),
                };
                println!(
                    "AHEAD | {entrance} | {space} | {ahead} | {new:?} | {}",
                    text.chars().take(200).collect::<String>()
                );
                for ((place, kind), _) in new {
                    if place.starts_with("labels put back") {
                        *seen.entry((entrance, space, kind)).or_insert(0) += 1;
                    }
                }
                if result.is_err() {
                    assert_eq!(refused(result).0, "label_put_in_twice");
                    *seen
                        .entry((entrance, space, "an error".to_owned()))
                        .or_insert(0) += 1;
                }
            }
        }
    }
    for (kind, times) in &seen {
        println!("AHEAD | all | {kind:?} | {times}");
    }
    for entrance in ["prefactor", "fallback"] {
        for (space, kind) in [
            ("the same space", refusal),
            ("the same space", beside),
            ("another space", beside),
        ] {
            let key = (entrance, space, kind.to_owned());
            assert!(seen.contains_key(&key), "{key:?}");
        }
    }
    Ok(())
}

/// One name summed in four dimensions and in `d` in the same term: no index stands more than twice, so no detector and
/// no counter of an index sees it. The counter of the names does, in front of the algebra; the rules for the product of
/// two sums no longer meet it, for each sum has names of its own there. The value is that of the same text with two
/// names, or the projection refuses.
#[test]
fn one_name_in_two_dimensions_is_seen() -> Result<()> {
    index_watch::word_powers::count_here();
    test_initialise()?;
    let lorentz = direct()?;
    let label = |n: i64| function!(GS.hedgeaind, n, 1);
    let whole = |n: i64| q(n, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
    let compact = |n: i64| q(n, Minkowski {}.new_rep(4).to_symbolic([]));
    let barred = |m: i64| q(m, bar(&label(1))) * q(m + 1, bar(&label(1)));
    let sum = |m: i64| {
        let [a, b, c] = [compact(m + 1), compact(m + 2), compact(m + 3)];
        q(m, bar(&label(1))) * epsilon([bar(&label(1)), a, b, c]) + Atom::num(1)
    };
    let pair = |m: i64, name: i64| q(m + 4, full(&label(name))) * q(m + 5, full(&label(name)));
    let tensor = |m: i64, name: i64| {
        let [a, b, c] = [whole(m + 5), whole(m + 6), whole(m + 7)];
        q(m + 4, full(&label(name))) * epsilon([full(&label(name)), a, b, c])
    };
    type Plant<'a> = (&'static str, Box<dyn Fn(i64, i64) -> Atom + 'a>);
    // the second number is the name in `d`: 1 the one in four dimensions, 2 another
    let plants: [Plant<'_>; 5] = [
        (
            "a product",
            Box::new(|m, name| barred(m) * pair(m, name) * q(m + 8, bar(&label(9)))),
        ),
        (
            "a product with an epsilon",
            Box::new(|m, name| barred(m) * tensor(m, name)),
        ),
        (
            "a sum beside a pair",
            Box::new(|m, name| sum(m) * pair(m, name)),
        ),
        (
            "two sums",
            Box::new(|m, name| sum(m) * (pair(m, name) + Atom::num(2))),
        ),
        (
            "two sums with an epsilon each",
            Box::new(|m, name| sum(m) * (tensor(m, name) + Atom::num(2))),
        ),
    ];
    let start = "sums at the start of the algebra";
    let two = index_watch::word_powers::TWO_DIMENSIONS;
    for (k, (name, plant)) in plants.iter().enumerate() {
        for entrance in [
            "open_slot_algebra",
            "after_integration",
            "projected_constant",
        ] {
            let run = |of: i64| {
                let value = plant(5_000 + 100 * k as i64, of);
                let watch = Watch::start("G");
                let (result, new) = new_counts(|| -> Result<Atom> {
                    Ok(match entrance {
                        "open_slot_algebra" => lorentz.open_slot_algebra(&value)?,
                        "after_integration" => lorentz.after_integration(value.clone())?,
                        _ => lorentz.projected_constant(&value)?,
                    })
                });
                drop(watch);
                (result, new)
            };
            let ((shared, new), (apart, other)) = (run(1), run(2));
            let equal = match (&shared, &apart) {
                (Ok(shared), Ok(apart)) => number(shared)? == number(apart)?,
                // the projection refuses a pair left in `d`, whatever its name
                (Err(_), _) => entrance == "projected_constant",
                _ => false,
            };
            let text = |value: &Result<Atom>| match value {
                Ok(value) => value.to_string().replace('\n', " "),
                Err(why) => format!("error: {why:#}").replace('\n', " "),
            };
            let cut = |text: String| text.chars().take(300).collect::<String>();
            println!(
                "TWO | {name} | {entrance} | equal {equal} | {} | {}",
                cut(text(&shared)),
                cut(text(&apart))
            );
            for ((place, kind), times) in &new {
                println!("TWO COUNT | {name} | {entrance} | {place} | {kind} | {times}");
            }
            let seen = |counts: &BTreeMap<_, _>, at: &str| {
                counts
                    .keys()
                    .any(|(place, kind): &(&str, String)| *place == at && kind.contains(two))
            };
            assert!(!other.keys().any(|(_, kind)| kind.contains(two)), "{name}");
            assert!(equal, "{name} {entrance}");
            if entrance == "open_slot_algebra" {
                assert!(seen(&new, start), "{name}");
                assert!(!seen(&new, "tensor_rule_pass"), "{name}");
            }
        }
    }
    Ok(())
}
