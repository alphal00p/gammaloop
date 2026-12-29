//! The square of an expression with summed indices, `X(a)^2`, against the same product with a name for every sum,
//! `X(a) X(b) g(a, b)`, at every place that rewrites an expression below a power: both must give one value, exactly, or
//! the square must be refused. Each test prints one line per case. The places: V1, the tensor rules of the algebra; V2,
//! the names that the parser gives; V3, compact vectors written in components; V4, the Taylor step; V5, words written
//! with spinor labels; B3, the key writer.
//!
//! The products of two equal closed loops have one test for each line with three or four corners. Eleven of them take
//! longer than the 60 s that a test has by default, and an ordinary `cargo nextest run` leaves them out (`ignore`): the
//! nine tests `four_corners_*`, `three_corners_full_equal` and `three_corners_full_through_metrics`. This command runs
//! them. Their limit is in `.config/nextest.toml`; the times that they name are those of the profile `dev-optim`.
//!
//! ```text
//! cargo nextest run --cargo-profile dev-optim -p gammalooprs --lib --run-ignored only \
//!   -E 'test(/^uv::index_squares_tests::(three|four)_corners_/)'
//! ```
//!
//! In a square, each copy of the base needs names of its own for its sums. A test of a square accepts a refusal, and
//! without these names squares are refused and none becomes wrong: what the names do stands in the printed lines
//! (`--success-output final`) and not in a red test. The texts of graphs are tests of the value alone, see
//! `tests/resources/uv_bmhv/two_equal_loops/README.md`.

use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    panic::{AssertUnwindSafe, catch_unwind},
};

use eyre::{Result, eyre};
use idenso::{
    CookMode, CookSettings,
    color::CS,
    dirac::{AGS, BMHV, BmhvSpaces, GammaScheme, GammaSimplifySettings},
    epsilon::EPSILON_SYMBOL,
    representations::Bispinor,
    tensor::{AlgebraSettings, SymbolicTensor},
};
use spenso::{
    chain,
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::{
        abstract_index::{AIND_SYMBOLS, AbstractIndex},
        representation::{BaseRepName, Minkowski, RepName},
    },
    trace,
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, symbol,
};

use crate::{
    graph::parse::string_utils::FromStripedStr,
    initialisation::test_initialise,
    utils::GS,
    uv::{
        BmhvSchemeSettings,
        approx::{
            integrated::{Integrated, simplify},
            local_4d, open_slots, prefactor,
        },
        blocks,
        index_guards::{Names, Watch},
        lorentz::{LorentzCtx, LorentzError, compact_vectors_in_components},
        open_contractions_tests::{direct, direct_with, direct_with_colour},
    },
};

fn hat() -> Symbol {
    symbol!("UFO::dh")
}

fn label(n: i64) -> Atom {
    function!(GS.hedgeaind, n, 1)
}

fn slot(dimension: Atom, label: &Atom) -> Atom {
    Minkowski {}.to_symbolic([dimension, label.clone()])
}

/// A full, a barred and a hatted slot with the label number `n`.
fn f(n: i64) -> Atom {
    slot(Atom::var(GS.dim), &label(n))
}

fn b(n: i64) -> Atom {
    slot(Atom::num(4), &label(n))
}

fn h(n: i64) -> Atom {
    slot(Atom::var(hat()), &label(n))
}

fn compact(dimension: Atom) -> Atom {
    Minkowski {}.to_symbolic([dimension])
}

/// The momentum number `n` in `slot`; without an index in `d`, 4 and `dh` dimensions.
fn q(n: i64, slot: Atom) -> Atom {
    function!(GS.emr_mom, n, slot)
}

fn qf(n: i64) -> Atom {
    q(n, compact(Atom::var(GS.dim)))
}

fn qb(n: i64) -> Atom {
    q(n, compact(Atom::num(4)))
}

fn qh(n: i64) -> Atom {
    q(n, compact(Atom::var(hat())))
}

fn g(a: Atom, b: Atom) -> Atom {
    function!(ETS.metric, a, b)
}

fn epsilon(slots: [Atom; 4]) -> Atom {
    let [a, b, c, d] = slots;
    function!(*EPSILON_SYMBOL, a, b, c, d)
}

/// The letters of a trace or a chain.
fn letter(slot: Atom) -> Atom {
    function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, slot)
}

fn bare(head: Symbol) -> Atom {
    function!(head, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out)
}

fn tr(letters: Vec<Atom>) -> Atom {
    trace!(Bispinor {}.to_symbolic([Atom::num(4)]); letters)
}

fn spin(n: i64) -> Atom {
    Bispinor {}.to_symbolic([Atom::num(4), label(n)])
}

/// A gamma matrix, and a spinor matrix without an index, on the spinor slots `i`, `j`.
fn matrix(i: i64, j: i64, slot: Atom) -> Atom {
    function!(AGS.gamma, spin(i), spin(j), slot)
}

fn plain(head: Symbol, i: i64, j: i64) -> Atom {
    function!(head, spin(i), spin(j))
}

fn cooking() -> CookSettings {
    CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true)
}

/// The algebra after the vacuum integration (`BmhvKind::integrated_algebra`).
fn algebra() -> Result<AlgebraSettings> {
    let spaces = BmhvSpaces::new(GS.dim, hat()).map_err(|error| eyre!("{error}"))?;
    Ok(AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    })
}

/// `value` contracted to scalar products, `d` as `4 + dh`.
pub(super) fn number(value: &Atom) -> Result<Atom> {
    // the parts of an edge momentum as a key writes them, `qbar(n, mink(d, a)) = PiBar(mink(d, a), q(n, mink(4)))`
    let mut value = value
        .replace_map(|part, _, out| {
            if let AtomView::Fun(f) = part
                && let Ok(n) = i64::try_from(f.get(0))
            {
                if f.get_symbol() == blocks::qbar_symbol() {
                    **out = function!(BMHV.bar, f.get(1), qb(n));
                } else if f.get_symbol() == blocks::qhat_symbol() {
                    **out = function!(BMHV.hat, f.get(1), qh(n));
                }
            }
        })
        .expand();
    for _ in 0..3 {
        let tensor = SymbolicTensor::infer_indexed(cooking().try_cook(value.as_view())?)?
            .simplify_algebra(&algebra()?)?
            .to_dots()?;
        value = cooking().uncook(tensor.expression().as_view()).expand();
    }
    // a scalar product in `d` dimensions is the sum of the barred and the hatted one
    Ok(blocks::split_full(&value, GS.dim, hat())
        .replace(GS.dim)
        .with(Atom::num(4) + Atom::var(hat()))
        .expand())
}

/// The step behind the Taylor expansion (`local_4d::t`): the value is read as one product and contracted to scalar
/// products. That leaves `(p(a) + q(a))^2` with its index; the algebra after the integration contracts it.
fn dots(value: &Atom) -> Result<Atom> {
    let once = |value: &Atom| -> Result<Atom> {
        let cooked = cooking().try_cook(value.as_view())?;
        let tensor = SymbolicTensor::infer_indexed(cooked)?.to_dots()?;
        Ok(cooking().uncook(tensor.expression().as_view()))
    };
    let first = once(value)?;
    if first.contains_symbol(GS.hedgeaind) {
        return simplify(&first.expand(), &algebra()?);
    }
    Ok(first)
}

/// What a place made of the square.
#[derive(Debug, PartialEq, Eq)]
enum Outcome {
    Right,
    /// Another notation of the same value: equal in the four components of every vector ([`in_components`]).
    RightInComponents,
    /// Another writing of the same sums: equal once every pair of vectors on a summed index is a scalar product and the
    /// other summed indices have one set of names ([`one_form`]).
    RightInOneForm,
    /// The square and the reference are both zero: nothing was compared.
    BothZero,
    Wrong(String),
    Refused(String),
    /// The program stopped where it had to give a value or an error: no refusal.
    Stopped(String),
    /// The product with a name for every sum has no value to compare with.
    NoReference(String),
}

/// With this [`guarded`] marks the text of a panic.
const STOP: &str = "the program stops: ";

/// The words of a refusal: an error that a place returned, not a panic that [`guarded`] caught.
fn refusal(error: &eyre::Report) -> Option<String> {
    let text = format!("{error:#}");
    (!text.starts_with(STOP)).then_some(text)
}

fn no_value(error: eyre::Report) -> Outcome {
    match refusal(&error) {
        Some(text) => Outcome::Refused(short(text)),
        None => Outcome::Stopped(short(format!("{error:#}"))),
    }
}

fn guarded(run: impl FnOnce() -> Result<Atom>) -> Result<Atom> {
    let watched = || {
        // the detectors of `index_guards` look on, as in the evaluation of a graph
        let watch = Watch::start("a square");
        let value = run()?;
        watch.finish()?;
        Ok(value)
    };
    catch_unwind(AssertUnwindSafe(watched)).unwrap_or_else(|cause| {
        let text = cause
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| cause.downcast_ref::<&str>().map(|text| (*text).to_owned()));
        Err(eyre!(
            "{STOP}{}",
            text.unwrap_or_else(|| "a panic".to_owned())
        ))
    })
}

fn short(text: impl std::fmt::Display) -> String {
    text.to_string()
        .replace('\n', " ")
        .chars()
        .take(300)
        .collect()
}

/// `value`, scalar products and Levi-Civita tensors of vectors in four dimensions, in the four components of each
/// vector: two notations that differ by an identity of four dimensions (Schouten) are one polynomial there. The metric
/// is the unit matrix, for which `eps eps = + det g`, as in Idenso; the identities do not depend on the signature. A
/// product in another dimension stays a symbol.
fn in_components(value: &Atom) -> Atom {
    let component = symbol!("index_squares_tests::component");
    let four = compact(Atom::num(4));
    let in_four = |view: AtomView<'_>| match view {
        AtomView::Fun(f)
            if f.get_symbol() == GS.emr_mom && f.get_nargs() == 2 && f.get(1) == four.as_view() =>
        {
            Some(f.get(0).to_owned())
        }
        _ => None,
    };
    fn determinant(rows: &[Vec<Atom>]) -> Atom {
        let Some((first, others)) = rows.split_first() else {
            return Atom::num(1);
        };
        let minors = first.iter().enumerate().map(|(column, entry)| {
            let minor: Vec<Vec<Atom>> = others
                .iter()
                .map(|row| {
                    let mut row = row.clone();
                    row.remove(column);
                    row
                })
                .collect();
            let sign = if column % 2 == 0 { 1 } else { -1 };
            Atom::num(sign) * entry * determinant(&minor)
        });
        Atom::add_many(minors.collect::<Vec<_>>())
    }
    value
        .replace_map(|part, _, out| {
            let AtomView::Fun(f) = part else { return };
            let head = f.get_symbol();
            if head != SPENSO_TAG.dot && head != *EPSILON_SYMBOL {
                return;
            }
            let Some(vectors) = f.iter().map(in_four).collect::<Option<Vec<_>>>() else {
                return;
            };
            let rows: Vec<Vec<Atom>> = vectors
                .iter()
                .map(|vector| (0..4).map(|i| function!(component, vector, i)).collect())
                .collect();
            **out = if head == SPENSO_TAG.dot {
                Atom::add_many(
                    (0..4)
                        .map(|i| &rows[0][i] * &rows[1][i])
                        .collect::<Vec<_>>(),
                )
            } else {
                determinant(&rows)
            };
        })
        .expand()
}

/// `value` with one writing for every sum: in each term two momenta on one summed index become their scalar product, and
/// the summed indices left get the names, among all orders of `0, 1, ..`, that give the first writing. A term with more
/// than six of them stays as it is, so that two equal values may still count as different.
fn one_form(value: &Atom) -> Atom {
    let value = value.expand();
    match value.as_view() {
        AtomView::Add(sum) => {
            Atom::add_many(sum.iter().map(|term| one_term(term)).collect::<Vec<_>>())
        }
        term => one_term(term),
    }
}

fn one_term(term: AtomView<'_>) -> Atom {
    fn slots(view: AtomView<'_>, times: u64, found: &mut BTreeMap<String, (Atom, u64)>) {
        match view {
            AtomView::Fun(f)
                if f.get_nargs() == 2 && f.get_symbol().has_tag(&SPENSO_TAG.representation) =>
            {
                let entry = found.entry(view.to_canonical_string());
                entry.or_insert_with(|| (view.to_owned(), 0)).1 += times;
            }
            AtomView::Fun(f) => f.iter().for_each(|part| slots(part, times, found)),
            AtomView::Mul(product) => product.iter().for_each(|part| slots(part, times, found)),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let copies = i64::try_from(exponent).map_or(1, i64::unsigned_abs);
                slots(base, times * copies, found);
            }
            _ => {}
        }
    }
    let mut factors: Vec<Atom> = Vec::new();
    let mut push = |part: AtomView<'_>| {
        if let AtomView::Pow(power) = part
            && let (base, exponent) = power.get_base_exp()
            && let Ok(copies @ 2..) = i64::try_from(exponent)
        {
            factors.extend((0..copies).map(|_| base.to_owned()));
        } else {
            factors.push(part.to_owned());
        }
    };
    match term {
        AtomView::Mul(product) => product.iter().for_each(&mut push),
        _ => push(term),
    }
    let mut found = BTreeMap::new();
    slots(term, 1, &mut found);
    let mut summed = Vec::new();
    for (slot, _) in found.into_values().filter(|(_, times)| *times == 2) {
        let vector = |factor: &Atom| match factor.as_view() {
            AtomView::Fun(f) if f.get_symbol() == GS.emr_mom && f.get(1) == slot.as_view() => {
                let AtomView::Fun(slot) = f.get(1) else {
                    return None;
                };
                Some(function!(
                    GS.emr_mom,
                    f.get(0),
                    function!(slot.get_symbol(), slot.get(0))
                ))
            }
            _ => None,
        };
        let on: Vec<(usize, Atom)> = factors
            .iter()
            .enumerate()
            .filter_map(|(at, factor)| Some((at, vector(factor)?)))
            .collect();
        if let [(a, left), (b, right)] = &on[..] {
            factors[*a] = function!(SPENSO_TAG.dot, left, right);
            factors.remove(*b);
        } else {
            summed.push(slot);
        }
    }
    let term = Atom::mul_many(&factors);
    if summed.len() > 6 {
        return term;
    }
    let mut orders: Vec<Vec<usize>> = vec![Vec::new()];
    for n in 0..summed.len() {
        orders = orders
            .iter()
            .flat_map(|order| {
                (0..=n).map(move |at| {
                    let mut order = order.clone();
                    order.insert(at, n);
                    order
                })
            })
            .collect();
    }
    let name = symbol!("index_squares_tests::summed");
    let renamed = orders.iter().map(|order| {
        term.replace_map(|part, _, out| {
            if let AtomView::Fun(f) = part
                && let Some(at) = summed.iter().position(|slot| slot.as_view() == part)
            {
                **out = function!(f.get_symbol(), f.get(0), function!(name, order[at] as i64));
            }
        })
    });
    renamed
        .min_by_key(|term| term.to_canonical_string())
        .unwrap_or(term)
}

/// Four lines that a comparison letter by letter calls wrong while a summed index is still written in them: the two of
/// the Taylor step and the one of the key writer are equal in [`one_form`], the chain is not, as its two terms have the
/// factors `dh` and 4. A renamed chain is equal, and each of the four with another weight is not. A line of scalar
/// products alone holds no index whose name could differ.
#[test]
fn the_wrong_lines_with_an_index_are_compared_in_one_form() -> Result<()> {
    test_initialise()?;
    let dh = Atom::var(hat());
    let dot = |a: Atom, b: Atom| function!(SPENSO_TAG.dot, a, b);
    let open = |n: i64, at: Atom| q(n, at);
    let taylor = open(1, f(1)) * open(2, f(1)) * 2 + open(1, f(1)).pow(2) + open(2, f(1)).pow(2);
    let dots = dot(qf(1), qf(1)) + dot(qf(1), qf(2)) * 2 + dot(qf(2), qf(2));
    let key = (function!(blocks::qbar_symbol(), 1, f(3))
        + function!(blocks::qhat_symbol(), 1, f(3)))
    .pow(2)
        * 16;
    let split = (dot(qb(1), qb(1)) + dot(qh(1), qh(1))) * 16;
    // the two words of the chain, squared, on the ends `i`, `j` and the summed index `n`
    let words = |i: i64, j: i64, n: i64, hatted: Atom, barred: Atom| {
        let first = chain!(spin(i), spin(j); vec![letter(qb(1)), letter(h(n)), bare(AGS.gamma5)]);
        let second =
            chain!(spin(i), spin(j); vec![letter(b(n + 1)), letter(qb(1)), bare(AGS.gamma5)]);
        hatted * first.pow(2) + barred * second.pow(2)
    };
    let one = Atom::num(1);
    let product = words(13, 14, 82, one.clone(), one.clone());
    let outcome = |value: &Atom, reference: &Atom| {
        judged(value, reference, &|value| value.to_canonical_string())
    };
    let equal = [
        ("the Taylor step", taylor, dots),
        ("the key writer", number(&key)?, split),
        (
            "a chain with other names",
            words(11, 12, 84, one.clone(), one),
            product.clone(),
        ),
    ];
    for (name, value, reference) in &equal {
        let found = outcome(value, reference);
        println!("ONE FORM | {name} | {found:?}");
        assert!(
            matches!(found, Outcome::Right | Outcome::RightInOneForm),
            "{name}: {found:?}"
        );
        let other = value + one_weight(value);
        let found = outcome(&other, reference);
        assert!(matches!(found, Outcome::Wrong(_)), "{name}: {found:?}");
    }
    let algebra = words(11, 12, 84, dh, Atom::num(4));
    let found = outcome(&algebra, &product);
    println!("ONE FORM | the chain of the algebra | {found:?}");
    assert!(matches!(found, Outcome::Wrong(_)));
    Ok(())
}

/// One term of `value`: added to it, that term has twice its weight.
fn one_weight(value: &Atom) -> Atom {
    match value.expand().as_view() {
        AtomView::Add(sum) => sum.iter().next().unwrap().to_owned(),
        term => term.to_owned(),
    }
}

/// `value` against `reference`, exactly.
fn judged(value: &Atom, reference: &Atom, text: &dyn Fn(&Atom) -> String) -> Outcome {
    let difference = (value - reference).expand();
    if difference.is_zero() && reference.is_zero() {
        Outcome::BothZero
    } else if difference.is_zero() {
        Outcome::Right
    } else if in_components(&difference).is_zero() {
        Outcome::RightInComponents
    } else if (one_form(value) - one_form(reference)).expand().is_zero() {
        Outcome::RightInOneForm
    } else {
        Outcome::Wrong(format!("{} instead of {}", text(value), text(reference)))
    }
}

/// The components tell two notations of one value from two values: the Schouten identity of six vectors, the square of
/// the tensor against its determinant, and the same with one sign or one factor changed.
#[test]
fn two_notations_of_one_value_are_equal_in_components() -> Result<()> {
    test_initialise()?;
    let dot = |a: i64, b: i64| function!(SPENSO_TAG.dot, qb(a), qb(b));
    let levi = |v: [i64; 4]| epsilon(v.map(qb));
    let schouten = |last: i64| {
        levi([1, 2, 3, 4]) * dot(5, 6)
            - levi([5, 2, 3, 4]) * dot(1, 6)
            - levi([1, 5, 3, 4]) * dot(2, 6)
            - levi([1, 2, 5, 4]) * dot(3, 6)
            - Atom::num(last) * levi([1, 2, 3, 5]) * dot(4, 6)
    };
    assert!(!schouten(1).expand().is_zero());
    assert!(in_components(&schouten(1)).is_zero());
    assert!(!in_components(&schouten(-1)).is_zero());
    let gram = number(&(levi([1, 2, 3, 4]) * levi([1, 2, 3, 5])))?;
    assert!(!gram.contains_symbol(*EPSILON_SYMBOL), "{gram}");
    let product = in_components(&levi([1, 2, 3, 4])) * in_components(&levi([1, 2, 3, 5]));
    assert!(
        (in_components(&gram) - &product).expand().is_zero(),
        "{gram}"
    );
    assert!(!(in_components(&gram) + &product).expand().is_zero());
    Ok(())
}

/// `place` on the square and on the product; each result is brought to scalar products alone.
fn compare(place: &dyn Fn(&Atom) -> Result<Atom>, square: &Atom, product: &Atom) -> Outcome {
    let value = |input: &Atom| guarded(|| number(&place(input)?));
    let reference = match value(product) {
        Ok(reference) => reference,
        Err(error) => return Outcome::NoReference(short(format!("{error:#}"))),
    };
    match value(square) {
        Err(error) => no_value(error),
        Ok(value) => judged(&value, &reference, &|value| short(value.factor())),
    }
}

/// Prints the table of `place` and fails if one line is wrong, or if the number of lines that compare nothing, because
/// the product with a name for every sum has no value or both values are zero, is not `empty`.
fn table(place: &str, lines: Vec<(&str, Outcome)>, empty: [usize; 2]) {
    table_of(place, &lines);
    let count = |of: fn(&Outcome) -> bool| lines.iter().filter(|(_, outcome)| of(outcome)).count();
    let wrong = count(|outcome| matches!(outcome, Outcome::Wrong(_) | Outcome::Stopped(_)));
    let found = [
        count(|outcome| matches!(outcome, Outcome::NoReference(_))),
        count(|outcome| matches!(outcome, Outcome::BothZero)),
    ];
    println!(
        "COUNT | {place} | {} lines: {wrong} wrong, {} without a reference, {} with zero on both sides",
        lines.len(),
        found[0],
        found[1]
    );
    assert_eq!(
        (wrong, found),
        (0, empty),
        "{place}, of {} lines",
        lines.len()
    );
}

/// Squares of closed traces and of open chains, with the product that names every sum.
fn words() -> Vec<(&'static str, Atom, Atom)> {
    let five = || bare(AGS.gamma5);
    let minus = || bare(AGS.projm);
    let of = |word: &dyn Fn(i64) -> Atom, metric: fn(i64) -> Atom| {
        (word(1).pow(2), word(1) * word(2) * g(metric(1), metric(2)))
    };
    let of_two = |word: &dyn Fn(i64, i64) -> Atom, metric: fn(i64) -> Atom| {
        (
            word(1, 3).pow(2),
            word(1, 3) * word(2, 4) * g(metric(1), metric(2)) * g(metric(3), metric(4)),
        )
    };
    let mut words = Vec::new();
    let mut add = |name, (square, product): (Atom, Atom)| words.push((name, square, product));
    add(
        "tr(g^mu p1b p2b p3b g5)^2",
        of(
            &|n| {
                tr(vec![
                    letter(f(n)),
                    letter(qb(1)),
                    letter(qb(2)),
                    letter(qb(3)),
                    five(),
                ])
            },
            f,
        ),
    );
    add(
        "tr(g^mu p1b)^2",
        of(&|n| tr(vec![letter(f(n)), letter(qb(1))]), f),
    );
    add(
        "tr(g^mu p1h)^2",
        of(&|n| tr(vec![letter(f(n)), letter(qh(1))]), f),
    );
    add(
        "tr(g^mu p1)^2, all full",
        of(&|n| tr(vec![letter(f(n)), letter(qf(1))]), f),
    );
    add(
        "tr(g^mu p1 P-)^2",
        of(&|n| tr(vec![letter(f(n)), letter(qf(1)), minus()]), f),
    );
    add(
        "tr(g^mu P- p1 g^nu P- p2)^2",
        of_two(
            &|m, n| {
                tr(vec![
                    letter(f(m)),
                    minus(),
                    letter(qf(1)),
                    letter(f(n)),
                    minus(),
                    letter(qf(2)),
                ])
            },
            f,
        ),
    );
    add(
        "tr(g5 g^mu g^nu p1b p2b)^2",
        of_two(
            &|m, n| {
                tr(vec![
                    five(),
                    letter(f(m)),
                    letter(f(n)),
                    letter(qb(1)),
                    letter(qb(2)),
                ])
            },
            f,
        ),
    );
    add(
        "tr(gb^mu gb^nu)^2",
        of_two(&|m, n| tr(vec![letter(b(m)), letter(b(n))]), b),
    );
    add(
        "tr(gb^mu p1b g5 gb^nu p2b)^2",
        of_two(
            &|m, n| {
                tr(vec![
                    letter(b(m)),
                    letter(qb(1)),
                    five(),
                    letter(b(n)),
                    letter(qb(2)),
                ])
            },
            b,
        ),
    );
    // more than four barred letters: each copy of the word draws names of its own
    let six = |first: i64| {
        let letters = (first..first + 6).map(|n| letter(b(n)));
        tr(letters.chain([five()]).collect())
    };
    add(
        "tr(gb^6 g5)^2",
        (
            six(1).pow(2),
            (1..=6).fold(six(1) * six(7), |product, n| product * g(b(n), b(n + 6))),
        ),
    );
    add(
        "tr(gb^mu p1b)^2",
        of(&|n| tr(vec![letter(b(n)), letter(qb(1))]), b),
    );
    add(
        "tr(gh^mu p1h)^2",
        of(&|n| tr(vec![letter(h(n)), letter(qh(1))]), h),
    );
    add("tr(p1 p2)^2, no index", {
        let word = tr(vec![letter(qf(1)), letter(qf(2))]);
        (
            word.pow(2),
            Atom::num(16) * function!(SPENSO_TAG.dot, qf(1), qf(2)).pow(2),
        )
    });
    add("tr(p1b p2)^2, no index", {
        let word = tr(vec![letter(qb(1)), letter(qf(2))]);
        (
            word.pow(2),
            Atom::num(16) * function!(SPENSO_TAG.dot, qb(1), qb(2)).pow(2),
        )
    });
    let line = |i: i64, j: i64, n: i64| chain!(spin(i), spin(j); vec![letter(f(n)), letter(qb(1)), five()]);
    add(
        "chain(i, j, g^mu p1b g5)^2",
        (
            line(11, 12, 1).pow(2),
            line(11, 12, 1)
                * line(13, 14, 2)
                * g(f(1), f(2))
                * g(spin(11), spin(13))
                * g(spin(12), spin(14)),
        ),
    );
    words
}

/// V1: the tensor rules of the BMHV algebra (`idenso`, `tensor_rule_pass`) on a square of a trace or a chain.
#[test]
fn v1_the_algebra_on_the_square_of_a_trace() -> Result<()> {
    test_initialise()?;
    let algebra = algebra()?;
    let place = |value: &Atom| simplify(value, &algebra);
    let mut lines: Vec<_> = words()
        .iter()
        .map(|(name, square, product)| (*name, compare(&place, square, product)))
        .collect();
    let gamma = |i, j, n| matrix(i, j, f(n));
    lines.push((
        "separate matrix g^mu(i, j)^2",
        compare(
            &place,
            &(gamma(11, 12, 1) * plain(AGS.gamma5, 12, 13)).pow(2),
            &(gamma(11, 12, 1)
                * plain(AGS.gamma5, 12, 13)
                * gamma(14, 15, 2)
                * plain(AGS.gamma5, 15, 16)
                * g(f(1), f(2))
                * g(spin(11), spin(14))
                * g(spin(13), spin(16))),
        ),
    ));
    table("V1", lines, [0, 0]);
    Ok(())
}

/// V1 on the way of a node: the algebra after the integration, with its normal forms, memories and the settlement.
#[test]
fn v1_the_reduction_of_a_node_on_the_square_of_a_trace() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let place = |value: &Atom| lorentz.after_integration(value.clone());
    let lines = words()
        .iter()
        .map(|(name, square, product)| (*name, compare_epsilon(&place, square, product)))
        .collect();
    table("V1 after_integration", lines, [1, 0]);
    Ok(())
}

/// [`compare`] for a place that writes `d` and `dh` as functions of `eps`.
fn compare_epsilon(
    place: &dyn Fn(&Atom) -> Result<Atom>,
    square: &Atom,
    product: &Atom,
) -> Outcome {
    compare(
        &|value| {
            Ok(number(&place(value)?)?
                .replace(hat())
                .with(Atom::num(-2) * Atom::var(GS.dim_epsilon))
                .expand())
        },
        square,
        product,
    )
}

/// Two equal closed fermion loops as a graph writes them, as products of separate matrices with spinor labels of
/// their own and one name for each boson line; against the product of the two loops with names of their own.
#[test]
fn v1_two_equal_loops_as_a_graph_writes_them() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let algebra = algebra()?;
    // Tr(g^mu P- p1 g^nu P- p2) on the spinor labels from `s`
    let two = |s: i64, m: Atom, n: Atom| {
        matrix(s, s + 1, m)
            * plain(AGS.projm, s + 1, s + 2)
            * matrix(s + 2, s + 3, qf(1))
            * matrix(s + 3, s + 4, n)
            * plain(AGS.projm, s + 4, s + 5)
            * matrix(s + 5, s, qf(2))
    };
    // Tr(g^mu P- p1b p2b p3b), with its Levi-Civita tensor
    let one = |s: i64, m: Atom| {
        matrix(s, s + 1, m)
            * plain(AGS.projm, s + 1, s + 2)
            * matrix(s + 2, s + 3, qb(1))
            * matrix(s + 3, s + 4, qb(2))
            * matrix(s + 4, s, qb(3))
    };
    let mixed = |s: i64, m: Atom| matrix(s, s + 1, m) * matrix(s + 1, s, qb(1));
    let cases = [
        (
            "two lines, chiral",
            two(20, f(1), f(2)) * two(30, f(1), f(2)),
            two(20, f(1), f(2)) * two(30, f(3), f(4)) * g(f(1), f(3)) * g(f(2), f(4)),
        ),
        (
            "two lines through metrics, chiral",
            two(20, f(1), f(2)) * two(30, f(3), f(4)) * g(f(1), f(3)) * g(f(2), f(4)),
            two(20, f(1), f(2)) * two(30, f(5), f(6)) * g(f(1), f(5)) * g(f(2), f(6)),
        ),
        (
            "one line, chiral, three momenta",
            one(20, f(1)) * one(30, f(1)),
            one(20, f(1)) * one(30, f(2)) * g(f(1), f(2)),
        ),
        (
            "one line, a full and a barred letter",
            mixed(20, f(1)) * mixed(30, f(1)),
            mixed(20, f(1)) * mixed(30, f(2)) * g(f(1), f(2)),
        ),
    ];
    let mut lines = Vec::new();
    for (name, square, product) in &cases {
        // the reference: each loop alone, then the product
        let node = |value: &Atom| lorentz.after_integration(value.clone());
        let place = |value: &Atom| simplify(value, &algebra);
        lines.push((*name, compare(&place, square, product)));
        lines.push((*name, compare_epsilon(&node, square, product)));
    }
    let alone = |value: &Atom| simplify(value, &algebra);
    let apart = guarded(|| {
        let left = number(&(alone(&one(20, f(1)))? * q(8, f(1))))?;
        let right = number(&(alone(&one(30, f(1)))? * q(8, f(1))))?;
        // the loop on an external vector: the same value for both spinor labellings
        Ok((left - right).expand())
    })?;
    assert!(apart.is_zero(), "{apart}");
    table("V1 loops of a graph", lines, [0, 0]);
    Ok(())
}

/// V5: a square of a trace or a chain written with spinor labels by Spenso (`undo_trace`, `undo_chain`, the parser),
/// as the integration of a node does it, and then reduced.
#[test]
fn v5_the_square_of_a_trace_in_components() -> Result<()> {
    test_initialise()?;
    let algebra = algebra()?;
    let place = |value: &Atom| {
        let written = Integrated::materialize_tensor_view(value.as_view())?;
        println!("  written: {}", short(&written));
        simplify(&written, &algebra)
    };
    let lines = words()
        .iter()
        .map(|(name, square, product)| (*name, compare(&place, square, product)))
        .collect();
    table("V5", lines, [0, 0]);
    Ok(())
}

/// Squares of a tensor with a compact vector inside.
fn compact_squares() -> Vec<(&'static str, Atom, Atom)> {
    let levi = |a: i64, b_: i64, c: i64, v: Atom| epsilon([b(a), b(b_), b(c), v]);
    let embedded = |n: i64, v: Atom| function!(BMHV.bar, f(n), v);
    let hatted = |n: i64, v: Atom| function!(BMHV.hat, f(n), v);
    vec![
        (
            "eps(a, b, c, q)^2",
            levi(1, 2, 3, qb(1)).pow(2),
            levi(1, 2, 3, qb(1))
                * levi(4, 5, 6, qb(1))
                * g(b(1), b(4))
                * g(b(2), b(5))
                * g(b(3), b(6)),
        ),
        (
            "eps(a, b, p, q)^2",
            epsilon([b(1), b(2), qb(1), qb(2)]).pow(2),
            epsilon([b(1), b(2), qb(1), qb(2)])
                * epsilon([b(3), b(4), qb(1), qb(2)])
                * g(b(1), b(3))
                * g(b(2), b(4)),
        ),
        (
            "eps(k, p, q, r)^2, no index",
            epsilon([qb(1), qb(2), qb(3), qb(4)]).pow(2),
            {
                let vectors =
                    |n: i64| q(1, b(n)) * q(2, b(n + 1)) * q(3, b(n + 2)) * q(4, b(n + 3));
                epsilon([b(1), b(2), b(3), b(4)])
                    * vectors(1)
                    * epsilon([b(5), b(6), b(7), b(8)])
                    * vectors(5)
            },
        ),
        (
            "PiBar(a, q)^2",
            embedded(1, qb(1)).pow(2),
            embedded(1, qb(1)) * embedded(2, qb(1)) * g(f(1), f(2)),
        ),
        (
            "PiHat(a, q)^2",
            hatted(1, qh(1)).pow(2),
            hatted(1, qh(1)) * hatted(2, qh(1)) * g(f(1), f(2)),
        ),
        (
            "(PiBar(a, p) + PiBar(a, q))^2",
            (embedded(1, qb(1)) + embedded(1, qb(2))).pow(2),
            (embedded(1, qb(1)) + embedded(1, qb(2)))
                * (embedded(2, qb(1)) + embedded(2, qb(2)))
                * g(f(1), f(2)),
        ),
        (
            "PiBar(a, x)^2",
            function!(BMHV.bar, f(1), b(2)).pow(2),
            Atom::num(4),
        ),
        (
            "q(a)^2",
            q(1, f(1)).pow(2),
            function!(SPENSO_TAG.dot, qf(1), qf(1)),
        ),
        (
            "eps(a, b, c, x)^2",
            epsilon([b(1), b(2), b(3), b(4)]).pow(2),
            (1..=4).fold(
                epsilon([b(1), b(2), b(3), b(4)]) * epsilon([b(5), b(6), b(7), b(8)]),
                |product, n| product * g(b(n), b(n + 4)),
            ),
        ),
    ]
}

/// V3: compact vectors written in components, then reduced; and the three functions that call it.
#[test]
fn v3_compact_vectors_of_a_square_in_components() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let place = |value: &Atom| {
        let written = compact_vectors_in_components(value)?;
        println!("  written: {}", short(&written));
        Ok(written)
    };
    let node = |value: &Atom| lorentz.after_integration(value.clone());
    let constant = |value: &Atom| lorentz.projected_constant(value);
    let mut lines = Vec::new();
    for (name, square, product) in &compact_squares() {
        lines.push((*name, compare(&place, square, product)));
    }
    table_of("V3 alone", &lines);
    let mut all = lines;
    let nodes: Vec<_> = compact_squares()
        .iter()
        .map(|(name, square, product)| (*name, compare_epsilon(&node, square, product)))
        .collect();
    table_of("V3 after_integration", &nodes);
    all.extend(nodes);
    // the projection sets every hatted part to zero; its reference is the algebra on the product, because the projection
    // itself makes a square of the product of two tensors with the same vector
    let algebra = algebra()?;
    // (a scalar product of hatted vectors is zero there, not only its dimension)
    let physical = |value: Atom| -> Result<Atom> {
        let hatted = compact(Atom::var(hat()));
        let vanishes = |part: AtomView<'_>| {
            matches!(part, AtomView::Fun(f)
                if f.get_symbol() == GS.emr_mom && f.get(1) == hatted.as_view())
        };
        Ok(number(&value)?
            .replace_map(|part, _, out| {
                if let AtomView::Fun(f) = part
                    && f.get_symbol() == SPENSO_TAG.dot
                    && f.iter().any(vanishes)
                {
                    **out = Atom::Zero;
                }
            })
            .replace(hat())
            .with(Atom::Zero)
            .expand())
    };
    let constants: Vec<_> = compact_squares()
        .iter()
        .filter(|(name, ..)| !name.starts_with("PiHat"))
        .map(|(name, square, product)| {
            let outcome = match (
                guarded(|| physical(simplify(product, &algebra)?)),
                // (nothing hatted may be left in it, so it is not projected again)
                guarded(|| number(&constant(square)?)),
            ) {
                (Err(error), _) => Outcome::NoReference(short(format!("{error:#}"))),
                (_, Err(error)) => no_value(error),
                (Ok(reference), Ok(value)) => judged(&value, &reference, &|value| short(value)),
            };
            (*name, outcome)
        })
        .collect();
    table_of("V3 projected_constant", &constants);
    all.extend(constants);
    let keys = keys_of(&lorentz, &compact_squares());
    table_of("V3 canonical_keys", &keys);
    all.extend(keys);
    table("V3", all, [0, 0]);
    Ok(())
}

/// The forms of V3 with a dressed argument, a sum or a multiple of a vector: name, text, and
/// the same value with every vector in components and a name for every sum. "Lone": one epsilon, closed. "Square": of one
/// epsilon, its indices summed over the copies. "Renamed": two lone ones that differ in the names of their indices.
/// "Joined": the square but for one index, which another factor holds in each epsilon (two vectors, or one twice). An
/// epsilon of four dimensions sees the barred part of a full vector only, so the reference is written with barred slots;
/// a hatted argument makes it zero. The embeddings `PiBar`, `PiHat` are the other heads that are not linear.
fn dressed_forms() -> Vec<(String, Atom, Atom)> {
    let mut forms = Vec::new();
    let spaces = [
        ("full", Atom::var(GS.dim)),
        ("hatted", Atom::var(hat())),
        ("barred", Atom::num(4)),
    ];
    type Dressing<'a> = (&'a str, &'a dyn Fn(i64, &Atom) -> Atom);
    let dressings: [Dressing<'_>; 3] = [
        ("sum", &|n, slot| {
            q(n, slot.clone()) + q(n + 4, slot.clone())
        }),
        ("twice", &|n, slot| q(n, slot.clone()) * 2),
        ("minus", &|n, slot| -q(n, slot.clone())),
    ];
    for (space, dimension) in &spaces {
        for (dressing, dressed) in &dressings {
            for count in 1..=4_i64 {
                for bare in [false, true] {
                    if bare && count == 4 {
                        continue;
                    }
                    let rest = match (count, bare) {
                        (4, _) => "",
                        (_, true) => ", the others bare vectors",
                        (_, false) => ", the others indices",
                    };
                    // the vector of place `n`, from 0; `other` for the one place of the second epsilon in "joined"
                    let vector = |n: i64, slot: &Atom, other: bool| match n {
                        n if n >= 4 - count => dressed(n + 1, slot),
                        _ if bare => q(n + 11, slot.clone()),
                        _ => q(n + if other { 31 } else { 21 }, slot.clone()),
                    };
                    let is_index = |n: i64| n < 4 - count && !bare;
                    let tensor = |from: i64| {
                        epsilon([0, 1, 2, 3].map(|n| {
                            if is_index(n) {
                                slot(dimension.clone(), &label(from + n))
                            } else {
                                vector(n, &compact(dimension.clone()), false)
                            }
                        }))
                    };
                    let in_components = |from: i64, places: &[i64], other: bool| {
                        places
                            .iter()
                            .fold(epsilon([0, 1, 2, 3].map(|n| b(from + n))), |product, n| {
                                product * vector(*n, &b(from + n), other)
                            })
                    };
                    let indices: Vec<i64> = (0..4).filter(|n| is_index(*n)).collect();
                    let vectors: Vec<i64> = (0..4).filter(|n| !is_index(*n)).collect();
                    let closed = |from: i64| {
                        indices.iter().fold(tensor(from), |product, n| {
                            let place = slot(dimension.clone(), &label(from + n));
                            product * vector(*n, &place, false)
                        })
                    };
                    let joined_reference = |own: &[i64], other: bool| {
                        let mut places = vectors.clone();
                        places.extend(own);
                        let two =
                            in_components(140, &places, false) * in_components(150, &places, other);
                        indices
                            .iter()
                            .filter(|n| !own.contains(n))
                            .fold(two, |product, n| product * g(b(140 + n), b(150 + n)))
                    };
                    let mut add = |structure: &str, text: Atom, reference: Atom| {
                        let zero = *space == "hatted";
                        forms.push((
                            format!("{structure}, {space}, {count} {dressing}{rest}"),
                            text,
                            if zero { Atom::Zero } else { reference },
                        ));
                    };
                    add(
                        "lone",
                        closed(100),
                        in_components(140, &[0, 1, 2, 3], false),
                    );
                    add("square", tensor(100).pow(2), joined_reference(&[], false));
                    let Some(last) = indices.last().copied() else {
                        continue;
                    };
                    add(
                        "renamed",
                        closed(100) * closed(110),
                        in_components(140, &[0, 1, 2, 3], false)
                            * in_components(150, &[0, 1, 2, 3], false),
                    );
                    for (structure, other) in
                        [("joined, one vector", false), ("joined, two vectors", true)]
                    {
                        let own = slot(dimension.clone(), &label(100 + last));
                        let new = slot(dimension.clone(), &label(119));
                        let second = tensor(100).replace(own.clone()).with(new.clone());
                        add(
                            structure,
                            tensor(100)
                                * second
                                * vector(last, &own, false)
                                * vector(last, &new, other),
                            joined_reference(&[last], other),
                        );
                    }
                }
            }
        }
    }
    for (name, head, dimension) in [
        ("PiBar", BMHV.bar, Atom::num(4)),
        ("PiHat", BMHV.hat, Atom::var(hat())),
    ] {
        for (dressing, dressed) in &dressings {
            let embedded = |n: i64| function!(head, f(n), dressed(1, &compact(dimension.clone())));
            let written = |n: i64| {
                let own = slot(dimension.clone(), &label(140 + n));
                function!(head, f(n), own.clone()) * dressed(1, &own)
            };
            forms.push((
                format!("lone {name}, 1 {dressing}"),
                embedded(1) * q(21, f(1)),
                written(1) * q(21, f(1)),
            ));
            forms.push((
                format!("square {name}, 1 {dressing}"),
                embedded(1).pow(2),
                written(1) * written(2) * g(f(1), f(2)),
            ));
        }
    }
    forms
}

/// The functions that [`dressed_forms`] go through, each with a caller of `compact_vectors_in_components`.
const DRESSED_PLACES: [&str; 3] = ["after_integration", "canonical_keys", "projected_constant"];

/// Run by [`v3_dressed_arguments`], from the form and the place of the number `INDEX_SQUARES_FROM` on.
#[test]
#[ignore = "can end its process"]
fn v3_dressed_arguments_child() -> Result<()> {
    let Ok(from) = std::env::var("INDEX_SQUARES_FROM") else {
        return Ok(());
    };
    let (from, step): (usize, usize) = {
        let (from, step) = from.split_once('/').ok_or_else(|| eyre!("{from}"))?;
        (from.parse()?, step.parse()?)
    };
    test_initialise()?;
    let lorentz = direct()?;
    let forms = dressed_forms();
    for task in (from..forms.len() * DRESSED_PLACES.len()).step_by(step) {
        let (name, text, reference) = &forms[task / DRESSED_PLACES.len()];
        let place = DRESSED_PLACES[task % DRESSED_PLACES.len()];
        println!("TASK {task}");
        if place == "projected_constant" && name.contains("PiHat") {
            continue;
        }
        let run = |value: &Atom| {
            let result = match place {
                "after_integration" => lorentz.after_integration(value.clone()),
                "projected_constant" => lorentz.projected_constant(value),
                _ => lorentz
                    .canonical_keys(&BTreeMap::from([((0, 0), value.clone())]))
                    .map(|keys| Atom::add_many(keys.into_values().collect::<Vec<_>>())),
            };
            if value == text {
                let held = crate::uv::index_guards::counts().component.by_caller;
                let rounds = idenso::index_watch::seen().map(|seen| seen.rounds);
                println!("HELD | {name} | {place} | {held:?} {rounds:?}");
            }
            result
        };
        let outcome = compare_epsilon(&run, text, reference);
        println!("OUTCOME | {name} | {place} | {outcome:?}");
    }
    Ok(())
}

/// V3 with a dressed argument in an epsilon or an embedding, at the three functions whose caller of
/// `compact_vectors_in_components` a text reaches: each value is right, or the form is refused, or the process is ended
/// by a condition with its name.
#[test]
fn v3_dressed_arguments() -> Result<()> {
    test_initialise()?;
    let forms = dressed_forms();
    for (name, text, reference) in &forms {
        println!(
            "INPUT | {name} | {} | {}",
            text.to_canonical_string(),
            reference.to_canonical_string()
        );
    }
    let tasks = forms.len() * DRESSED_PLACES.len();
    // four processes, each with every fourth task
    let share = |first: usize| {
        let (mut from, mut lines) = (first, Vec::new());
        while from < tasks {
            let child = std::process::Command::new(std::env::current_exe().unwrap())
                .args(["--ignored", "--exact", "--nocapture"])
                .arg("uv::index_squares_tests::v3_dressed_arguments_child")
                .env("INDEX_SQUARES_FROM", format!("{from}/4"))
                .output()
                .unwrap();
            let said = String::from_utf8_lossy(&child.stdout).into_owned();
            lines.extend(
                said.lines()
                    .filter(|line| line.starts_with("HELD") || line.starts_with("OUTCOME"))
                    .map(str::to_owned),
            );
            if child.status.success() {
                break;
            }
            // the task that ended the process
            let errors = String::from_utf8_lossy(&child.stderr).into_owned();
            let ended = said
                .lines()
                .filter_map(|line| line.strip_prefix("TASK "))
                .last();
            let task: usize = ended
                .and_then(|task| task.parse().ok())
                .unwrap_or_else(|| panic!("no task: {said} {errors}"));
            let why = errors
                .lines()
                .find(|line| line.starts_with("STOPPED BY NAME"));
            lines.push(format!(
                "OUTCOME | {} | {} | Stopped({:?}, {:?})",
                forms[task / DRESSED_PLACES.len()].0,
                DRESSED_PLACES[task % DRESSED_PLACES.len()],
                child.status.code(),
                short(why.unwrap_or("no name"))
            ));
            from = task + 4;
        }
        lines
    };
    let lines: Vec<String> = std::thread::scope(|scope| {
        let shares: Vec<_> = (0..4).map(|n| scope.spawn(move || share(n))).collect();
        shares
            .into_iter()
            .flat_map(|share| share.join().unwrap())
            .collect()
    });
    for line in &lines {
        println!("{line}");
    }
    let mut count: BTreeMap<String, usize> = BTreeMap::new();
    for line in lines.iter().filter(|line| line.starts_with("OUTCOME")) {
        let parts: Vec<&str> = line.splitn(4, " | ").collect();
        let structure = parts[1].split(',').next().unwrap_or("");
        let outcome = parts[3].split('(').next().unwrap_or("");
        *count
            .entry(format!("{} | {structure} | {outcome}", parts[2]))
            .or_default() += 1;
    }
    for (kind, count) in &count {
        println!("COUNT | {kind} | {count}");
    }
    assert!(
        count.keys().all(|kind| !kind.ends_with("Wrong")),
        "{count:?}"
    );
    Ok(())
}

fn table_of(place: &str, lines: &[(&str, Outcome)]) {
    for (case, outcome) in lines {
        println!("TABLE | {place} | {case} | {outcome:?}");
    }
}

/// The key writer (its split into barred and hatted parts, B3, and the canonical form) on the square minus the product:
/// no key must be left.
fn keys_of<'a>(lorentz: &LorentzCtx, cases: &[(&'a str, Atom, Atom)]) -> Vec<(&'a str, Outcome)> {
    let key = |value: &Atom| -> Result<Atom> {
        let written = lorentz.canonical_keys(&BTreeMap::from([((0, 0), value.clone())]))?;
        Ok(Atom::add_many(written.into_values().collect::<Vec<_>>()))
    };
    cases
        .iter()
        .map(|(name, square, product)| (*name, compare_epsilon(&key, square, product)))
        .collect()
}

/// B3: the key writer on squares of full vectors, metrics and words.
#[test]
fn b3_the_key_writer_on_squares() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let mut cases = words();
    cases.push((
        "q(a)^2",
        q(1, f(1)).pow(2),
        q(1, f(1)) * q(1, f(2)) * g(f(1), f(2)),
    ));
    cases.push((
        "g(a, b)^2",
        g(f(1), f(2)).pow(2),
        g(f(1), f(2)) * g(f(3), f(4)) * g(f(1), f(3)) * g(f(2), f(4)),
    ));
    table("B3 canonical_keys", keys_of(&lorentz, &cases), [3, 0]);
    Ok(())
}

/// V4: the Taylor step on closed squares set aside. (a) One label in two factors: no product has it, so the whole
/// product is refused by the algebra, and the step must refuse it too. (b) A square that depends on `t`: the value at
/// unit scale through order 0 (and 2) against the product with names of its own.
#[test]
fn v4_the_taylor_step_on_squares_set_aside() -> Result<()> {
    test_initialise()?;
    let algebra = direct()?.local_algebra();
    let t = Atom::var(GS.rescale);
    let dot = |a: i64, b: i64| function!(SPENSO_TAG.dot, qf(a), qf(b));
    let mut clashes = Vec::new();
    for (name, product) in [
        (
            "q1(a)^2 q2(a) q3(a)",
            q(1, f(1)).pow(2) * q(2, f(1)) * q(3, f(1)),
        ),
        ("q1(a)^2 q2(a)^2", q(1, f(1)).pow(2) * q(2, f(1)).pow(2)),
        (
            "g(a, b)^2 q2(a) q3(a)",
            g(f(1), f(2)).pow(2) * q(2, f(1)) * q(3, f(1)),
        ),
    ] {
        let whole = guarded(|| dots(&local_4d::contract_to_dots(&product, &algebra)?));
        let step = guarded(|| dots(&local_4d::taylor_at_unit_scale(&product, &algebra, 0)?));
        clashes.push((
            name,
            match (whole, step) {
                (_, Err(error)) => no_value(error),
                (Err(_), Ok(value)) => Outcome::Wrong(format!(
                    "accepted as {}; the whole product is refused",
                    short(&value)
                )),
                (Ok(whole), Ok(value)) => Outcome::Wrong(format!(
                    "accepted as {}; the whole product too, as {}",
                    short(&value),
                    short(&whole)
                )),
            },
        ));
    }
    table_of("V4a one label in two factors", &clashes);

    let line = |n: i64| q(1, f(n)) / &t + q(2, f(n));
    let pair = |n: i64| q(3, f(n)) * line(n);
    let joined = |n: i64| g(f(n), f(n + 1)) * q(3, f(n)) * line(n + 1);
    let closed = |n: i64| q(1, f(n)) * q(2, f(n)) / &t + q(3, f(n)) * q(4, f(n));
    let squared = dot(1, 1) / t.pow(2) + Atom::num(2) * dot(1, 2) / &t + dot(2, 2);
    let mass = Atom::var(symbol!("index_squares_tests::m2"));
    let open = |n: i64| (q(5, f(n)) / &t + q(6, f(n))) * q(7, f(n));
    let power = |value: Atom, n: i64| value.pow(n);
    let mut lines = Vec::new();
    for extra in [0, 2] {
        let place = |value: &Atom| dots(&local_4d::taylor_at_unit_scale(value, &algebra, extra)?);
        for (name, square, product) in [
            ("(q1(a)/t + q2(a))^2", power(line(1), 2), squared.clone()),
            (
                "(q3(a) (q1(a)/t + q2(a)))^2",
                power(pair(1), 2),
                pair(1) * pair(2),
            ),
            (
                "(g(a, b) q3(a) (q1(b)/t + q2(b)))^2",
                power(joined(1), 2),
                joined(1) * joined(3),
            ),
            (
                "(q1.q2/t + q3.q4)^2, one label in both",
                power(closed(1), 2),
                closed(1) * closed(2),
            ),
            (
                "(q3(a) (q1(a)/t + q2(a)))^2 beside an open pair",
                power(pair(1), 2) * open(5),
                pair(1) * pair(2) * open(5),
            ),
            (
                "(q3(a) (q1(a)/t + q2(a)))^3",
                power(pair(1), 3),
                pair(1) * pair(2) * pair(3),
            ),
            (
                "1/((q1(a)/t + q2(a))^2 - m2), t^-2",
                power(power(line(1), 2) - &mass, -1) / t.pow(2),
                power(squared.clone() - &mass, -1) / t.pow(2),
            ),
            (
                "1/((q1(a)/t + q2(a))^2 - m2)^2, t^-4",
                power(power(line(1), 2) - &mass, -2) / t.pow(4),
                power(squared.clone() - &mass, -2) / t.pow(4),
            ),
        ] {
            lines.push((name, rational(&place, &square, &product)));
        }
    }
    table_of("V4b squares that depend on t, orders 0 and 2", &lines);
    lines.extend(clashes);
    table("V4", lines, [0, 0]);
    Ok(())
}

/// [`compare`] without the algebra of the traces, for values with denominators.
fn rational(place: &dyn Fn(&Atom) -> Result<Atom>, square: &Atom, product: &Atom) -> Outcome {
    let value = |input: &Atom| guarded(|| place(input));
    let reference = match value(product) {
        Ok(reference) => reference,
        Err(error) => return Outcome::NoReference(short(format!("{error:#}"))),
    };
    match value(square) {
        Err(error) => no_value(error),
        Ok(value) if value.is_zero() && reference.is_zero() => Outcome::BothZero,
        Ok(value) if (&value - &reference).together().expand().is_zero() => Outcome::Right,
        Ok(value) => Outcome::Wrong(format!(
            "{} instead of {}",
            short(&value),
            short(&reference)
        )),
    }
}

/// V2: which names of the parser (`dummy(1000000 + k)`) the last step of a node leaves in its value: for the squares and
/// for flat products, through Spenso's writing in components, the reduction and `finish_labels`.
#[test]
fn v2_names_of_the_parser_in_a_finished_value() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let parser_names = |value: &Atom| {
        let mut names = Vec::new();
        value.as_view().visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == GS.dummyaind
                && i64::try_from(f.get(0)).is_ok_and(|n| n >= 1_000_000)
            {
                names.push(part.to_owned());
                return false;
            }
            true
        });
        names.sort();
        names.dedup();
        names.len()
    };
    let written_by_hand = q(1, slot(Atom::num(4), &function!(GS.dummyaind, 1_000_003)));
    for (name, value) in [
        ("q1(dummy)^2", written_by_hand.pow(2)),
        (
            "q1(dummy) q2(dummy)",
            &written_by_hand * q(2, slot(Atom::num(4), &function!(GS.dummyaind, 1_000_003))),
        ),
    ] {
        let watch = Watch::start("a square");
        let finished = prefactor::finish_labels(&value, &lorentz, &Names::default());
        drop(watch);
        let (_, normal) = open_slots::bound_normal_form_signed(&value);
        println!(
            "TABLE | V2 finish_labels alone | {name} | {}; the normal form keeps {} of its names",
            finished.map_or_else(
                |error| format!("refused: {}", short(error)),
                |value| format!("passes with {} names of the parser", parser_names(&value))
            ),
            parser_names(&normal)
        );
    }
    let mut left = 0;
    for (name, square, product) in words().into_iter().chain(compact_squares()) {
        for (kind, value) in [("square", square), ("product", product)] {
            let mut made = 0;
            let result = guarded(|| {
                let written = Integrated::materialize_tensor_view(value.as_view())?;
                made = parser_names(&written);
                prefactor::finish_labels(
                    &lorentz.after_integration(written)?,
                    &lorentz,
                    &Names::default(),
                )
            });
            let text = match &result {
                Err(error) => format!("refused: {}", short(format!("{error:#}"))),
                Ok(value) => format!("{made} made, {} left", parser_names(value)),
            };
            left += result.map_or(0, |value| parser_names(&value));
            println!("TABLE | V2 a node | {name}, {kind} | {text}");
        }
    }
    assert_eq!(left, 0, "names of the parser in finished values");
    Ok(())
}

/// The Dirac matrices of `product`, one product for each fermion loop, and the factors without a spinor label.
fn loops_of(product: &Atom) -> (Vec<Atom>, Atom) {
    let mut loops: Vec<(BTreeSet<Atom>, Atom)> = Vec::new();
    let mut rest = Atom::num(1);
    let example = spin(1);
    let AtomView::Fun(example) = example.as_view() else {
        unreachable!("a spinor slot is a function")
    };
    let spinor = example.get_symbol();
    let factors: Vec<Atom> = match product.as_view() {
        AtomView::Mul(product) => product.iter().map(|factor| factor.to_owned()).collect(),
        single => vec![single.to_owned()],
    };
    for factor in factors {
        let mut labels = BTreeSet::new();
        factor.as_view().visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == spinor
            {
                labels.insert(f.get(1).to_owned());
                return false;
            }
            true
        });
        if labels.is_empty() {
            rest *= factor;
            continue;
        }
        let mut merged = (labels, factor);
        let mut others = Vec::new();
        for (known, matrices) in loops {
            if known.is_disjoint(&merged.0) {
                others.push((known, matrices));
            } else {
                merged.0.extend(known);
                merged.1 *= matrices;
            }
        }
        others.push(merged);
        loops = others;
    }
    (
        loops.into_iter().map(|(_, matrices)| matrices).collect(),
        rest,
    )
}

/// The reference for a value with several closed fermion loops: every loop reduced alone, with its Lorentz indices
/// open, and only then the product. No product with two loops enters the algebra of the traces.
fn apart(value: &Atom, algebra: &AlgebraSettings) -> Result<Atom> {
    let mut alone: HashMap<Atom, Atom> = HashMap::new();
    let mut sum = Vec::new();
    let expanded = value.expand();
    let terms: Vec<Atom> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
        single => vec![single.to_owned()],
    };
    for term in terms {
        let (loops, mut product) = loops_of(&term);
        assert_eq!(loops.len(), 2, "two closed fermion loops");
        for matrices in loops {
            let reduced = match alone.get(&matrices) {
                Some(known) => known.clone(),
                None => {
                    let reduced = simplify(&matrices, algebra)?;
                    alone.insert(matrices, reduced.clone());
                    reduced
                }
            };
            product *= reduced;
        }
        sum.push(product);
    }
    Ok(Atom::add_many(sum))
}

/// `value`, the product of two closed loops as a graph writes them, through the algebra, through the two reductions of
/// a node, and through Spenso's writing in components; against [`apart`]. Every line must be right, with a
/// value that is not zero.
fn loops_are_right(lines: &[(String, Atom)]) -> Result<()> {
    // two loops with four full vertices have sixteen matrices to split
    let lorentz = direct_with(BmhvSchemeSettings {
        max_split_gammas: 1000,
        ..Default::default()
    })?;
    let algebra = algebra()?;
    let epsilon = |value: &Atom| -> Result<Atom> {
        Ok(number(value)?
            .replace(hat())
            .with(Atom::num(-2) * Atom::var(GS.dim_epsilon))
            .expand())
    };
    let direct_algebra = |value: &Atom| simplify(value, &algebra);
    let node = |value: &Atom| lorentz.after_integration(value.clone());
    let prefactor = |value: &Atom| -> Result<Atom> {
        let parts = lorentz.reduce_prefactor_unregulated(value)?;
        Ok(Atom::add_many(
            parts
                .iter()
                .map(|(structure, c)| structure * c)
                .collect::<Vec<_>>(),
        ))
    };
    let components = |value: &Atom| {
        simplify(
            &Integrated::materialize_tensor_view(value.expand().as_view())?,
            &algebra,
        )
    };
    let places: [(&str, &dyn Fn(&Atom) -> Result<Atom>); 4] = [
        ("the algebra", &direct_algebra),
        ("after_integration", &node),
        ("reduce_prefactor", &prefactor),
        ("in components", &components),
    ];
    let mut bad = 0;
    for (name, value) in lines {
        let reference = guarded(|| epsilon(&apart(value, &algebra)?))?;
        for (place, reduce) in &places {
            let clock = std::time::Instant::now();
            let outcome = match guarded(|| epsilon(&reduce(value)?)) {
                Err(error) => no_value(error),
                Ok(value) => judged(&value, &reference, &|value| short(value)),
            };
            println!(
                "TABLE | two loops, {place} | {name} | {outcome:?} | {:.1} s",
                clock.elapsed().as_secs_f64()
            );
            bad += usize::from(!matches!(
                outcome,
                Outcome::Right | Outcome::RightInComponents | Outcome::RightInOneForm
            ));
        }
    }
    assert_eq!(
        bad,
        0,
        "of {} lines at {} places",
        lines.len(),
        places.len()
    );
    Ok(())
}

/// One closed loop with a vertex for each of `bosons` and the momenta `momenta` between them, on the spinor and
/// Lorentz labels from `s`. `barred`: the vertex of the Standard Model, a barred matrix behind an embedding, with
/// `projector`; else a full matrix.
fn closed_loop(
    s: i64,
    bosons: &[i64],
    momenta: &[i64],
    barred: bool,
    projector: Option<Symbol>,
) -> Atom {
    let n = bosons.len() as i64;
    let mut product = Atom::num(1);
    for (c, (boson, momentum)) in (0..).zip(bosons.iter().zip(momenta)) {
        let [i, j, k] = [3 * c, 3 * c + 1, 3 * c + 2].map(|place| s + place);
        let next = s + 3 * ((c + 1) % n);
        product *= if barred {
            matrix(i, j, b(s + 20 + c)) * function!(BMHV.bar, f(*boson), b(s + 20 + c))
        } else {
            matrix(i, j, f(*boson))
        };
        let start = match projector {
            Some(head) => {
                product *= plain(head, j, k);
                k
            }
            None => j,
        };
        product *= matrix(start, next, f(s + 30 + c)) * q(*momentum, f(s + 30 + c));
    }
    product
}

/// Two equal loops with `n` corners: with and without `gamma5`, with barred and with full vertices, with equal and
/// with different momenta, with the bosons joined directly and through metrics. With four corners, full vertices without
/// `gamma5` are left out: 256 products of barred and hatted words for each line of the table, minutes each, and no
/// graph of the Standard Model has such a vertex.
fn loops_with_corners(n: i64, momenta: &[i64], others: &[i64]) -> Vec<(String, Atom)> {
    let bosons: Vec<i64> = (1..=n).collect();
    let far: Vec<i64> = (11..=10 + n).collect();
    let metrics = bosons
        .iter()
        .zip(&far)
        .fold(Atom::num(1), |m, (a, b)| m * g(f(*a), f(*b)));
    let mut lines = Vec::new();
    for (kind, barred, projector) in [
        ("barred vertices with P-", true, Some(AGS.projm)),
        ("barred vertices without gamma5", true, None),
        ("full vertices with P-", false, Some(AGS.projm)),
        ("full vertices without gamma5", false, None),
    ] {
        if n == 4 && !barred && projector.is_none() {
            continue;
        }
        let one = closed_loop(100, &bosons, momenta, barred, projector);
        let same = closed_loop(200, &bosons, momenta, barred, projector);
        let through = closed_loop(200, &far, momenta, barred, projector);
        let other = closed_loop(200, &bosons, others, barred, projector);
        lines.push((format!("{n} corners, {kind}, equal"), &one * same));
        lines.push((
            format!("{n} corners, {kind}, equal, through metrics"),
            &one * through * &metrics,
        ));
        lines.push((format!("{n} corners, {kind}, other momenta"), one * other));
    }
    lines
}

#[test]
fn two_equal_loops_with_two_corners() -> Result<()> {
    test_initialise()?;
    loops_are_right(&loops_with_corners(2, &[1, 2], &[3, 4]))
}

fn three_corners() -> Vec<(String, Atom)> {
    loops_with_corners(3, &[1, 2, 3], &[3, 1, 2])
}

fn four_corners() -> Vec<(String, Atom)> {
    loops_with_corners(4, &[1, 2, 1, 2], &[2, 1, 1, 2])
}

/// One test for each line of a table, so that they run side by side.
macro_rules! one_test_for_each_line {
    ($lines:ident, $all:ident; $($(#[$long:meta])* $name:ident: $line:expr;)*) => {
        #[test]
        fn $all() -> Result<()> {
            test_initialise()?;
            assert!((0..$lines().len()).eq([$($line),*]));
            Ok(())
        }
        $(#[test]
        $(#[$long])*
        fn $name() -> Result<()> {
            test_initialise()?;
            loops_are_right(&$lines()[$line..=$line])
        })*
    };
}

one_test_for_each_line! {
    three_corners, every_line_of_three_corners_has_its_test;
    three_corners_barred_chiral_equal: 0;
    three_corners_barred_chiral_through_metrics: 1;
    three_corners_barred_chiral_other_momenta: 2;
    three_corners_barred_equal: 3;
    three_corners_barred_through_metrics: 4;
    three_corners_barred_other_momenta: 5;
    three_corners_full_chiral_equal: 6;
    three_corners_full_chiral_through_metrics: 7;
    three_corners_full_chiral_other_momenta: 8;
    #[ignore = "long: about 65 s of one processor"]
    three_corners_full_equal: 9;
    #[ignore = "long: about 75 s of one processor"]
    three_corners_full_through_metrics: 10;
    three_corners_full_other_momenta: 11;
}

one_test_for_each_line! {
    four_corners, every_line_of_four_corners_has_its_test;
    #[ignore = "long: about 360 s of one processor"]
    four_corners_barred_chiral_equal: 0;
    #[ignore = "long: about 70 s of one processor"]
    four_corners_barred_chiral_through_metrics: 1;
    #[ignore = "long: about 70 s of one processor"]
    four_corners_barred_chiral_other_momenta: 2;
    #[ignore = "long: about 115 s of one processor"]
    four_corners_barred_equal: 3;
    #[ignore = "long: about 150 s of one processor"]
    four_corners_barred_through_metrics: 4;
    #[ignore = "long: about 105 s of one processor"]
    four_corners_barred_other_momenta: 5;
    #[ignore = "long: about 385 s of one processor"]
    four_corners_full_chiral_equal: 6;
    #[ignore = "long: about 680 s of one processor"]
    four_corners_full_chiral_through_metrics: 7;
    #[ignore = "long: about 375 s of one processor"]
    four_corners_full_chiral_other_momenta: 8;
}

/// A text of a graph file in the notation of these tests: `d` a symbol, the loop momenta vectors like the momenta of the
/// lines, the two external vectors joined.
fn of_a_file(text: &str) -> Result<Atom> {
    let mut value = Atom::num(1);
    for line in text.lines().filter(|line| !line.trim().is_empty()) {
        value *= Atom::parse(line, "index_squares_tests", Default::default())
            .map_err(|error| eyre!("{error}"))?;
    }
    let regular = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
    let model = Atom::var(symbol!("UFO::d"));
    let momentum = symbol!("vakint::k");
    let value = value.replace_map(|part, _, out| {
        let AtomView::Fun(f) = part else { return };
        if f.get_symbol() == Minkowski::selfless_symbol()
            && (f.get(0) == regular.as_view() || f.get(0) == model.as_view())
        {
            **out = slot(Atom::var(GS.dim), &f.get(1).to_owned());
        }
    });
    let value = value.replace_map(|part, _, out| {
        if let AtomView::Fun(f) = part
            && f.get_symbol() == momentum
        {
            **out = function!(GS.emr_mom, f.get(0), f.get(1));
        }
    });
    let ends = [0, 1].map(|n| slot(Atom::var(GS.dim), &function!(GS.hedgeaind, n, 1)));
    let open = |end: &Atom| value.contains(end);
    Ok(if ends.iter().all(open) {
        let [left, right] = &ends;
        &value * g(left.clone(), right.clone())
    } else {
        value
    })
}

/// The rules of a graph of three loops with two equal closed loops, one rule a line as a graph file has them, multiplied:
/// with the momenta of the graph's own lines, and with the momenta of the second loop set to those of the first, so that
/// both words are the same. The graphs belong to an invented model with a fermion, two vectors and a scalar.
macro_rules! rules {
    ($name:literal, $pairs:expr) => {
        (
            $name,
            include_str!(concat!(
                "../../tests/resources/uv_bmhv/two_equal_loops/",
                $name,
                ".txt"
            )),
            $pairs.to_vec(),
        )
    };
}

fn loops_of_files(graphs: Vec<(&str, &str, Vec<(i64, i64)>)>) -> Result<()> {
    test_initialise()?;
    let mut lines = Vec::new();
    for (name, text, pairs) in graphs {
        let value = of_a_file(text)?;
        let equal = value.replace_map(|part, _, out| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == GS.emr_mom
                && let Ok(n) = i64::try_from(f.get(0))
                && let Some((_, first)) = pairs.iter().find(|(second, _)| *second == n)
            {
                **out = function!(GS.emr_mom, *first, f.get(1));
            }
        });
        lines.push((format!("{name}, the momenta of its lines"), value));
        lines.push((format!("{name}, equal momenta"), equal));
    }
    loops_are_right(&lines)
}

#[test]
fn two_equal_triangles_in_the_texts_of_graphs() -> Result<()> {
    loops_of_files(vec![
        rules!("triangles_1", [(6, 2), (7, 3), (9, 5)]),
        rules!("triangles_2", [(4, 3), (6, 8), (9, 2)]),
        rules!("triangles_3", [(8, 4), (6, 2), (5, 7)]),
        rules!("triangles_4", [(9, 2), (8, 7), (3, 4)]),
        rules!("triangles_5", [(4, 3), (7, 2), (6, 8)]),
    ])
}

#[test]
fn two_equal_self_energies_in_the_text_of_a_graph() -> Result<()> {
    loops_of_files(vec![rules!("self_energies", [(8, 3), (6, 4)])])
}

#[test]
fn two_equal_boxes_in_the_texts_of_graphs() -> Result<()> {
    loops_of_files(vec![
        rules!("boxes_1", [(9, 5), (12, 4), (11, 8), (6, 10)]),
        rules!("boxes_2", [(10, 4), (11, 7), (8, 5), (12, 9)]),
    ])
}

/// What a node of such a graph holds before the tensor reduction: the names of the parser on the matrices, one numerator
/// with both loops.
#[test]
fn two_equal_loops_in_the_text_of_a_node() -> Result<()> {
    test_initialise()?;
    let node = |name: &str, text| -> Result<_> { Ok((name.to_owned(), of_a_file(text)?)) };
    loops_are_right(&[
        node(
            "node_1",
            include_str!("../../tests/resources/uv_bmhv/two_equal_loops/node_1.txt"),
        )?,
        node(
            "node_2",
            include_str!("../../tests/resources/uv_bmhv/two_equal_loops/node_2.txt"),
        )?,
    ])
}

/// Two Levi-Civita tensors without a common slot, each argument twice a vector of the space of `slot`.
fn epsilons_of_multiples(slot: &Atom) -> Atom {
    let twice = |n: i64| q(n, slot.clone()) * 2;
    epsilon([1, 2, 3, 4].map(twice)) * epsilon([5, 6, 7, 8].map(twice))
}

/// Conditions 1 and 2 (`idenso::watch`, `external_space`): the line of a graph says how often each was asked in it.
#[test]
fn the_two_conditions_are_counted_for_each_evaluation() -> Result<()> {
    test_initialise()?;
    let algebra = algebra()?;
    for round in 0..2 {
        let watch = Watch::start("conditions");
        let asked = |name: &str| watch.asked_since_start().get(name).copied();
        assert_eq!(asked(idenso::watch::BARRED), Some(0), "{round}");
        assert_eq!(asked(crate::uv::external_space::HATTED), Some(0), "{round}");
        assert_eq!(asked(crate::uv::external_space::INSIDE), Some(0), "{round}");
        let square = epsilon([1, 2, 3, 4].map(b)).pow(Atom::num(2));
        assert_eq!(simplify(&square, &algebra)?, Atom::num(24), "{round}");
        assert_eq!(asked(idenso::watch::BARRED), Some(1), "{round}");
        idenso::watch::hold(crate::uv::external_space::HATTED, Ok(()));
        assert_eq!(asked(crate::uv::external_space::HATTED), Some(1), "{round}");
    }
    Ok(())
}

/// Run by the tests below, in a process of its own: `SPACE ARGUMENTS PLACE`.
#[test]
#[ignore = "ends its process"]
fn two_epsilons_of_multiples_child() {
    test_initialise().unwrap();
    let Ok(case) = std::env::var("INDEX_SQUARES_CHILD") else {
        return;
    };
    let [space, arguments, place] = case.split(' ').collect::<Vec<_>>()[..] else {
        panic!("{case}")
    };
    let slot = compact(match space {
        "full" => Atom::var(GS.dim),
        "barred" => Atom::num(4),
        "hatted" => Atom::var(hat()),
        _ => panic!("{case}"),
    });
    let pair = match arguments {
        "multiples" => epsilons_of_multiples(&slot),
        "sums" => {
            let sum = |n: i64| q(n, slot.clone()) + q(n + 8, slot.clone());
            epsilon([1, 2, 3, 4].map(sum)) * epsilon([5, 6, 7, 8].map(sum))
        }
        _ => panic!("{case}"),
    };
    let lorentz = direct().unwrap();
    let value = match place {
        "algebra" => simplify(&pair, &algebra().unwrap()).unwrap(),
        "after_integration" => lorentz.after_integration(pair).unwrap(),
        _ => panic!("{case}"),
    };
    println!("VALUE {}", value.to_canonical_string());
}

fn two_epsilons_child(case: &str) -> (Option<i32>, String, String) {
    let child = std::process::Command::new(std::env::current_exe().unwrap())
        .args(["--ignored", "--exact", "--nocapture"])
        .arg("uv::index_squares_tests::two_epsilons_of_multiples_child")
        .env("INDEX_SQUARES_CHILD", case)
        .output()
        .unwrap();
    let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
    (
        child.status.code(),
        text(&child.stdout),
        text(&child.stderr),
    )
}

/// The pair counter end to end: two Levi-Civita tensors without a common slot,
/// all eight arguments dressed and hatted, sent through the algebra and through the step behind the integration. The
/// scheme's zero for a hatted vector does not see them, the pair rule takes the pair, and condition 1 has to fire. Eight
/// barred sums, or multiples, give a value.
#[test]
fn two_epsilons_with_eight_dressed_hatted_arguments_end_the_process() {
    for arguments in ["multiples", "sums"] {
        for place in ["algebra", "after_integration"] {
            let (code, value, said) = two_epsilons_child(&format!("hatted {arguments} {place}"));
            println!("pair | hatted {arguments} {place} | {code:?} | {said}");
            let (barred, right, _) = two_epsilons_child(&format!("barred {arguments} {place}"));
            println!("pair | barred {arguments} {place} | {barred:?}");
            assert_eq!((code, barred), (Some(86), Some(0)), "{arguments} {place}");
            let name = format!("STOPPED BY NAME: {}", idenso::watch::BARRED);
            assert!(said.contains(&name) && !value.contains("VALUE"));
            assert!(right.contains("VALUE") && !right.contains("VALUE 0"));
        }
    }
}

/// The case in which a rule of the algebra gives a wrong value (two Levi-Civita tensors without a common slot, all
/// eight arguments multiples of full vectors) ends the process by name with return code 86; with barred vectors it is
/// evaluated.
#[test]
fn two_epsilons_of_multiples_of_full_vectors_end_the_process() {
    let (code, value, said) = two_epsilons_child("full multiples algebra");
    println!("full: {code:?}; {said}");
    assert_eq!(code, Some(86));
    assert!(said.contains(&format!("STOPPED BY NAME: {}", idenso::watch::BARRED)));
    assert!(!value.contains("VALUE"));
    let (code, value, _) = two_epsilons_child("barred multiples algebra");
    println!("barred: {code:?}");
    assert_eq!(code, Some(0));
    assert!(value.contains("VALUE"));
}

/// The forms of hand-written input that the manual names (`docs/architecture/uv-renormalization.typ`, "Written forms that
/// need care in the BMHV scheme"), by its numbers. A text of the first list has the value of the same text with a name
/// for every sum. A text of the second is refused, with these words. A text of form 5 with two Levi-Civita tensors ends
/// the process by name. No text gets another value.
#[test]
fn the_seven_forms_of_the_manual_are_right_or_refused() -> Result<()> {
    type Place<'a> = &'a dyn Fn(&Atom) -> Result<Atom>;
    test_initialise()?;
    let (lorentz, settings) = (direct()?, algebra()?);
    let local = lorentz.local_algebra();
    let group = blocks::ColourGroup::su(3).map_err(|error| eyre!("{error:?}"))?;
    let node: Place<'_> = &|value| lorentz.after_integration(value.clone());
    let keys: Place<'_> = &|value| {
        let keys = lorentz.canonical_keys(&BTreeMap::from([((0, 0), value.clone())]))?;
        Ok(Atom::add_many(keys.into_values().collect::<Vec<_>>()))
    };
    let projection: Place<'_> = &|value| lorentz.projected_raw(value);
    let idenso: Place<'_> = &|value| simplify(value, &settings);
    let taylor: Place<'_> = &|value| local_4d::taylor_at_unit_scale(value, &local, 0);
    let colour: Place<'_> = &|value| Ok(blocks::colour_in_basis(value, group)?.0);

    let x = Atom::var(symbol!("index_squares_tests::x"));
    let t = Atom::var(GS.rescale);
    // `Q_i.Q_{i+1}` over one name, and with a number beside it
    let pair = |i: i64, at: &Atom| q(i, at.clone()) * q(i + 1, at.clone());
    let sum = |i: i64, at: &Atom| pair(i, at) + &x;
    let trace_of = |i: i64, at: &Atom| {
        tr(vec![
            letter(at.clone()),
            letter(qb(i)),
            letter(at.clone()),
            letter(qb(i + 1)),
        ])
    };
    let word = |at: Atom| tr(vec![letter(at), letter(qb(1))]);
    // zero once it is multiplied out
    let s = Atom::var(symbol!("index_squares_tests::s"));
    let zero = &s * (&s + 1) - s.pow(2) - &s;
    // Idenso leaves a tensor with such a coefficient as it is written; a number for `s` lets it go on
    let idenso_at: Place<'_> = &|value| {
        let left = simplify(value, &settings)?;
        simplify(&left.replace(s.clone()).with(Atom::num(3)), &settings)
    };
    let levi = |last: Atom| epsilon([b(1), b(2), b(3), last]);
    let (alone, other_space, same_space) = (
        levi(qb(1)).pow(2),
        levi(qf(1) + &zero * qb(2)).pow(2),
        levi(qb(1) + &zero * qb(2)).pow(2),
    );

    let mut others = Vec::new();
    let values: [(&str, Place<'_>, Atom, Atom); 7] = [
        (
            "1, the square of a trace",
            node,
            word(f(1)).pow(2),
            word(f(1)) * word(f(2)) * g(f(1), f(2)),
        ),
        (
            "1, the square of a sum that holds a scalar product in index form",
            node,
            sum(1, &b(1)).pow(2),
            sum(1, &b(1)) * sum(1, &b(2)),
        ),
        (
            "3, one name closed in d and closed in four dimensions",
            node,
            pair(1, &f(1)) * pair(3, &b(1)),
            pair(1, &f(1)) * pair(3, &b(2)),
        ),
        (
            "3, the same in a trace",
            node,
            trace_of(1, &f(1)) * pair(3, &b(1)),
            trace_of(1, &f(1)) * pair(3, &b(2)),
        ),
        (
            "6, a hidden zero before a vector of the same space",
            node,
            same_space.clone(),
            alone.clone(),
        ),
        ("6, the same in the keys", keys, same_space.clone(), alone.clone()),
        (
            "6, the same in Idenso, with a number for the symbol",
            idenso_at,
            same_space.clone(),
            alone,
        ),
    ];
    for (form, place, text, reference) in &values {
        let outcome = compare_epsilon(place, text, reference);
        println!("FORM | {form} | {outcome:?}");
        if !matches!(
            outcome,
            Outcome::Right | Outcome::RightInComponents | Outcome::RightInOneForm
        ) {
            others.push(format!("{form}: {outcome:?}"));
        }
    }

    let left = simplify(&same_space, &settings)?;
    println!("FORM | 6, the same in Idenso, without it | {left}");
    if !left.contains_symbol(*EPSILON_SYMBOL) {
        others.push(format!("6, Idenso no longer leaves the tensor: {left}"));
    }

    // 5, the square of a metric in the projection: the number of its space, beside an open vector
    let open_vector = q(3, b(9));
    for (square, number) in [
        (g(f(1), f(2)).pow(2), Atom::var(GS.dim)),
        (g(h(1), h(2)).pow(2), Atom::var(hat())),
        (g(b(1), b(2)).pow(2), Atom::num(4)),
    ] {
        let value = guarded(|| projection(&(&square * &open_vector)));
        let right = (&number * projection(&open_vector)?).expand();
        println!("FORM | 5, the square of a metric | {number} | {value:?}");
        if right.is_zero() || !value.as_ref().is_ok_and(|value| *value == right) {
            others.push(format!("5, {square}: {value:?} instead of {right}"));
        }
    }

    let more_than_two = "occurs on more than two compatible tensor ports";
    let ports = "requires equal representation ports or contracted vectors";
    let squares = q(1, f(1)).pow(2) * q(2, f(1)).pow(2);
    let cancels = sum(1, &f(1)).pow(2) - &squares - &x * 2 * pair(1, &f(1)) - x.pow(2);
    let slot = |a: &Atom| function!(symbol!("spenso::cof"), 3, a);
    let generator = |n: i64, i: &Atom, j: &Atom| {
        let adjoint = function!(symbol!("spenso::coad"), 8, label(n));
        function!(
            CS.t,
            adjoint,
            slot(i),
            function!(AIND_SYMBOLS.dind, slot(j))
        )
    };
    let d_ = |n: usize| Atom::from(AbstractIndex::Dummy(n));
    let closed = |[a, b, c]: [usize; 3]| {
        let [a, b, c] = [d_(a), d_(b), d_(c)];
        generator(1, &a, &b) * generator(2, &b, &c) * generator(3, &c, &a)
    };
    let open = |n: usize| generator(1, &d_(n), &label(7)) * generator(2, &label(7), &label(9));
    let refusals: [(&str, Place<'_>, Atom, &str); 18] = [
        (
            "1, the square of a scalar product in index form",
            node,
            pair(1, &b(1)).pow(2),
            more_than_two,
        ),
        (
            "2, one name in two factors",
            node,
            pair(1, &b(1)) * pair(3, &b(1)),
            more_than_two,
        ),
        (
            "2, one name in two traces",
            node,
            trace_of(1, &b(1)) * trace_of(3, &b(1)),
            more_than_two,
        ),
        (
            "2, one name twice in one trace",
            node,
            tr([b(1), qb(1), b(1), b(1), qb(2), b(1)].map(letter).to_vec()),
            more_than_two,
        ),
        (
            "2, one name in two sums that are multiplied",
            node,
            sum(1, &b(1)) * sum(3, &b(1)),
            more_than_two,
        ),
        (
            "3, one name open in d and in four dimensions",
            node,
            q(1, f(1)) * q(2, b(1)),
            "open in two spaces",
        ),
        (
            "3, the same in the keys",
            keys,
            q(1, f(1)) * q(2, b(1)),
            "open in two spaces",
        ),
        (
            "3, one name open in d and in the hatted space",
            node,
            q(1, f(1)) * q(2, h(1)),
            "open in two spaces",
        ),
        (
            "3, the same in the keys",
            keys,
            q(1, f(1)) * q(2, h(1)),
            "open in two spaces",
        ),
        (
            "3, one name barred and hatted, in the keys",
            keys,
            function!(BMHV.bar, f(2), b(1)) * q(1, h(1)),
            "written_blocks",
        ),
        (
            "4, a rule whose terms cancel, in the Taylor step",
            taylor,
            cancels / &t,
            more_than_two,
        ),
        (
            "6, a hidden zero before a vector of another space",
            node,
            other_space.clone(),
            ports,
        ),
        (
            "6, the same in the keys",
            keys,
            other_space.clone(),
            "component_in_two_spaces",
        ),
        (
            "6, the same in the projection",
            projection,
            other_space.clone(),
            ports,
        ),
        ("6, the same in Idenso", idenso, other_space, ports),
        (
            "7, summed colour labels with names of the basis",
            colour,
            closed([9501, 9502, 9503]),
            "colour projection",
        ),
        (
            "7, an open colour label with the inner name of the basis",
            colour,
            open(9001),
            "colour projection",
        ),
        (
            "7, an open colour label with a name of the projection",
            colour,
            open(9501),
            "colour projection",
        ),
    ];
    for (form, place, text, words) in &refusals {
        let outcome = guarded(|| place(text)).map(|value| short(&value));
        println!("FORM | {form} | {outcome:?}");
        match outcome {
            Err(error) if refusal(&error).is_some_and(|text| text.contains(words)) => {}
            other => others.push(format!("{form}: {other:?}")),
        }
    }

    // 4, in the power counting: a triangle with such a rule
    let stop = super::degree_tests::degree_of_one_name_for_two_sums()?;
    println!("FORM | 4, in the power counting | {}", short(&stop));
    if !stop.starts_with("REFUSED [OneNameForTwoSums]") {
        others.push(format!("4, in the power counting: {stop}"));
    }
    // 5, two Levi-Civita tensors whose eight arguments are all sums or multiples
    for case in ["full sums", "full multiples", "hatted sums", "hatted multiples"] {
        let (code, value, said) = two_epsilons_child(&format!("{case} algebra"));
        println!("FORM | 5, two Levi-Civita tensors, {case} | {code:?}");
        let name = format!("STOPPED BY NAME: {}", idenso::watch::BARRED);
        if code != Some(86) || !said.contains(&name) || value.contains("VALUE") {
            others.push(format!("5, {case}: {code:?} {value} {said}"));
        }
    }
    assert!(others.is_empty(), "{}", others.join("\n"));
    Ok(())
}

/// Form 7 of the manual: the writer of the keys gives the names `d_N` of a term new numbers. An open index with such a
/// name is refused by name: alone, beside another open index, and in one term of a sum. An open index with another name
/// stays, and the full vector on it is split into its barred and its hatted part. The name `d_5` of a graph file is such
/// another name, also beside a summed index that prints the same.
#[test]
fn an_open_index_named_as_a_summed_one_is_refused_by_the_key_writer() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let d_ = |n: usize| Atom::from(AbstractIndex::Dummy(n));
    let vector = |n: i64, name: &Atom| q(n, slot(Atom::var(GS.dim), name));
    let key = |text: Atom| -> Result<Atom> {
        let keys = lorentz.canonical_keys(&BTreeMap::from([((0, 0), text)]))?;
        Ok(Atom::add_many(keys.into_values().collect::<Vec<_>>()))
    };
    let own = key(vector(1, &label(5)))?;
    let parts = [blocks::qbar_symbol(), blocks::qhat_symbol()];
    assert!(own.contains(label(5)), "{own}");
    assert!(parts.iter().all(|part| own.contains_symbol(*part)), "{own}");
    for (text, name) in [
        (vector(1, &d_(5)), "d_5"),
        (vector(1, &d_(0)), "d_0"),
        (vector(1, &d_(5)) * vector(2, &label(5)), "d_5"),
        (vector(1, &d_(5)) + vector(2, &d_(5)), "d_5"),
    ] {
        let error = guarded(|| key(text.clone())).expect_err("an open index with a name of the program");
        let refused = error.chain().find_map(|cause| match cause.downcast_ref::<LorentzError>() {
            Some(LorentzError::OpenIndexNamedAsSummed { index, .. }) => Some(index.clone()),
            _ => None,
        });
        assert_eq!(refused.as_deref(), Some(name), "{text}: {error:#}");
    }
    // the same names, summed: written with the first free number
    let summed = key(vector(1, &d_(5)) * vector(2, &d_(5)))?;
    let other = key(vector(1, &label(5)) * vector(2, &label(5)))?;
    assert_eq!(summed, other);
    // as the reader of a graph file reads the text `d_5` and `d_0`
    let [five, zero] = ["\"d_5\"", "\"d_0\""].map(|text| Atom::strip_from(text).unwrap());
    assert!(five != d_(5) && zero != d_(0));
    let renamed = |text: &Atom, name: &Atom| text.replace(label(5)).with(name.clone());
    assert_eq!(key(vector(1, &five))?, renamed(&own, &five));
    let pair = vector(2, &d_(0)) * vector(3, &d_(0));
    let beside = key(vector(1, &label(5)) * &pair)?;
    assert_eq!(key(vector(1, &zero) * &pair)?, renamed(&beside, &zero));
    Ok(())
}

/// The names are counted in each representation: one name that is open on a Lorentz slot and on a colour slot is refused,
/// by the writer and by its last step alone. A name that is summed in both has one number for both. The dimension of a slot
/// makes no difference, and a dual slot belongs to its representation.
#[test]
fn one_open_name_in_two_representations_is_refused_by_the_key_writer() -> Result<()> {
    test_initialise()?;
    let lorentz = direct_with_colour()?;
    let key = |text: Atom| -> Result<Atom> {
        let keys = lorentz.canonical_keys(&BTreeMap::from([((0, 0), text)]))?;
        Ok(Atom::add_many(keys.into_values().collect::<Vec<_>>()))
    };
    let d_ = |n: usize| Atom::from(AbstractIndex::Dummy(n));
    let full = |name: &Atom| slot(Atom::var(GS.dim), name);
    let barred = |name: &Atom| slot(Atom::num(4), name);
    let adjoint = |name: &Atom| function!(symbol!("spenso::coad"), 8, name);
    let fundamental = |name: &Atom| function!(symbol!("spenso::cof"), 3, name);
    let dual = |name: &Atom| function!(AIND_SYMBOLS.dind, fundamental(name));
    let spinor = |name: &Atom| function!(symbol!("spenso::bis"), 4, name);
    let delta = |a: &Atom, b: &Atom| function!(ETS.metric, adjoint(a), adjoint(b));

    // one name for the Lorentz and the colour index of one leg, as the program writes the legs of a graph
    let leg = |name: &Atom| q(1, full(name)) * delta(name, &label(9));
    let own = key(leg(&label(5)))?;
    for part in [blocks::qbar_symbol(), blocks::qhat_symbol()] {
        assert!(own.contains_symbol(part), "{own}");
    }
    let error = guarded(|| key(leg(&d_(5)))).expect_err("one open name in two representations");
    let refused = error
        .chain()
        .find_map(|cause| match cause.downcast_ref::<LorentzError>() {
            Some(LorentzError::OpenIndexNamedAsSummed { index, .. }) => Some(index.as_str()),
            _ => None,
        });
    assert_eq!(refused, Some("d_5"), "{error:#}");
    // summed in both it is the text with two names
    let sums = |lorentz: &Atom, colour: &Atom| {
        let vectors = q(1, full(lorentz)) * q(2, full(lorentz));
        vectors * delta(colour, &label(8)) * delta(colour, &label(9))
    };
    assert_eq!(key(sums(&d_(5), &d_(5)))?, key(sums(&label(5), &label(6)))?);

    let on = |slots: &[Atom]| {
        let factor = |slot: &Atom| function!(symbol!("index_squares_tests::h"), slot);
        slots
            .iter()
            .map(factor)
            .fold(Atom::num(1), |all, one| all * one)
    };
    let (five, seven) = (&d_(5), &d_(7));
    for open in [
        [full(five), adjoint(five)],
        [full(five), spinor(five)],
        [adjoint(five), fundamental(five)],
    ] {
        let text = on(&open);
        let written = blocks::compact_summed_labels(&text);
        assert!(
            matches!(&written, Err(LorentzError::OpenIndexNamedAsSummed { index, .. }) if index == "d_5"),
            "{text}: {written:?}"
        );
    }
    let (zero, one) = (&d_(0), &d_(1));
    for (text, written) in [
        (
            on(&[full(five), barred(five)]),
            on(&[full(zero), barred(zero)]),
        ),
        (
            on(&[fundamental(five), dual(five)]),
            on(&[fundamental(zero), dual(zero)]),
        ),
        (
            on(&[full(five), barred(five), adjoint(five), adjoint(five)]),
            on(&[full(zero), barred(zero), adjoint(zero), adjoint(zero)]),
        ),
        (
            on(&[full(five), full(five), adjoint(seven), adjoint(seven)]),
            on(&[full(zero), full(zero), adjoint(one), adjoint(one)]),
        ),
    ] {
        assert_eq!(blocks::compact_summed_labels(&text)?, written, "{text}");
    }
    Ok(())
}
