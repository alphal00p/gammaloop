//! Texts for the steps between the start of the algebra and the split, and one planted case each for the counter at the
//! end of `plan_reduction` and in `rewrite_expression`. Each text with the name in question and, beside it, the same
//! text with a name of its own. Everything is printed; asserted is that a text with names of its own has the value by
//! hand, where there is one. `six_texts_with_one_name_twice` also asserts that no way through the program gives another
//! value, and what the projection gives or refuses.

use std::{
    collections::BTreeMap,
    panic::{AssertUnwindSafe, catch_unwind},
};

use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
    trace,
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder},
    function, symbol,
};

use super::*;
use crate::{
    dirac::{AGS, GammaScheme, GammaSimplifySettings},
    representations::Bispinor,
    tensor::{AlgebraSettings, SymbolicTensor},
    test_support::test_initialize,
};

/// The counters: place and kind, number.
fn counts() -> BTreeMap<String, u64> {
    use crate::index_watch::word_powers::counted;
    [
        "sums at the start of the algebra",
        "sums at the end of plan_reduction",
        "tensor_rule_pass",
        "rewrite_expression",
        "the planner's contraction of a sum",
        "split_full_partners",
    ]
    .into_iter()
    .flat_map(|place| {
        counted(place)
            .into_iter()
            .map(move |(kind, times)| (format!("{place}: {kind}"), times))
    })
    .collect()
}

fn prepare() {
    crate::index_watch::word_powers::count_here();
}

fn rewriting_alone(value: Atom) -> Atom {
    GammaSimplifySettings::default().rewriting_for_a_test(value)
}

/// What the detectors found on the way.
fn watched<T>(run: impl FnOnce() -> T) -> (T, Option<String>) {
    let outer = crate::index_watch::start();
    let value = run();
    let found = crate::index_watch::stop(outer).found;
    let found = found.map(|found| {
        format!(
            "{} stands {} times at {}",
            found.slot, found.times, found.place
        )
    });
    (value, found)
}

type Outcome<T> = Result<T, String>;

fn guarded<T>(run: impl FnOnce() -> Outcome<T>) -> Outcome<T> {
    catch_unwind(AssertUnwindSafe(run)).unwrap_or_else(|cause| {
        Err(cause
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| cause.downcast_ref::<&str>().map(|text| (*text).to_owned()))
            .unwrap_or_else(|| "a panic".to_owned()))
    })
}

fn text(error: impl std::fmt::Display) -> String {
    error.to_string().replace('\n', " ")
}

/// One name of the index `n` in `space`.
fn slot(spaces: &BmhvSpaces, space: LorentzSpace, n: i64) -> Atom {
    let name = Atom::var(symbol!(&format!("steps_between_tests::x{n}")));
    Minkowski {}.to_symbolic([spaces.dimension(space), name])
}

/// What one call of the algebra gives, as it is.
fn first_call(spaces: &BmhvSpaces, value: &Atom) -> Outcome<Atom> {
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(*spaces))),
        epsilon: true,
        ..Default::default()
    };
    Ok(SymbolicTensor::infer(value.clone())
        .map_err(|error| format!("at the entrance: {}", text(error)))?
        .simplify_algebra(&settings)
        .map_err(|error| format!("by the algebra: {}", text(error)))?
        .into_expression())
}

/// The algebra once on the text as it is written, then on the result until nothing changes; `d = 4 + dh`.
fn value_of(spaces: &BmhvSpaces, value: &Atom) -> Outcome<Atom> {
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(*spaces))),
        epsilon: true,
        ..Default::default()
    };
    let once = |value: &Atom| -> Outcome<Atom> {
        Ok(SymbolicTensor::infer(value.clone())
            .map_err(text)?
            .simplify_algebra(&settings)
            .map_err(text)?
            .to_dots()
            .map_err(text)?
            .into_expression())
    };
    let mut value = once(value)?.expand();
    for _ in 0..8 {
        let next = once(&value)?.expand();
        if next == value {
            break;
        }
        value = next;
    }
    Ok(in_one_notation(spaces, &value))
}

fn in_one_notation(spaces: &BmhvSpaces, value: &Atom) -> Atom {
    let head = Minkowski {}.to_symbolic([Atom::num(4)]);
    let head = head.get_symbol();
    let full = spaces.dimension(LorentzSpace::Full);
    value
        .replace_map(|part, _, out| match part {
            AtomView::Fun(f) if Some(f.get_symbol()) == head => **out = part.to_owned(),
            part if part == full.as_view() => {
                **out = Atom::num(4) + spaces.dimension(LorentzSpace::Hat);
            }
            _ => {}
        })
        .expand()
}

/// A value in scalar products and epsilons of four-dimensional vectors, written out in components, where an identity
/// between products of them, as that of Schouten, holds term by term. The metric is taken as positive: such an identity
/// does not depend on the signature, and an epsilon is then the determinant, with `eps.eps = +24` as the algebra has it.
/// `None` if anything else stands in the value.
fn in_components(value: &Atom) -> Option<Atom> {
    let four = Minkowski {}.to_symbolic([Atom::num(4)]);
    let name = |vector: AtomView<'_>| match vector {
        AtomView::Fun(f) if f.get_nargs() == 1 && f.get(0) == four.as_view() => {
            Some(f.get_symbol().get_stripped_name().to_owned())
        }
        _ => None,
    };
    let part = |name: &str, i: usize| {
        Atom::var(symbol!(&format!(
            "steps_between_tests::component_{name}_{i}"
        )))
    };
    let other = std::cell::Cell::new(false);
    let written = value.replace_map(|view, _, out| {
        let AtomView::Fun(f) = view else { return };
        let vectors: Option<Vec<_>> = f.iter().map(name).collect();
        let head = f.get_symbol();
        match vectors.as_deref() {
            Some([left, right]) if head == SPENSO_TAG.dot => {
                **out = (0..4).fold(Atom::new(), |sum, i| sum + part(left, i) * part(right, i));
            }
            Some(rows) if head == *EPSILON_SYMBOL && rows.len() == 4 => {
                **out = determinant(&|row, column| part(&rows[row], column));
            }
            _ => other.set(true),
        }
    });
    (!other.get()).then(|| written.expand())
}

/// The determinant of four rows and columns.
fn determinant(entry: &dyn Fn(usize, usize) -> Atom) -> Atom {
    let mut sum = Atom::new();
    for a in 0..4 {
        for b in (0..4).filter(|b| *b != a) {
            for c in (0..4).filter(|c| ![a, b].contains(c)) {
                let d = 6 - a - b - c;
                let row = [a, b, c, d];
                let crossed = (0..4)
                    .flat_map(|i| (i + 1..4).map(move |j| (i, j)))
                    .filter(|(i, j)| row[*i] > row[*j])
                    .count();
                let sign = Atom::num(if crossed % 2 == 0 { 1 } else { -1 });
                sum += row
                    .iter()
                    .enumerate()
                    .fold(sign, |product, (i, j)| product * entry(i, *j));
            }
        }
    }
    sum
}

/// Two values that are not one text: whether they are one polynomial in the components.
fn equal_in_components(a: &Atom, b: &Atom) -> bool {
    in_components(a).is_some_and(|a| in_components(b) == Some(a))
}

fn report(
    name: &str,
    form: &str,
    by_hand: Option<&Atom>,
    run: impl FnOnce() -> Outcome<Atom>,
) -> (Option<bool>, Option<Atom>) {
    let before = counts();
    let (found, seen) = watched(|| guarded(run));
    let equal = by_hand.map(|by_hand| found.as_ref().is_ok_and(|found| found == by_hand));
    let other_form = equal == Some(false)
        && by_hand.is_some_and(|by_hand| {
            found
                .as_ref()
                .is_ok_and(|found| equal_in_components(found, by_hand))
        });
    println!(
        "STEP | {name} | {form} | {} | {} | by hand {} | detector: {}",
        match equal {
            Some(true) => "equal",
            Some(false) if other_form => "equal in components",
            Some(false) if found.is_err() => "refused",
            Some(false) => "DIFFERENT",
            None => "not compared",
        },
        match &found {
            Ok(found) => found.to_string(),
            Err(why) => format!("refused: {why}"),
        },
        by_hand.map_or_else(|| "none".to_owned(), ToString::to_string),
        seen.unwrap_or_else(|| "silent".to_owned()),
    );
    for (kind, times) in counts() {
        let new = times - before.get(&kind).copied().unwrap_or(0);
        if new > 0 && !kind.contains(" | ") {
            println!("STEP COUNT | {name} | {form} | {kind} | {new}");
        }
    }
    (equal.map(|equal| equal || other_form), found.ok())
}

/// Whether two values are one up to the names of summed indices.
fn one_up_to_names(a: Option<Atom>, b: Option<Atom>) -> String {
    let (Some(a), Some(b)) = (a, b) else {
        return "one of them is refused".to_owned();
    };
    let canonical = |value: &Atom| -> Outcome<Atom> {
        Ok(SymbolicTensor::infer(value.clone())
            .map_err(text)?
            .canonize()
            .map_err(text)?
            .into_expression()
            .expand())
    };
    match guarded(|| Ok((canonical(&a)?, canonical(&b)?))) {
        Ok((a, b)) if a == b => "one value up to names".to_owned(),
        Ok((a, b)) => format!("TWO VALUES: {a} AND {b}"),
        Err(why) => format!("not compared: {why}"),
    }
}

#[test]
fn the_steps_between() {
    test_initialize();
    prepare();
    use LorentzSpace::{Bar, Full, Hat};
    let spaces = BmhvSpaces::new(
        symbol!("steps_between_tests::d"),
        symbol!("steps_between_tests::dh"),
    )
    .unwrap();
    let at = |space, n| slot(&spaces, space, n);
    let compact = |space| Minkowski {}.to_symbolic([spaces.dimension(space)]);
    let vector = |name: &str, slot: Atom| {
        function!(
            SPENSO_TAG.rank_one_tensor_symbol(&format!("steps_between_tests::{name}")),
            slot
        )
    };
    let tensor = |name: &str, slots: &[Atom]| {
        FunctionBuilder::new(SPENSO_TAG.tensor_symbol(&format!("steps_between_tests::{name}")))
            .add_args(slots)
            .finish()
    };
    let spin = |n: i64| {
        let name = Atom::var(symbol!(&format!("steps_between_tests::i{n}")));
        Bispinor {}.to_symbolic([Atom::num(4), name])
    };
    let (start, end) = (
        Atom::var(SPENSO_TAG.chain_in),
        Atom::var(SPENSO_TAG.chain_out),
    );
    let gamma = |argument: Atom| function!(AGS.gamma, &start, &end, argument);
    let word = |arguments: &[Atom]| trace!(Bispinor {}.to_symbolic([Atom::num(4)]); arguments.iter().cloned().map(gamma).collect::<Vec<_>>());
    let dot = |a: Atom, b: Atom| function!(SPENSO_TAG.dot, a, b);
    let dh = spaces.dimension(Hat);
    let d = Atom::num(4) + &dh;
    let metric = |a: Atom, b: Atom| ETS.metric_literal(a, b);
    let mut wrong_apart = Vec::new();
    let mut both = |name: &str, by_hand: Option<Atom>, shared: Atom, apart: Atom| {
        let by_hand = by_hand.map(|value| in_one_notation(&spaces, &value));
        let (_, with_shared) = report(name, "as it is", by_hand.as_ref(), || {
            value_of(&spaces, &shared)
        });
        let (right, with_own) = report(name, "names of its own", by_hand.as_ref(), || {
            value_of(&spaces, &apart)
        });
        println!(
            "STEP BOTH | {name} | {}",
            one_up_to_names(with_shared, with_own)
        );
        for (form, value) in [("as it is", &shared), ("names of its own", &apart)] {
            let first = guarded(|| first_call(&spaces, value));
            let first = first.map_or_else(|why| format!("refused {why}"), |v| v.to_string());
            println!("STEP FIRST | {name} | {form} | {first}");
        }
        if right == Some(false) {
            wrong_apart.push(name.to_owned());
        }
    };

    // 1 and 2: squares whose open full letter gets its new name once for both copies (the fault that a power can hide)
    let two = |a: (LorentzSpace, i64), b: (LorentzSpace, i64)| word(&[at(a.0, a.1), at(b.0, b.1)]);
    both(
        "tr(F_m B_n)^2",
        Some(Atom::num(64)),
        two((Full, 1), (Bar, 2)).pow(2),
        two((Full, 1), (Bar, 2))
            * two((Full, 3), (Bar, 4))
            * metric(at(Full, 1), at(Full, 3))
            * metric(at(Bar, 2), at(Bar, 4)),
    );
    both(
        "tr(F_m F_n)^2",
        Some(Atom::num(16) * &d),
        two((Full, 1), (Full, 2)).pow(2),
        two((Full, 1), (Full, 2))
            * two((Full, 3), (Full, 4))
            * metric(at(Full, 1), at(Full, 3))
            * metric(at(Full, 2), at(Full, 4)),
    );
    // 3: a scalar product with a matrix in it, squared: the name is drawn when the product is opened
    let open_gamma = |argument: Atom| function!(AGS.gamma, spin(1), spin(2), argument);
    both(
        "dot(g_ij, q)^2",
        None,
        dot(open_gamma(compact(Full)), vector("q", compact(Full))).pow(2),
        open_gamma(vector("q", compact(Full))).pow(2),
    );
    // the same with a metric, which may hold an operand with open slots; once, and squared
    let opened =
        |argument: Atom, power: i64| metric(open_gamma(compact(Full)), argument).pow(power);
    for power in [1, 2] {
        both(
            &format!("g(g_ij, q)^{power}"),
            None,
            opened(vector("q", compact(Full)), power),
            open_gamma(vector("q", compact(Full))).pow(power),
        );
    }
    // 4: a pair that is split inside the reduction, behind `C C = -1`
    let conjugation = function!(AGS.charge_conjugation, &start, &end);
    let chain = |parts: &[Atom]| {
        FunctionBuilder::new(SPENSO_TAG.chain)
            .add_args(&[spin(1), spin(2)])
            .add_args(parts)
            .finish()
    };
    let behind = |y: i64, pair: bool| {
        let parts = [
            gamma(at(Full, 11)),
            conjugation.clone(),
            conjugation.clone(),
            gamma(at(Full, 11)),
        ];
        let beside = vector("p", at(Bar, y)) * vector("q", at(Bar, y));
        chain(&parts) * if pair { beside } else { Atom::num(1) }
    };
    both(
        "chain(F_x C C F_x)",
        Some(-&d * metric(spin(1), spin(2))),
        behind(11, false),
        behind(11, false),
    );
    both(
        "chain(F_x C C F_x) p(y) q(y)",
        Some(
            -&d * metric(spin(1), spin(2))
                * dot(vector("p", compact(Bar)), vector("q", compact(Bar))),
        ),
        behind(11, true),
        behind(12, true),
    );
    // 5: the names of an earlier equal term are taken over (components.rs:1387-1396) while the weight of the later one
    // holds the same name. Names: 11 of the first term, 12 of the second, 13 joins the sums, 14 is open.
    let first = |x: i64| tensor("A", &[at(Bar, x), at(Bar, 13)]) * tensor("B", &[at(Bar, x)]);
    let last =
        tensor("E1", &[at(Bar, 13), at(Bar, 14)]) + tensor("E2", &[at(Bar, 13), at(Bar, 14)]);
    let c = Atom::var(symbol!("steps_between_tests::c"));
    let m = Atom::var(symbol!("steps_between_tests::m"));
    let closed =
        |space: LorentzSpace, x: i64| tensor("T", &[at(space, x)]) * tensor("U", &[at(space, x)]);
    let sum = |weight: Atom| (&c * first(11) + weight * first(12)) * &last;
    for (space, where_) in [(Hat, "in dh"), (Bar, "in 4")] {
        both(
            &format!("a weight 1/(m + T(x) U(x)) {where_}"),
            None,
            sum((&m + closed(space, 11)).pow(-1)),
            sum((&m + closed(space, 15)).pow(-1)),
        );
        both(
            &format!("a weight T(x) U(x) {where_}"),
            None,
            sum(closed(space, 11)),
            sum(closed(space, 15)),
        );
        both(
            &format!("a weight (m + T(x) U(x)) {where_}"),
            None,
            sum(&m + closed(space, 11)),
            sum(&m + closed(space, 15)),
        );
    }
    // a word with a full pair beside the taken-over name: the split would meet it
    both(
        "a weight 1/(m + tr(F_x F_x a b))",
        None,
        sum((&m
            + word(&[
                at(Full, 11),
                at(Full, 11),
                vector("a", compact(Bar)),
                vector("b", compact(Bar)),
            ]))
        .pow(-1)),
        sum((&m
            + word(&[
                at(Full, 15),
                at(Full, 15),
                vector("a", compact(Bar)),
                vector("b", compact(Bar)),
            ]))
        .pow(-1)),
    );
    // the word itself as the weight, its pair not next to each other
    let a = || vector("a", compact(Bar));
    let b = || vector("b", compact(Bar));
    let held = |x: i64| word(&[at(Full, x), a(), at(Full, x), b()]);
    both(
        "a weight tr(F_x a F_x b)",
        None,
        sum(held(11)),
        sum(held(15)),
    );
    // the taken-over name is the one of a full pair of separate matrices, which the rules split into 4 and dh, and the
    // weight holds it in one of the two
    let free = |i: i64, j: i64, x: i64| function!(AGS.gamma, spin(i), spin(j), at(Full, x));
    let matrices =
        |x: i64| free(1, 2, x) * free(3, 4, x) * tensor("S", &[at(Bar, 13), at(Bar, 16)]);
    let split = |weight: Atom| (&c * matrices(11) + weight * matrices(12)) * &last;
    for (space, where_) in [(Hat, "in dh"), (Bar, "in 4")] {
        for (name, weight) in [
            ("T(x) U(x)", (|closed, _| closed) as fn(Atom, &Atom) -> Atom),
            ("(m + T(x) U(x))", |closed, m| m + closed),
            ("1/(m + T(x) U(x))", |closed, m| (m + closed).pow(-1)),
        ] {
            both(
                &format!("a full pair of matrices, a weight {name} {where_}"),
                None,
                split(weight(closed(space, 11), &m)),
                split(weight(closed(space, 15), &m)),
            );
        }
    }
    both(
        "a full pair of matrices, a weight tr(F_x a F_x b)",
        None,
        split(held(11)),
        split(held(15)),
    );
    // two weights that hold each other's name: they meet it whichever term comes first
    let crossed = |space: LorentzSpace, x: i64, y: i64, power: i64| {
        let weight = |name: i64| (&m + closed(space, name)).pow(power);
        (weight(y) * first(11) + Atom::num(2) * weight(x) * first(12))
            * tensor("E1", &[at(Bar, 13), at(Bar, 14)])
    };
    for (space, where_) in [(Hat, "in dh"), (Bar, "in 4")] {
        for power in [-1, 2] {
            both(
                &format!("two weights (m + T(x) U(x))^{power} crossed, {where_}"),
                None,
                crossed(space, 11, 12, power),
                crossed(space, 15, 16, power),
            );
        }
    }
    // the names taken over make one product of a sum: below a power, and beside the same name outside
    let pair = |space: LorentzSpace, a: &str, b: &str, x: i64| {
        tensor(a, &[at(space, x)]) * tensor(b, &[at(space, x)])
    };
    for (space, where_) in [(Bar, "in 4"), (Full, "in d")] {
        let ab = |x: i64| pair(space, "A", "B", x);
        both(
            &format!("(A(x) B(x) + A(y) B(y))^2 {where_}"),
            None,
            (ab(11) + ab(12)).pow(2),
            Atom::num(4) * ab(11) * ab(12),
        );
        both(
            &format!("(A(x) B(x) + A(y) g(y, z) B(z))^2 {where_}"),
            None,
            (ab(11)
                + tensor("A", &[at(space, 12)])
                    * metric(at(space, 12), at(space, 13))
                    * tensor("B", &[at(space, 13)]))
            .pow(2),
            Atom::num(4) * ab(11) * ab(12),
        );
        both(
            &format!("(A(x) B(x) + A(y) B(y)) E(x) G(x) H(y) K(y) {where_}"),
            None,
            (ab(11) + ab(12)) * pair(space, "E", "G", 11) * pair(space, "H", "K", 12),
            Atom::num(2) * ab(13) * pair(space, "E", "G", 11) * pair(space, "H", "K", 12),
        );
    }
    let loop_of_two = |x: i64| free(1, 2, x) * free(2, 1, x);
    both(
        "(two equal loops of separate matrices)^2",
        Some(Atom::num(64) * d.pow(2)),
        (loop_of_two(11) + loop_of_two(12)).pow(2),
        Atom::num(4) * loop_of_two(11) * free(3, 4, 12) * free(4, 3, 12),
    );
    // the same with the embeddings, the only tensors whose names are taken over in the graphs; a rule replaces their
    // square by a number and with it the evidence
    let embedding =
        |space, full: i64, sub: i64| BmhvSpaces::embedding(space, at(Full, full), at(space, sub));
    for (space, where_, size) in [(Bar, "PiBar", Atom::num(4)), (Hat, "PiHat", dh.clone())] {
        // summed inside: the full name `x`; the names 21, 22 of the subspace join the copies
        let full = |x: i64, a: i64, b: i64| embedding(space, x, a) * embedding(space, x, b);
        // summed inside: the name `x` of the subspace; the full names 21, 22 join the copies
        let sub = |x: i64, a: i64, b: i64| embedding(space, a, x) * embedding(space, b, x);
        both(
            &format!("({where_}(x,a) {where_}(x,b) + the same with y)^2"),
            Some(Atom::num(4) * &size),
            (full(11, 21, 22) + full(12, 21, 22)).pow(2),
            Atom::num(4) * full(11, 21, 22) * full(12, 21, 22),
        );
        both(
            &format!("({where_}(a,x) {where_}(b,x) + the same with y)^2"),
            Some(Atom::num(4) * &size),
            (sub(11, 21, 22) + sub(12, 21, 22)).pow(2),
            Atom::num(4) * sub(11, 21, 22) * sub(12, 21, 22),
        );
        both(
            &format!("({where_}(x,a) {where_}(x,b) + the same with y) {where_}(x,c) {where_}(x,c)"),
            Some(Atom::num(2) * &size * &size),
            (full(11, 21, 22) + full(12, 21, 22))
                * metric(at(space, 21), at(space, 22))
                * full(11, 23, 24)
                * metric(at(space, 23), at(space, 24)),
            Atom::num(2)
                * full(12, 21, 22)
                * metric(at(space, 21), at(space, 22))
                * full(11, 23, 24)
                * metric(at(space, 23), at(space, 24)),
        );
        both(
            &format!("({where_}(a,x) {where_}(b,x) + the same with y) {where_}(c,x) {where_}(c,x)"),
            Some(Atom::num(2) * &size * &size),
            (sub(11, 21, 22) + sub(12, 21, 22))
                * metric(at(Full, 21), at(Full, 22))
                * sub(11, 23, 24)
                * metric(at(Full, 23), at(Full, 24)),
            Atom::num(2)
                * sub(12, 21, 22)
                * metric(at(Full, 21), at(Full, 22))
                * sub(11, 23, 24)
                * metric(at(Full, 23), at(Full, 24)),
        );
    }
    // a name bound in a sum stands beside the sum, or in a second sum, in the same call: the rules for the embeddings join
    // the two through another index, multiply the sum out and may use the name up before anything reads the text again
    for (space, where_, size) in [(Bar, "PiBar", Atom::num(4)), (Hat, "PiHat", dh.clone())] {
        let line = |name: &str,
                    by_hand: Atom,
                    text: &dyn Fn(i64) -> Atom,
                    both: &mut dyn FnMut(&str, Option<Atom>, Atom, Atom)| {
            both(
                &format!("{where_}: {name}"),
                Some(by_hand),
                text(11),
                text(13),
            );
        };
        // m, n, s full (21, 22, 23); x = 11 and y = 12 in the subspace
        let two = |x: i64, a: i64, b: i64| embedding(space, a, x) * embedding(space, b, x);
        let ends = metric(at(Full, 22), at(Full, 23));
        line(
            "(P(m,x) P(n,x) + the same with y) P(m,x) P(s,x) g(n,s)",
            Atom::num(2) * &size,
            &|x| (two(11, 21, 22) + two(12, 21, 22)) * two(x, 21, 23) * &ends,
            &mut both,
        );
        let full_vector = |name: &str, n: i64| vector(name, at(Full, n));
        let part = |name: &str| vector(name, compact(space));
        let whole = |name: &str| vector(name, compact(Full));
        line(
            "(P(m,x) P(n,x) + T(m) U(n)) (P(m,x) P(s,x) + V(m) W(s)) g(n,s)",
            &size
                + dot(part("vv"), part("vw"))
                + dot(part("vt"), part("vu"))
                + dot(whole("vt"), whole("vv")) * dot(whole("vu"), whole("vw")),
            &|x| {
                (two(11, 21, 22) + full_vector("vt", 21) * full_vector("vu", 22))
                    * (two(x, 21, 23) + full_vector("vv", 21) * full_vector("vw", 23))
                    * &ends
            },
            &mut both,
        );
        // the shared name is a full one: x full, a and b in the subspace
        line(
            "(P(x,a) T(x) + the same with y) P(x,b) V(x) U(a) W(b)",
            Atom::num(2) * dot(part("vt"), part("vu")) * dot(part("vv"), part("vw")),
            &|x| {
                let of = |name: &str, x: i64, a: i64| embedding(space, x, a) * full_vector(name, x);
                (of("vt", 11, 21) + of("vt", 12, 21))
                    * of("vv", x, 22)
                    * vector("vu", at(space, 21))
                    * vector("vw", at(space, 22))
            },
            &mut both,
        );
    }
    // a scalar read behind terms that took names over
    let third = |x: i64| {
        (first(11) + Atom::num(2) * first(12) + (&m + closed(Bar, x)).pow(-1) * first(14))
            * tensor("E1", &[at(Bar, 13), at(Bar, 16)])
    };
    both(
        "a third term with a weight 1/(m + T(x) U(x))",
        None,
        third(11),
        third(15),
    );
    // the split itself meets the name in another dimension: a full pair of separate matrices beside a pair in 4 or dh
    for (space, where_) in [(Hat, "in dh"), (Bar, "in 4")] {
        let beside = |x: i64| free(1, 2, 11) * free(3, 4, 11) * closed(space, x);
        both(
            &format!("a full pair of matrices beside T(x) U(x) {where_}"),
            None,
            beside(11),
            beside(12),
        );
    }
    // the end of the reduction: a text that the algebra leaves as it is
    let left = |y: i64| {
        tensor("A", &[at(Full, 11), at(Bar, 21)])
            * tensor("B", &[at(Full, 11), at(Bar, 22)])
            * tensor("E1", &[at(Bar, y), at(Bar, 23)])
            * tensor("E2", &[at(Bar, y), at(Bar, 24)])
    };
    both(
        "A(x) B(x) E1(y) E2(y), x in d, y in 4",
        None,
        left(11),
        left(12),
    );
    let beside = |y: i64| {
        tensor("A", &[at(Full, 11), at(Bar, 21)])
            * tensor("B", &[at(Full, 11), at(Bar, 22)])
            * tensor("E1", &[at(Bar, y), at(Bar, y)])
    };
    both(
        "A(x) B(x) E1(y, y), x in d, y in 4",
        None,
        beside(11),
        beside(12),
    );
    // the planner's rewriting: the name joins the copies once in 4 and once in dh
    let bar_a = vector("a", compact(Bar));
    let hat_b = vector("b", compact(Hat));
    let joins = |y: i64| word(&[at(Bar, 11), bar_a.clone(), at(Hat, y), hat_b.clone()]).pow(2);
    let by_hand =
        Atom::num(16) * dot(bar_a.clone(), bar_a.clone()) * dot(hat_b.clone(), hat_b.clone());
    both("tr(B_x a H_y b)^2", Some(by_hand), joins(11), joins(12));
    // the same given to the rewriting itself
    for (form, y) in [("as it is", 11), ("names of its own", 12)] {
        report("tr(B_x a H_y b)^2, the rewriting alone", form, None, || {
            Ok(rewriting_alone(joins(y)))
        });
    }
    assert!(
        wrong_apart.is_empty(),
        "with names of its own: {wrong_apart:?}"
    );
}

/// The square of an open sum with a closed pair inside, `(s(m) p(x) q(x) + b(m))^2`. The text is a right one: no name
/// stands twice too often. `s(m)` is a vector, a trace or a Levi-Civita tensor, so that the collector of the Dirac
/// matrices or of the epsilons selects the power; the pair stands in `d`, 4 or `dh`, or is one of embeddings. `m` joins
/// the two copies, or is closed inside the base, or is open in two factors with one inner name. "names of its own": the
/// copies written out, each pair with its own name. A refusal of a text as it is written is no failure here: such a row
/// fails only by a wrong value that comes back. The same text with names of its own must have its value.
#[test]
fn the_square_of_an_open_sum() {
    test_initialize();
    prepare();
    use LorentzSpace::{Bar, Full, Hat};
    let spaces = BmhvSpaces::new(
        symbol!("steps_between_tests::d"),
        symbol!("steps_between_tests::dh"),
    )
    .unwrap();
    let at = |space, n| slot(&spaces, space, n);
    let compact = |space| Minkowski {}.to_symbolic([spaces.dimension(space)]);
    let vector = |name: &str, slot: Atom| {
        function!(
            SPENSO_TAG.rank_one_tensor_symbol(&format!("steps_between_tests::{name}")),
            slot
        )
    };
    let gamma = |argument: Atom| {
        function!(
            AGS.gamma,
            Atom::var(SPENSO_TAG.chain_in),
            Atom::var(SPENSO_TAG.chain_out),
            argument
        )
    };
    let word = |arguments: &[Atom]| trace!(Bispinor {}.to_symbolic([Atom::num(4)]); arguments.iter().cloned().map(gamma).collect::<Vec<_>>());
    let epsilon = |arguments: &[Atom]| {
        FunctionBuilder::new(*crate::epsilon::EPSILON_SYMBOL)
            .add_args(arguments)
            .finish()
    };
    let dot = |a: &str, b: &str, space| {
        function!(
            SPENSO_TAG.dot,
            vector(a, compact(space)),
            vector(b, compact(space))
        )
    };
    let embedding =
        |space, full: i64, sub: i64| BmhvSpaces::embedding(space, at(Full, full), at(space, sub));
    let m = Atom::var(symbol!("steps_between_tests::m"));

    // the closed pairs: the names x and those from 10 x on are summed inside; the value by hand
    type Pair<'a> = (&'a str, Box<dyn Fn(i64) -> Atom + 'a>, Atom);
    let mut pairs: Vec<Pair<'_>> = Vec::new();
    for (space, name) in [
        (Full, "p(x) q(x) in d"),
        (Bar, "p(x) q(x) in 4"),
        (Hat, "p(x) q(x) in dh"),
    ] {
        pairs.push((
            name,
            Box::new(move |x| vector("p", at(space, x)) * vector("q", at(space, x))),
            dot("p", "q", space),
        ));
    }
    for (space, below, above) in [
        (
            Bar,
            "PiBar(r,x) PiBar(s,x) p(r) q(s)",
            "PiBar(x,r) PiBar(x,s) p(r) q(s)",
        ),
        (
            Hat,
            "PiHat(r,x) PiHat(s,x) p(r) q(s)",
            "PiHat(x,r) PiHat(x,s) p(r) q(s)",
        ),
    ] {
        pairs.push((
            below,
            Box::new(move |x| {
                embedding(space, 10 * x, x)
                    * embedding(space, 10 * x + 1, x)
                    * vector("p", at(Full, 10 * x))
                    * vector("q", at(Full, 10 * x + 1))
            }),
            dot("p", "q", space),
        ));
        pairs.push((
            above,
            Box::new(move |x| {
                embedding(space, x, 10 * x)
                    * embedding(space, x, 10 * x + 1)
                    * vector("p", at(space, 10 * x))
                    * vector("q", at(space, 10 * x + 1))
            }),
            dot("p", "q", space),
        ));
    }
    pairs.push((
        "tr(F_x p F_x q)",
        Box::new(|x| {
            word(&[
                at(Full, x),
                vector("p", compact(Full)),
                at(Full, x),
                vector("q", compact(Full)),
            ])
        }),
        // gamma^x p gamma_x = (2 - d) p
        Atom::num(4) * (-Atom::num(2) - spaces.dimension(Hat)) * dot("p", "q", Full),
    ));

    // the open part s(m): how it is written, its space, and as a multiple of the vector a, if it is one
    type Open<'a> = (
        &'a str,
        LorentzSpace,
        Box<dyn Fn(i64) -> Atom + 'a>,
        Option<i64>,
    );
    let opens: Vec<Open<'_>> = vec![
        (
            "a(m) in d",
            Full,
            Box::new(|n| vector("a", at(Full, n))),
            Some(1),
        ),
        (
            "a(m) in 4",
            Bar,
            Box::new(|n| vector("a", at(Bar, n))),
            Some(1),
        ),
        (
            "tr(F_m a)",
            Full,
            Box::new(|n| word(&[at(Full, n), vector("a", compact(Full))])),
            Some(4),
        ),
        (
            "tr(B_m a)",
            Bar,
            Box::new(|n| word(&[at(Bar, n), vector("a", compact(Bar))])),
            Some(4),
        ),
        (
            "eps(m, a, c, e)",
            Bar,
            Box::new(|n| {
                epsilon(&[
                    at(Bar, n),
                    vector("a", compact(Bar)),
                    vector("c", compact(Bar)),
                    vector("e", compact(Bar)),
                ])
            }),
            None,
        ),
    ];
    let whole = |value: &Atom| parts(&spaces, value);
    let value_of = |spaces: &BmhvSpaces, value: &Atom| value_of(spaces, value).map(|v| whole(&v));

    let mut wrong_apart = Vec::new();
    let mut wrong = Vec::new();
    let mut table: BTreeMap<String, usize> = BTreeMap::new();
    let mut both = |name: &str, by_hand: Option<Atom>, shared: Atom, apart: Atom| {
        let by_hand = by_hand.map(|value| whole(&in_one_notation(&spaces, &value)));
        let (equal, with_shared) = report(name, "as it is", by_hand.as_ref(), || {
            value_of(&spaces, &shared)
        });
        let (right, with_own) = report(name, "names of its own", by_hand.as_ref(), || {
            value_of(&spaces, &apart)
        });
        let refused = with_shared.is_none();
        let one = one_up_to_names(with_shared, with_own);
        println!("STEP BOTH | {name} | {one}");
        let kind = match (equal, refused) {
            (_, true) => "refused",
            (Some(true), _) => "right",
            (Some(false), _) => "WRONG",
            (None, _) if one == "one value up to names" => "right",
            (None, _) if one.starts_with("TWO") => "WRONG",
            (None, _) => "not compared",
        };
        *table.entry(kind.to_owned()).or_default() += 1;
        if kind == "WRONG" {
            wrong.push(format!("as it is | {name}"));
        }
        if right == Some(false) || right.is_none() && one.starts_with("not") {
            wrong_apart.push(name.to_owned());
        }
        // the same through the other entrance, and through the collector alone, which selects s
        let indexed = guarded(|| indexed_value_of(&spaces, &shared)).map(|value| whole(&value));
        let same = match (&indexed, &by_hand) {
            (Ok(value), Some(by_hand)) if value == by_hand => "equal",
            (Ok(_), Some(_)) => "DIFFERENT",
            (Ok(_), None) => "not compared",
            (Err(_), _) => "refused",
        };
        let indexed = indexed.map_or_else(|why| format!("refused {why}"), |v| v.to_string());
        println!("STEP INDEXED | {name} | {same} | {indexed}");
        if same == "DIFFERENT" {
            wrong.push(format!("INDEXED | {name}"));
        }
        for (way, mode) in [
            ("monomials", crate::tensor::CollectionMode::Monomials),
            ("factored", crate::tensor::CollectionMode::Factored),
        ] {
            for (head, symbol) in [
                ("gamma", AGS.gamma),
                ("epsilon", *crate::epsilon::EPSILON_SYMBOL),
                (
                    "a",
                    SPENSO_TAG.rank_one_tensor_symbol("steps_between_tests::a"),
                ),
            ] {
                let result = guarded(|| collected(mode, symbol, &shared));
                let value = result
                    .clone()
                    .and_then(|value| guarded(|| value_of(&spaces, &value)));
                let same = match (&value, &by_hand) {
                    (Ok(value), Some(by_hand)) if value == by_hand => "equal",
                    (Ok(_), Some(_)) => "DIFFERENT",
                    (Ok(_), None) => "not compared",
                    (Err(_), _) => "refused behind it",
                };
                let text = result.map_or_else(|why| format!("refused {why}"), |v| v.to_string());
                println!("STEP COLLECTED | {name} | {way}, selects {head} | {same} | {text}");
                if same == "DIFFERENT" {
                    wrong.push(format!("COLLECTED {way}, selects {head} | {name}"));
                }
            }
        }
    };
    for (inner, pair, value) in &pairs {
        both(
            &format!("({inner} + m)^2"),
            Some((value + &m).pow(2)),
            (pair(11) + &m).pow(2),
            (pair(11) + &m) * (pair(12) + &m),
        );
        for (open, space, s, times) in &opens {
            let base = |n: i64, x: i64| s(n) * pair(x) + vector("b", at(*space, n));
            // by hand: s(v), s(m) s(m), and s(v) s(w)
            let ace = ["a", "c", "e"];
            let single = |v: &str| match times {
                Some(times) => Atom::num(*times) * dot("a", v, *space),
                None => epsilon(&[v, "a", "c", "e"].map(|name| vector(name, compact(Bar)))),
            };
            let joined = match times {
                Some(times) => Atom::num(times * times) * dot("a", "a", *space),
                None => gram(&spaces, &ace, &ace),
            };
            let two = |v: &str, w: &str| match times {
                Some(_) => single(v) * single(w),
                None => gram(&spaces, &[v, "a", "c", "e"], &[w, "a", "c", "e"]),
            };
            let b = |v: &str| dot("b", v, *space);
            both(
                &format!("({open} {inner} + b(m))^2"),
                Some(joined * value.pow(2) + Atom::num(2) * value * single("b") + b("b")),
                base(21, 11).pow(2),
                base(21, 11) * base(21, 12),
            );
            let by_hand = |v: &str, w: &str| {
                two(v, w) * value.pow(2)
                    + value * (single(v) * b(w) + single(w) * b(v))
                    + b(v) * b(w)
            };
            let with = |v: &str, n: i64, x: i64| base(n, x) * vector(v, at(*space, n));
            both(
                &format!("(({open} {inner} + b(m)) v(m))^2"),
                Some(by_hand("v", "v")),
                with("v", 21, 11).pow(2),
                with("v", 21, 11) * with("v", 22, 12),
            );
            both(
                &format!("({open} {inner} + b(m)) ({open} {inner} + b(n)) v(m) w(n)"),
                Some(by_hand("v", "w")),
                with("v", 21, 11) * with("w", 22, 11),
                with("v", 21, 11) * with("w", 22, 12),
            );
        }
    }
    for (kind, times) in table {
        println!("STEP TABLE | as it is | {kind} | {times}");
    }
    assert!(wrong.is_empty(), "wrong without a word: {wrong:#?}");
    assert!(
        wrong_apart.is_empty(),
        "with names of its own: {wrong_apart:?}"
    );
}

/// Every product of two compact vectors of the full space as the sum of its barred and its hatted part, expanded.
fn parts(spaces: &BmhvSpaces, value: &Atom) -> Atom {
    let compact = |space| Minkowski {}.to_symbolic([spaces.dimension(space)]);
    let full = compact(LorentzSpace::Full);
    value
        .replace_map(|part, _, out| {
            let AtomView::Fun(product) = part else { return };
            if product.get_symbol() != SPENSO_TAG.dot {
                return;
            }
            let heads = product
                .iter()
                .map(|vector| match vector {
                    AtomView::Fun(vector)
                        if vector.iter().count() == 1
                            && vector.iter().next() == Some(full.as_view()) =>
                    {
                        Some(vector.get_symbol())
                    }
                    _ => None,
                })
                .collect::<Option<Vec<_>>>();
            if let Some(&[a, b]) = heads.as_deref() {
                let part = |space| {
                    function!(
                        SPENSO_TAG.dot,
                        function!(a, compact(space)),
                        function!(b, compact(space))
                    )
                };
                **out = part(LorentzSpace::Bar) + part(LorentzSpace::Hat);
            }
        })
        .expand()
}

/// The determinant of the products of the four-dimensional vectors `a` with the vectors `b`: with 4 - n joined slots,
/// eps(a.., m..) eps(b.., m..) = (4 - n)! times this. The sign is that of Idenso's epsilon, which is fixed by
/// tr(gamma5 g^a g^b g^c g^d) = 4 eps^{abcd} without an i: the antisymmetric part of g^a g^b g^c g^d is then
/// eps^{abcd} gamma5, and that part contracted with itself in reverse order is 24, so eps.eps = +24.
fn gram(spaces: &BmhvSpaces, a: &[&str], b: &[&str]) -> Atom {
    let compact = Minkowski {}.to_symbolic([spaces.dimension(LorentzSpace::Bar)]);
    let vector = |name: &str| {
        function!(
            SPENSO_TAG.rank_one_tensor_symbol(&format!("steps_between_tests::{name}")),
            &compact
        )
    };
    let Some((first, others)) = a.split_first() else {
        return Atom::num(1);
    };
    (0..b.len())
        .map(|n| {
            let rest = b.iter().enumerate().filter(|(m, _)| *m != n);
            let rest = rest.map(|(_, name)| *name).collect::<Vec<_>>();
            let sign = if n % 2 == 0 { 1 } else { -1 };
            Atom::num(sign)
                * function!(SPENSO_TAG.dot, vector(first), vector(b[n]))
                * gram(spaces, others, &rest)
        })
        .fold(Atom::Zero, |sum, term| sum + term)
}

/// [`value_of`] through the entrance of the integrated part, `infer_indexed`.
fn indexed_value_of(spaces: &BmhvSpaces, value: &Atom) -> Outcome<Atom> {
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(*spaces))),
        epsilon: true,
        ..Default::default()
    };
    let first = SymbolicTensor::infer_indexed(value.clone())
        .map_err(text)?
        .simplify_algebra(&settings)
        .map_err(text)?
        .to_dots()
        .map_err(text)?
        .into_expression();
    value_of(spaces, &first)
}

/// The collector alone, with a step that changes nothing; it selects the functions with this head.
fn collected(
    mode: crate::tensor::CollectionMode,
    head: symbolica::atom::Symbol,
    value: &Atom,
) -> Outcome<Atom> {
    Ok(SymbolicTensor::infer(value.clone())
        .map_err(text)?
        .collect_with_map(
            mode,
            None,
            |part| matches!(part, AtomView::Fun(f) if f.get_symbol() == head),
            |selected, _, _| Ok(selected),
        )
        .map_err(text)?
        .into_expression())
}

/// Two sums, each with an embedding whose full name `x` is summed inside it:
/// `(PiBar(x,a) T(x) + A(a)) (PiBar(x,b) V(x) + B(b)) U(a) W(b)` with vectors. `x` stands twice in each factor, so the
/// text is a right one before the product is multiplied out only if every sum keeps its name to itself.
#[test]
fn two_embeddings_inside_two_sums() {
    test_initialize();
    prepare();
    use LorentzSpace::{Bar, Full, Hat};
    let spaces = BmhvSpaces::new(
        symbol!("steps_between_tests::d"),
        symbol!("steps_between_tests::dh"),
    )
    .unwrap();
    let at = |space, n| slot(&spaces, space, n);
    let vector = |name: &str, slot: Atom| {
        function!(
            SPENSO_TAG.rank_one_tensor_symbol(&format!("steps_between_tests::{name}")),
            slot
        )
    };
    let mut wrong_apart = Vec::new();
    for (space, where_) in [(Bar, "PiBar"), (Hat, "PiHat")] {
        let compact = || Minkowski {}.to_symbolic([spaces.dimension(space)]);
        let dot = |a: &str, b: &str| {
            function!(SPENSO_TAG.dot, vector(a, compact()), vector(b, compact()))
        };
        let map =
            |full: i64, sub: i64| BmhvSpaces::embedding(space, at(Full, full), at(space, sub));
        // (P(x,a) T(x) + A(a)), a joins it to U
        let sum = |x: i64, a: i64, inner: &str, open: &str| {
            map(x, a) * vector(inner, at(Full, x)) + vector(open, at(space, a))
        };
        let ends = vector("u", at(space, 21)) * vector("w", at(space, 22));
        // the same with x in the subspace: P(m,x) S(x), and m joins the sums to full vectors
        let below = |x: i64, m: i64, inner: &str, open: &str| {
            map(m, x) * vector(inner, at(space, x)) + vector(open, at(Full, m))
        };
        let full_ends = vector("u", at(Full, 21)) * vector("w", at(Full, 22));
        let full = || Minkowski {}.to_symbolic([spaces.dimension(Full)]);
        let full_dot =
            |a: &str, b: &str| function!(SPENSO_TAG.dot, vector(a, full()), vector(b, full()));
        let texts: Vec<(&str, Atom, Box<dyn Fn(i64) -> Atom + '_>)> = vec![
            (
                "(P(x,a) T(x) + A(a)) (P(x,b) V(x) + B(b)) U(a) W(b)",
                (dot("t", "u") + dot("a", "u")) * (dot("v", "w") + dot("b", "w")),
                Box::new(|x| sum(11, 21, "t", "a") * sum(x, 22, "v", "b") * &ends),
            ),
            (
                "(P(x,a) T(x) + A(a)) (P(x,b) V(x) + B(b)) g(a,b)",
                dot("t", "v") + dot("t", "b") + dot("a", "v") + dot("a", "b"),
                Box::new(|x| {
                    sum(11, 21, "t", "a")
                        * sum(x, 22, "v", "b")
                        * ETS.metric_literal(at(space, 21), at(space, 22))
                }),
            ),
            (
                "(P(m,x) T(x) + A(m)) (P(n,x) V(x) + B(n)) U(m) W(n)",
                (dot("t", "u") + full_dot("a", "u")) * (dot("v", "w") + full_dot("b", "w")),
                Box::new(|x| below(11, 21, "t", "a") * below(x, 22, "v", "b") * &full_ends),
            ),
        ];
        for (name, by_hand, text) in &texts {
            let by_hand = in_one_notation(&spaces, by_hand);
            for (form, x) in [("as it is", 11), ("names of its own", 13)] {
                let (right, _) = report(&format!("{where_}: {name}"), form, Some(&by_hand), || {
                    value_of(&spaces, &text(x))
                });
                let first = guarded(|| first_call(&spaces, &text(x)));
                let first = first.map_or_else(|why| format!("refused {why}"), |v| v.to_string());
                println!("STEP FIRST | {where_}: {name} | {form} | {first}");
                if x == 13 && right == Some(false) {
                    wrong_apart.push(format!("{where_}: {name}"));
                }
            }
        }
    }
    assert!(
        wrong_apart.is_empty(),
        "with names of its own: {wrong_apart:?}"
    );
}
/// The comparison in components knows `eps.eps = +24` and Schouten's identity, and tells two values apart.
#[test]
fn values_are_compared_in_components() {
    test_initialize();
    prepare();
    let four = Minkowski {}.to_symbolic([Atom::num(4)]);
    let vector = |name: &str| {
        function!(
            SPENSO_TAG.rank_one_tensor_symbol(&format!("steps_between_tests::{name}")),
            four.clone()
        )
    };
    let dot = |a: &str, b: &str| function!(SPENSO_TAG.dot, vector(a), vector(b));
    let epsilon = |names: [&str; 4]| {
        FunctionBuilder::new(*EPSILON_SYMBOL)
            .add_args(&names.map(vector))
            .finish()
    };
    let names = ["p", "q", "r", "s"];
    let gram = determinant(&|i, j| dot(names[i], names[j]));
    let square = epsilon(names).pow(2);
    assert!(equal_in_components(&square, &gram));
    assert!(!equal_in_components(&square, &-&gram));
    // g(u,v) eps(p,q,r,s) = the same with v in the place of p, of q, of r and of s, and u beside it
    let schouten = dot("u", "p") * epsilon(["v", "q", "r", "s"])
        + dot("u", "q") * epsilon(["p", "v", "r", "s"])
        + dot("u", "r") * epsilon(["p", "q", "v", "s"])
        + dot("u", "s") * epsilon(["p", "q", "r", "v"]);
    assert!(equal_in_components(
        &(dot("u", "v") * epsilon(names)),
        &schouten
    ));
    assert!(!equal_in_components(
        &(dot("u", "v") * epsilon(names)),
        &-&schouten
    ));
    // what it cannot read is not equal
    let open = vector("p") * dot("p", "q");
    assert!(!equal_in_components(&open, &open));
}

/// Six texts, A1 to A6, in which one name is summed or open in two places, each with the value by hand; "names of its
/// own": the same text with every closed pair under its own name. The result of the projection alone is read once more
/// by the algebra, since it is in another notation than the value.
#[test]
fn six_texts_with_one_name_twice() {
    test_initialize();
    prepare();
    use LorentzSpace::{Bar, Full, Hat};
    let spaces = BmhvSpaces::new(
        symbol!("steps_between_tests::d"),
        symbol!("steps_between_tests::dh"),
    )
    .unwrap();
    let at = |space, n| slot(&spaces, space, n);
    let compact = |space| Minkowski {}.to_symbolic([spaces.dimension(space)]);
    let vector = |name: &str, slot: Atom| {
        function!(
            SPENSO_TAG.rank_one_tensor_symbol(&format!("steps_between_tests::{name}")),
            slot
        )
    };
    let dot = |a: &str, b: &str, space| {
        function!(
            SPENSO_TAG.dot,
            vector(a, compact(space)),
            vector(b, compact(space))
        )
    };
    let epsilon = |arguments: &[Atom]| {
        FunctionBuilder::new(*crate::epsilon::EPSILON_SYMBOL)
            .add_args(arguments)
            .finish()
    };
    let scalar = |name: &str| Atom::var(symbol!(&format!("steps_between_tests::{name}")));
    let number = |n: i64| Atom::num(n);

    type Row = (String, Option<Atom>, Atom, Option<Atom>);
    let mut rows: Vec<Row> = Vec::new();
    // A1: eps(m,n,r,i) eps(m,n,r,j) = 6 g(i,j), see [`gram`], and u(m) v(n) w(r), or a tensor, for b(m,n,r)
    let dual = |i: i64| {
        epsilon(&[at(Bar, 21), at(Bar, 22), at(Bar, 23), at(Bar, i)]) * vector("p", at(Bar, i))
    };
    let three = vector("u", at(Bar, 21)) * vector("v", at(Bar, 22)) * vector("w", at(Bar, 23));
    let tensor = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("steps_between_tests::b3"))
        .add_args(&[at(Bar, 21), at(Bar, 22), at(Bar, 23)])
        .finish();
    let closed = epsilon(&["u", "v", "w", "p"].map(|name| vector(name, compact(Bar))));
    rows.push((
        "A1: (eps(m,n,r,i) p(i) + u(m) v(n) w(r))^2".to_owned(),
        Some(
            number(6) * dot("p", "p", Bar)
                + number(2) * closed
                + dot("u", "u", Bar) * dot("v", "v", Bar) * dot("w", "w", Bar),
        ),
        (dual(11) + &three).pow(2),
        Some((dual(11) + &three) * (dual(12) + &three)),
    ));
    rows.push((
        "A1: (eps(m,n,r,i) p(i) + b(m,n,r))^2".to_owned(),
        None,
        (dual(11) + &tensor).pow(2),
        Some((dual(11) + &tensor) * (dual(12) + &tensor)),
    ));
    for (space, where_) in [(Full, "in d"), (Bar, "in 4")] {
        let v = |name: &str, i: i64| vector(name, at(space, i));
        // A2
        let text = |i: i64| {
            scalar("x")
                * (number(2) + number(2) * v("v0", i) * v("v4", i))
                * v("v0", 11)
                * v("v3", 11)
        };
        rows.push((
            format!("A2: x (2 + 2 v0(i) v4(i)) v0(i) v3(i) {where_}"),
            Some(
                number(2)
                    * scalar("x")
                    * dot("v0", "v3", space)
                    * (number(1) + dot("v0", "v4", space)),
            ),
            text(11),
            Some(text(12)),
        ));
        // A3
        let text = |m: i64| {
            (scalar("c") * v("a", m) * v("b", m) + scalar("h") * v("a", m) * v("b", m))
                * v("s", 11)
                * v("t", 11)
        };
        rows.push((
            format!("A3: (c a(m) b(m) + h a(m) b(m)) s(m) t(m) {where_}"),
            Some((scalar("c") + scalar("h")) * dot("a", "b", space) * dot("s", "t", space)),
            text(11),
            Some(text(12)),
        ));
        // A4
        let four = ["p1", "p2", "p3", "p4"];
        let e = epsilon(&four.map(|name| vector(name, compact(Bar))));
        let factor = |m: i64, times: i64| v("p", m) * v("q", m) + number(times) * &e;
        let pq = dot("p", "q", space);
        rows.push((
            format!("A4: (p(m) q(m) + E) (p(m) q(m) + 2 E), E = eps(p1,p2,p3,p4), {where_}"),
            Some(pq.pow(2) + number(3) * &pq * &e + number(2) * gram(&spaces, &four, &four)),
            factor(11, 1) * factor(11, 2),
            Some(factor(11, 1) * factor(12, 2)),
        ));
    }
    // A5
    let metric = |space, n: i64| ETS.metric_literal(at(space, n), at(space, n + 1));
    for (space, where_) in [(Full, "in d"), (Hat, "in dh")] {
        rows.push((
            format!("A5: g(a,b)^2 {where_}"),
            Some(spaces.dimension(space)),
            metric(space, 11).pow(2),
            None,
        ));
    }
    // A6: two open slots with one name; it has no right value, only a refusal is right behind the projection
    rows.push((
        "A6: p(i in d) q(i in 4)".to_owned(),
        None,
        vector("p", at(Full, 11)) * vector("q", at(Bar, 11)),
        Some(vector("p", at(Full, 11)) * vector("q", at(Bar, 12))),
    ));

    let with_vector = epsilon(&[
        at(Bar, 21),
        at(Bar, 22),
        at(Bar, 23),
        vector("p", compact(Bar)),
    ]);
    let mut wrong_apart = Vec::new();
    let wrong = std::cell::RefCell::new(Vec::new());
    for (name, by_hand, shared, apart) in rows {
        let one = by_hand.map(|value| parts(&spaces, &in_one_notation(&spaces, &value)));
        println!("STEP TEXT | {name} | {}", shared.to_canonical_string());
        let run = |value: &Atom| value_of(&spaces, value).map(|v| parts(&spaces, &v));
        let in_parts = |value: &Atom| parts(&spaces, &in_one_notation(&spaces, value));
        let (_, with_shared) = report(&name, "as it is", one.as_ref(), || run(&shared));
        let mut texts = vec![("as it is", shared)];
        if let Some(apart) = apart {
            let (right, with_own) = report(&name, "names of its own", one.as_ref(), || run(&apart));
            println!(
                "STEP BOTH | {name} | {}",
                one_up_to_names(with_shared, with_own)
            );
            if right == Some(false) {
                wrong_apart.push(name.clone());
            }
            texts.push(("names of its own", apart));
        }
        for (form, text) in &texts {
            let say = |way: &str, result: Outcome<Atom>| {
                let same = match (&result, &one) {
                    (Ok(value), Some(by_hand)) if value == by_hand => "equal",
                    (Ok(_), Some(_)) => "DIFFERENT",
                    (Ok(_), None) => "not compared",
                    (Err(_), _) => "refused",
                };
                let result = result.map_or_else(|why| why, |value| value.to_string());
                println!("STEP {way} | {name} | {form} | {same} | {result}");
                if same == "DIFFERENT" {
                    wrong.borrow_mut().push(format!("{way} | {name} | {form}"));
                }
            };
            say(
                "INDEXED",
                guarded(|| indexed_value_of(&spaces, text)).map(|v| parts(&spaces, &v)),
            );
            let projected = guarded(|| {
                Ok(spaces
                    .physical_projection(&SymbolicTensor::infer(text.clone()).map_err(self::text)?)
                    .map_err(self::text)?
                    .into_expression())
            });
            // refused is a sum over an index of the full space, but for the square of a metric, and one name in two spaces
            let refusal = if name.starts_with("A6") {
                (*form == "as it is").then_some("which has only its name")
            } else {
                (name.ends_with("in d") && !name.starts_with("A5")).then_some("is still summed")
            };
            let as_wanted = match (&projected, refusal) {
                (Err(why), Some(refusal)) => why.contains(refusal),
                (Ok(value), None) if name.starts_with("A6") => {
                    *value == vector("p", at(Bar, 11)) * vector("q", at(Bar, 12))
                }
                (Ok(value), None) => match &one {
                    Some(by_hand) => guarded(|| run(value)).as_ref() == Ok(by_hand),
                    // A1 with a tensor, a square that the algebra does not read: all of it is in 4, and only the
                    // vector goes into the epsilon
                    None => in_parts(value) == in_parts(&(&with_vector + &tensor).pow(2).expand()),
                },
                _ => false,
            };
            if !as_wanted {
                wrong
                    .borrow_mut()
                    .push(format!("PROJECTED | {name} | {form} | {projected:?}"));
            }
            say(
                "PROJECTED",
                projected.and_then(|value| match &one {
                    Some(_) => guarded(|| run(&value)),
                    None => Ok(in_parts(&value)),
                }),
            );
            for (way, mode) in [
                (
                    "COLLECTED monomials",
                    crate::tensor::CollectionMode::Monomials,
                ),
                (
                    "COLLECTED factored",
                    crate::tensor::CollectionMode::Factored,
                ),
            ] {
                for (head, symbol) in [
                    ("epsilon", *crate::epsilon::EPSILON_SYMBOL),
                    (
                        "v0",
                        SPENSO_TAG.rank_one_tensor_symbol("steps_between_tests::v0"),
                    ),
                    (
                        "a",
                        SPENSO_TAG.rank_one_tensor_symbol("steps_between_tests::a"),
                    ),
                    (
                        "p",
                        SPENSO_TAG.rank_one_tensor_symbol("steps_between_tests::p"),
                    ),
                ] {
                    say(
                        &format!("{way}, selects {head}"),
                        guarded(|| collected(mode, symbol, text))
                            .and_then(|value| guarded(|| run(&value))),
                    );
                }
            }
        }
    }
    let wrong = wrong.into_inner();
    assert!(wrong.is_empty(), "wrong without a word: {wrong:#?}");
    assert!(
        wrong_apart.is_empty(),
        "with names of its own: {wrong_apart:?}"
    );
}

/// Each public entrance of the collector with a text in which a sum inside a bracket has the name of a sum, or of an open
/// index, beside it. Without a name of its own `(m + p(x) q(x)) p(x) s(x)` becomes `m p.s + p.p q.s`. The two entrances that
/// only answer yes or no are called with an unequal value: they compare the names as they are written, so they never took
/// the false value for the text, and never see that the right one with other names is equal.
#[test]
fn the_entrances_of_the_collector() {
    test_initialize();
    prepare();
    use spenso::{shadowing::TensorCollectFilter, structure::partial::PartialStructure};
    use symbolica::id::ConditionResult;
    let spaces = BmhvSpaces::new(
        symbol!("steps_between_tests::d"),
        symbol!("steps_between_tests::dh"),
    )
    .unwrap();
    let head =
        |name: &str| SPENSO_TAG.rank_one_tensor_symbol(&format!("steps_between_tests::{name}"));
    let m = Atom::var(symbol!("steps_between_tests::m"));
    type Part = SymbolicTensor<PartialStructure>;
    type Rows = Vec<(Part, Part)>;
    let whole = |rows: Outcome<Rows>| -> Outcome<Atom> {
        Ok(rows?
            .into_iter()
            .fold(Atom::Zero, |sum, (selected, coefficient)| {
                sum + selected.into_expression() * coefficient.into_expression()
            }))
    };
    let mut wrong = Vec::new();
    let mut refused = Vec::new();
    for space in [LorentzSpace::Full, LorentzSpace::Bar] {
        let v = |name: &str, n: i64| function!(head(name), slot(&spaces, space, n));
        let pair = |a: &str, b: &str, n: i64| v(a, n) * v(b, n);
        let tensor = |value: &Atom| SymbolicTensor::infer(value.clone()).map_err(text);
        let normal = |value: &Atom| value_of(&spaces, value).map(|value| parts(&spaces, &value));
        let mut say = |what: &str, result: Outcome<bool>| {
            println!("STEP ENTRANCE | {space:?} | {what} | {result:?}");
            match result {
                Ok(true) => {}
                Ok(false) => wrong.push(format!("{space:?} | {what}")),
                Err(_) => refused.push(format!("{space:?} | {what}")),
            }
        };
        // every index is closed; the names 12 and 13 stand once each
        let shared = (&m + pair("p", "q", 11)) * pair("p", "s", 11);
        let right = &m * pair("p", "s", 12) + pair("p", "q", 12) * pair("p", "s", 13);
        let false_value = &m * pair("p", "s", 12) + pair("p", "p", 12) * pair("q", "s", 13);
        // x is open beside the bracket and summed inside it; it is closed with r only behind the entrance
        let open = (&m + pair("p", "q", 11)) * v("p", 11);
        let open_right = &m * pair("p", "r", 12) + pair("p", "q", 12) * pair("p", "r", 13);
        for (form, value, by_hand, behind) in [
            ("closed beside the bracket", &shared, &right, Atom::num(1)),
            ("open beside the bracket", &open, &open_right, v("r", 11)),
        ] {
            let by_hand = normal(by_hand).unwrap();
            let same = |result: Outcome<Atom>| Ok(normal(&(result? * &behind))? == by_hand);
            for (selects, only_p) in [("p", true), ("p and q", false)] {
                let select = |part: AtomView<'_>| {
                    matches!(part, AtomView::Fun(f) if f.get_symbol() == head("p")
                        || !only_p && f.get_symbol() == head("q"))
                };
                say(
                    &format!("coefficient_list_with, selects {selects} | {form}"),
                    guarded(|| {
                        let rows = tensor(value)?.coefficient_list_with(select).map_err(text);
                        same(whole(rows))
                    }),
                );
            }
            say(
                &format!("coefficient_list | {form}"),
                guarded(|| {
                    let filter = TensorCollectFilter::<0>::TaggedTensors;
                    same(whole(tensor(value)?.coefficient_list(filter).map_err(text)))
                }),
            );
            say(
                &format!("collect | {form}"),
                guarded(|| {
                    let filter = TensorCollectFilter::<0>::TaggedTensors;
                    let value = tensor(value)?.collect(filter).map_err(text)?;
                    same(Ok(value.into_expression()))
                }),
            );
        }
        let filter = TensorCollectFilter::<0>::TaggedTensors;
        say(
            "coefficients_are_zero, the text less the false value",
            guarded(|| {
                let answer = tensor(&(&shared - &false_value))?.coefficients_are_zero(filter);
                Ok(answer.map_err(text)? != ConditionResult::True)
            }),
        );
        say(
            "coefficients_equal, the text and the false value",
            guarded(|| {
                let answer = tensor(&shared)?.coefficients_equal(&tensor(&false_value)?, filter);
                Ok(answer.map_err(text)? != ConditionResult::True)
            }),
        );
        // A right text that is refused, as the algebra refuses it: the name is counted inside an argument too.
        let inside =
            function!(symbol!("steps_between_tests::f"), pair("p", "q", 11)) * pair("p", "q", 11);
        let algebra = guarded(|| first_call(&spaces, &inside));
        let collector =
            guarded(|| collected(crate::tensor::CollectionMode::Monomials, head("p"), &inside));
        println!("STEP ARGUMENT | {space:?} | {algebra:?} | {collector:?}");
        for error in [
            algebra.map(|_| ()).unwrap_err(),
            collector.map(|_| ()).unwrap_err(),
        ] {
            assert!(
                error.to_string().contains("two sums have one name"),
                "{error}"
            );
        }
    }
    assert!(wrong.is_empty(), "wrong without a word: {wrong:#?}");
    assert!(refused.is_empty(), "refused, but right: {refused:#?}");
}

/// Texts of a file, so that a new one needs no new build: the variable GAMMALOOP_TEXTS names it. A line holds a name,
/// the value by hand or `-`, and the text, with ` | ` between them, in the notation of `STEP TEXT`; symbols without a
/// namespace belong to `steps_between_tests`.
#[test]
#[ignore = "a tool: reads the file that GAMMALOOP_TEXTS names"]
fn texts_of_a_file() {
    test_initialize();
    prepare();
    let file = std::env::var("GAMMALOOP_TEXTS").expect("GAMMALOOP_TEXTS names a file");
    let spaces = BmhvSpaces::new(
        symbol!("steps_between_tests::d"),
        symbol!("steps_between_tests::dh"),
    )
    .unwrap();
    for name in "a b c e h k l p q r s t u v w p1 p2 p3 p4 v0 v1 v2 v3 v4".split(' ') {
        SPENSO_TAG.rank_one_tensor_symbol(&format!("steps_between_tests::{name}"));
    }
    for n in 1..5 {
        SPENSO_TAG.tensor_symbol(&format!("steps_between_tests::b{n}"));
    }
    for (space, what) in [(LorentzSpace::Bar, "PiBar"), (LorentzSpace::Hat, "PiHat")] {
        let example = BmhvSpaces::embedding(
            space,
            slot(&spaces, LorentzSpace::Full, 11),
            slot(&spaces, space, 12),
        );
        println!("STEP TEXT | {what} | {}", example.to_canonical_string());
    }
    let parse = |text: &str| -> Outcome<Atom> {
        Atom::parse(
            &text.to_owned(),
            "steps_between_tests",
            symbolica::parser::ParseSettings::default(),
        )
        .map_err(self::text)
    };
    let mut wrong = Vec::new();
    for line in std::fs::read_to_string(&file).unwrap().lines() {
        let [name, by_hand, text] = line.splitn(3, " | ").collect::<Vec<_>>()[..] else {
            panic!("three columns are wanted: {line}")
        };
        let by_hand = (by_hand != "-").then(|| parse(by_hand).unwrap());
        let by_hand = by_hand.map(|value| parts(&spaces, &in_one_notation(&spaces, &value)));
        let text = parse(text).unwrap();
        println!("STEP TEXT | {name} | {}", text.to_canonical_string());
        // a value has to be the right one; a refusal is no value
        if let (Some(false), Some(_)) = report(name, "as it is", by_hand.as_ref(), || {
            value_of(&spaces, &text).map(|value| parts(&spaces, &value))
        }) {
            wrong.push(name.to_owned());
        }
        let indexed = guarded(|| indexed_value_of(&spaces, &text));
        let indexed = indexed.map_or_else(
            |why| format!("refused {why}"),
            |v| parts(&spaces, &v).to_string(),
        );
        println!("STEP INDEXED | {name} | {indexed}");
        let first = guarded(|| first_call(&spaces, &text));
        let first = first.map_or_else(|why| format!("refused {why}"), |v| v.to_string());
        println!("STEP FIRST | {name} | {first}");
    }
    assert!(wrong.is_empty(), "wrong values: {wrong:?}");
}
