//! One name summed in `d` and, in the same term, summed in four dimensions: each line with the shared name and with a
//! name of its own for the second pair, against the value by hand. The dimension belongs to an index, so both texts
//! mean the same; the split of a full pair into a barred and a hatted pair of the same name does not know that.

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
    atom::{Atom, AtomCore, AtomView, Symbol},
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

#[derive(Clone, Copy)]
enum Letter {
    /// A gamma matrix with the name of this number.
    Slot(LorentzSpace, i64),
    /// A slashed barred vector.
    Slash(i64),
    Gamma5,
}

/// The algebra as `integrated::simplify` of `gammalooprs` sets it, on the text as it is written, then again on the result
/// until nothing changes; `d = 4 + dh`.
fn value_of(spaces: &BmhvSpaces, value: &Atom, indexed: bool) -> Outcome<Atom> {
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(*spaces))),
        epsilon: true,
        ..Default::default()
    };
    let once = |value: &Atom, indexed: bool| -> Outcome<Atom> {
        macro_rules! run {
            ($infer:ident) => {
                SymbolicTensor::$infer(value.clone())
                    .map_err(text)?
                    .simplify_algebra(&settings)
                    .map_err(text)?
                    .to_dots()
                    .map_err(text)?
                    .into_expression()
            };
        }
        Ok(if indexed {
            run!(infer_indexed)
        } else {
            run!(infer)
        })
    };
    let mut value = once(value, indexed)?.expand();
    for _ in 0..8 {
        let next = once(&value, false)?.expand();
        if next == value {
            break;
        }
        value = next;
    }
    let slot_head = Minkowski {}.to_symbolic([Atom::num(4)]);
    let slot_head = slot_head.get_symbol();
    let full = spaces.dimension(LorentzSpace::Full);
    Ok(value
        .replace_map(|part, _, out| match part {
            AtomView::Fun(f) if Some(f.get_symbol()) == slot_head => **out = part.to_owned(),
            part if part == full.as_view() => {
                **out = Atom::num(4) + spaces.dimension(LorentzSpace::Hat);
            }
            _ => {}
        })
        .expand())
}

#[test]
fn one_name_in_two_dimensions() {
    test_initialize();
    prepare();
    use LorentzSpace::{Bar, Full, Hat};
    let spaces = BmhvSpaces::new(
        symbol!("two_dimensions_tests::d"),
        symbol!("two_dimensions_tests::dh"),
    )
    .unwrap();
    let slot = |space: LorentzSpace, n: i64| {
        let name = Atom::var(symbol!(&format!("two_dimensions_tests::x{n}")));
        Minkowski {}.to_symbolic([spaces.dimension(space), name])
    };
    let head = |n: i64| -> Symbol {
        SPENSO_TAG.rank_one_tensor_symbol(&format!("two_dimensions_tests::p{n}"))
    };
    let vector = |n: i64| function!(head(n), Minkowski {}.to_symbolic([spaces.dimension(Bar)]));
    let letter = |start: Atom, end: Atom, letter: Letter| match letter {
        Letter::Slot(space, n) => function!(AGS.gamma, start, end, slot(space, n)),
        Letter::Slash(n) => function!(AGS.gamma, start, end, vector(n)),
        Letter::Gamma5 => function!(AGS.gamma5, start, end),
    };
    // a trace as one object, and as separate matrices joined by spinor names that start at `first`
    let one_word = |letters: &[Letter]| {
        let of = |l: &Letter| {
            letter(
                Atom::var(SPENSO_TAG.chain_in),
                Atom::var(SPENSO_TAG.chain_out),
                *l,
            )
        };
        trace!(Bispinor {}.to_symbolic([Atom::num(4)]); letters.iter().map(of).collect::<Vec<_>>())
    };
    let separate = |first: usize, letters: &[Letter]| {
        let spin = |n: usize| {
            let name = Atom::var(symbol!(&format!(
                "two_dimensions_tests::i{}",
                first + n % letters.len()
            )));
            Bispinor {}.to_symbolic([Atom::num(4), name])
        };
        letters
            .iter()
            .enumerate()
            .fold(Atom::num(1), |product, (n, l)| {
                product * letter(spin(n), spin(n + 1), *l)
            })
    };
    let dot = |a: i64, b: i64| function!(SPENSO_TAG.dot, vector(a), vector(b));
    let dh = spaces.dimension(Hat);
    let d = Atom::num(4) + &dh;
    let two_minus_d = Atom::num(2) - &d;
    use Letter::{Gamma5, Slash, Slot};
    const X: i64 = 11;
    // a term: its words, a pair of vectors with the second name or none; `y` is the name of the pair in four dimensions
    type Term<'a> = Box<dyn Fn(i64) -> (Vec<Vec<Letter>>, bool) + 'a>;
    let first = || -> Term<'_> {
        Box::new(|y| {
            let word = vec![Slot(Full, X), Slot(Bar, y), Slot(Full, X), Slot(Bar, y)];
            (vec![word], false)
        })
    };
    let second = || -> Term<'_> {
        Box::new(|y| {
            let mut word = vec![Slot(Full, X), Gamma5, Slot(Full, X), Gamma5];
            word.extend([Slot(Bar, y), Slot(Bar, y)]);
            (vec![word], false)
        })
    };
    let lines: Vec<(&str, Vec<Term<'_>>, Atom)> = vec![
        ("tr(F B F B)", vec![first()], Atom::num(16) * &two_minus_d),
        (
            "tr(F J F J B B)",
            vec![second()],
            Atom::num(16) * (&dh - Atom::num(4)),
        ),
        (
            "tr(F B F B) + tr(F J F J B B)",
            vec![first(), second()],
            Atom::num(-96),
        ),
        (
            "tr(F a F b) p(y) q(y)",
            vec![Box::new(|_| {
                (
                    vec![vec![Slot(Full, X), Slash(1), Slot(Full, X), Slash(2)]],
                    true,
                )
            })],
            Atom::num(4) * &two_minus_d * dot(1, 2) * dot(3, 4),
        ),
        (
            "tr(F F a b) p(y) q(y)",
            vec![Box::new(|_| {
                (
                    vec![vec![Slot(Full, X), Slot(Full, X), Slash(1), Slash(2)]],
                    true,
                )
            })],
            Atom::num(4) * &d * dot(1, 2) * dot(3, 4),
        ),
        (
            "tr(F a F b) tr(B a B b)",
            vec![Box::new(|y| {
                let words = vec![
                    vec![Slot(Full, X), Slash(1), Slot(Full, X), Slash(2)],
                    vec![Slot(Bar, y), Slash(3), Slot(Bar, y), Slash(4)],
                ];
                (words, false)
            })],
            Atom::num(-32) * &two_minus_d * dot(1, 2) * dot(3, 4),
        ),
    ];
    let mut wrong_with_two_names = 0;
    for (name, terms, by_hand) in &lines {
        let by_hand = by_hand.expand();
        for form in ["one word", "separate matrices"] {
            for (names, y) in [("two names", 12), ("one name", X)] {
                let value = Atom::add_many(
                    terms
                        .iter()
                        .enumerate()
                        .map(|(t, term)| {
                            let (words, pair) = term(y);
                            let mut product = Atom::num(1);
                            for (w, word) in words.iter().enumerate() {
                                product *= if form == "one word" {
                                    one_word(word)
                                } else {
                                    separate(100 * t + 10 * w + 1, word)
                                };
                            }
                            if pair {
                                for n in [3, 4] {
                                    product *= function!(head(n), slot(Bar, y));
                                }
                            }
                            product
                        })
                        .collect::<Vec<_>>()
                        .as_slice(),
                );
                for (way, indexed) in [("infer", false), ("infer_indexed", true)] {
                    let before = counts();
                    let found = guarded(|| value_of(&spaces, &value, indexed));
                    let equal = found.as_ref().is_ok_and(|found| *found == by_hand);
                    wrong_with_two_names += usize::from(names == "two names" && !equal);
                    println!(
                        "TWO | {name} | {form} | {way} | {names} | {} | {} | by hand {by_hand}",
                        if equal { "equal" } else { "DIFFERENT" },
                        found.map_or_else(|why| format!("refused: {why}"), |v| v.to_string())
                    );
                    for (kind, times) in counts() {
                        let new = times - before.get(&kind).copied().unwrap_or(0);
                        if new > 0 && !kind.contains(" | ") {
                            println!(
                                "TWO COUNT | {name} | {form} | {way} | {names} | {kind} | {new}"
                            );
                        }
                    }
                }
            }
        }
    }
    assert_eq!(
        wrong_with_two_names, 0,
        "a line with two names differs from the value by hand"
    );
}
