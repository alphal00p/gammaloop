//! A power of a Dirac word inside `plan_reduction`: the value as it stands against the
//! product in which every copy has names of its own, exactly. The functions are those beside this file.
//!
//! The reference never holds two words in one product: every trace and every chain is reduced alone, with names of its
//! own, and only then the results are multiplied.

use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    panic::{AssertUnwindSafe, catch_unwind},
};

use spenso::{
    chain,
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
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
    tensor::{AlgebraSettings, SymbolicTensor, simplification::ReductionRequest},
    test_support::test_initialize,
};

type Outcome<T> = Result<T, String>;

static MINKOWSKI: std::sync::LazyLock<Symbol> = std::sync::LazyLock::new(|| {
    let slot = Minkowski {}.to_symbolic([Atom::num(4)]);
    match slot.as_view() {
        AtomView::Fun(slot) => slot.get_symbol(),
        _ => unreachable!("a representation is a function"),
    }
});

/// The settings with which GammaLoop calls the algebra on an integrated value.
fn settings_of(spaces: BmhvSpaces) -> AlgebraSettings {
    AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    }
}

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

struct Algebra {
    spaces: BmhvSpaces,
    settings: AlgebraSettings,
    /// Words reduced alone.
    alone: HashMap<Atom, Atom>,
}

impl Algebra {
    fn new(spaces: BmhvSpaces) -> Self {
        Self {
            spaces,
            settings: settings_of(spaces),
            alone: HashMap::new(),
        }
    }

    /// The shared planner alone, without the tensor rules of the scheme before it.
    fn planned(&self, value: &Atom) -> Outcome<Atom> {
        Ok(SymbolicTensor::infer(value.clone())
            .map_err(text)?
            .plan_reduction(ReductionRequest::Algebra(&self.settings))
            .map_err(text)?
            .into_expression())
    }

    /// The whole algebra of the scheme, to scalar products, until nothing changes; then one notation.
    fn finished(&self, value: &Atom) -> Outcome<Atom> {
        let mut value = value.expand();
        for _ in 0..8 {
            let next = SymbolicTensor::infer(value.clone())
                .map_err(text)?
                .simplify_algebra(&self.settings)
                .map_err(text)?
                .to_dots()
                .map_err(text)?
                .into_expression()
                .expand();
            if next == value {
                break;
            }
            value = next;
        }
        Ok(self.one_notation(&value))
    }

    /// The whole algebra on the value as it is written, then [`Self::finished`].
    fn finished_as_it_stands(&self, value: &Atom) -> Outcome<Atom> {
        let once = SymbolicTensor::infer(value.clone())
            .map_err(text)?
            .simplify_algebra(&self.settings)
            .map_err(text)?
            .into_expression();
        self.finished(&once)
    }

    /// `d = 4 + dh`, and a scalar product in `d` dimensions as the sum of the barred and the hatted one.
    fn one_notation(&self, value: &Atom) -> Atom {
        let full = self.spaces.dimension(LorentzSpace::Full);
        let of = |vector: AtomView<'_>| match vector {
            AtomView::Fun(f) => match f.iter().last() {
                Some(AtomView::Fun(slot)) if slot.get_nargs() == 1 => {
                    Some(slot.get(0).to_owned() == full)
                }
                _ => None,
            },
            _ => None,
        };
        value
            .replace_map(|part, _, out| {
                if let AtomView::Fun(f) = part
                    && f.get_symbol() == SPENSO_TAG.dot
                    && f.get_nargs() == 2
                    && of(f.get(0)) == Some(true)
                    && of(f.get(1)) == Some(true)
                {
                    **out = Atom::add_many(
                        [LorentzSpace::Bar, LorentzSpace::Hat]
                            .map(|space| {
                                function!(
                                    SPENSO_TAG.dot,
                                    self.spaces.compact_vector_in(f.get(0), space),
                                    self.spaces.compact_vector_in(f.get(1), space)
                                )
                            })
                            .as_slice(),
                    );
                }
            })
            // the dimension as a factor, not the one that names a slot or a vector's space
            .replace_map(|part, _, out| match part {
                AtomView::Fun(f)
                    if f.get_symbol() == *MINKOWSKI
                        || f.get_symbol().has_tag(&SPENSO_TAG.tensor)
                        || f.get_symbol().has_tag(&SPENSO_TAG.representation) =>
                {
                    **out = part.to_owned();
                }
                part if part == full.as_view() => {
                    **out = Atom::num(4) + self.spaces.dimension(LorentzSpace::Hat);
                }
                _ => {}
            })
            .expand()
    }

    /// One word alone.
    fn word(&mut self, word: &Atom) -> Outcome<Atom> {
        if let Some(known) = self.alone.get(word) {
            return Ok(known.clone());
        }
        let reduced = self.finished(word)?;
        self.alone.insert(word.clone(), reduced.clone());
        Ok(reduced)
    }

    /// The reference: in every term of the expanded value each word, each copy of a power with names of its own, alone;
    /// then the product, which holds no word.
    fn apart(&mut self, value: &Atom) -> Outcome<Atom> {
        let expanded = value.expand();
        let mut fresh = 0;
        let mut sum = Vec::new();
        for term in terms(&expanded) {
            let mut product = Atom::num(1);
            for factor in factors(&term) {
                let (base, copies) = match factor.as_view() {
                    AtomView::Pow(power) if holds_word(factor.as_view()) => {
                        let (base, exponent) = power.get_base_exp();
                        let copies = i64::try_from(exponent)
                            .ok()
                            .filter(|n| *n > 0)
                            .ok_or("a power of a word that is no positive number")?;
                        (base.to_owned(), copies)
                    }
                    _ => (factor.clone(), 1),
                };
                if !holds_word(base.as_view()) {
                    product *= factor;
                    continue;
                }
                if !matches!(base.as_view(), AtomView::Fun(f)
                    if [SPENSO_TAG.trace, SPENSO_TAG.chain].contains(&f.get_symbol()))
                {
                    return Err(format!("no single word: {}", short(&base)));
                }
                for copy in 0..copies {
                    let (word, metrics) = if copy == 0 {
                        (base.clone(), Atom::num(1))
                    } else {
                        own_names(&base, &mut fresh)
                    };
                    let reduced = self.word(&word)?;
                    // the names that the reduction gave are summed: new ones for each word of the product
                    product *= renamed_sums(&reduced, &word, &mut fresh) * metrics;
                }
            }
            if holds_word(product.as_view()) {
                return Err(format!("a word is left: {}", short(&product)));
            }
            sum.push(product);
        }
        self.finished(&Atom::add_many(&sum))
    }

    /// `Ok(None)`: both are zero; `Ok(Some(equal))` else.
    fn same(&self, value: &Atom, reference: &Atom) -> Outcome<&'static str> {
        let difference = (value - reference).expand();
        let equal = difference.is_zero() || {
            let one = |value: &Atom| -> Outcome<Atom> {
                Ok(SymbolicTensor::infer(value.clone())
                    .map_err(text)?
                    .canonize()
                    .map_err(text)?
                    .into_expression()
                    .expand())
            };
            (one(value)? - one(reference)?).expand().is_zero()
        };
        Ok(match (equal, reference.is_zero()) {
            (true, true) => "equal, zero",
            (true, false) => "equal, not zero",
            (false, _) => "DIFFERENT",
        })
    }
}

fn short(value: &Atom) -> String {
    value
        .to_string()
        .replace('\n', " ")
        .chars()
        .take(400)
        .collect()
}

fn terms(value: &Atom) -> Vec<Atom> {
    match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
        single => vec![single.to_owned()],
    }
}

fn factors(term: &Atom) -> Vec<Atom> {
    match term.as_view() {
        AtomView::Mul(product) => product.iter().map(|part| part.to_owned()).collect(),
        single => vec![single.to_owned()],
    }
}

fn is_slot(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(f)
        if f.get_nargs() == 2 && f.get_symbol().has_tag(&SPENSO_TAG.representation))
}

fn holds_word(view: AtomView<'_>) -> bool {
    let spinor = Bispinor {}.to_symbolic([Atom::num(4)]);
    let AtomView::Fun(spinor) = spinor.as_view() else {
        unreachable!("a representation is a function")
    };
    view.contains_symbol(spinor.get_symbol())
}

/// The slots of a word (no sum inside) and how often each stands in it.
fn slots(view: AtomView<'_>) -> BTreeMap<String, (Atom, usize)> {
    let mut found = BTreeMap::new();
    view.visitor(&mut |part| {
        if is_slot(part) {
            found
                .entry(part.to_canonical_string())
                .or_insert_with(|| (part.to_owned(), 0))
                .1 += 1;
            return false;
        }
        true
    });
    found
}

fn new_name(slot: &Atom, fresh: &mut i64) -> Atom {
    *fresh += 1;
    let AtomView::Fun(f) = slot.as_view() else {
        unreachable!("a slot is a function")
    };
    let name = symbol!(&format!("word_powers_tests::own_{fresh}"));
    function!(f.get_symbol(), f.get(0), Atom::var(name))
}

fn with_names(value: &Atom, names: &BTreeMap<String, Atom>) -> Atom {
    value.replace_map(|part, _, out| {
        if is_slot(part)
            && let Some(name) = names.get(&part.to_canonical_string())
        {
            **out = name.clone();
        }
    })
}

/// `word` with a new name for every slot, and the metrics that join its open slots to the old names.
fn own_names(word: &Atom, fresh: &mut i64) -> (Atom, Atom) {
    let mut names = BTreeMap::new();
    let mut metrics = Atom::num(1);
    for (key, (slot, times)) in slots(word.as_view()) {
        let name = new_name(&slot, fresh);
        if times == 1 {
            metrics *= ETS.metric_literal(&slot, &name);
        }
        names.insert(key, name);
    }
    (with_names(word, &names), metrics)
}

/// `reduced` with new names for the slots that `word` does not have open: they are summed in each term.
fn renamed_sums(reduced: &Atom, word: &Atom, fresh: &mut i64) -> Atom {
    let open: BTreeSet<String> = slots(word.as_view())
        .into_iter()
        .filter(|(_, (_, times))| *times == 1)
        .map(|(key, _)| key)
        .collect();
    let names = slots(reduced.as_view())
        .into_iter()
        .filter(|(key, _)| !open.contains(key))
        .map(|(key, (slot, _))| (key, new_name(&slot, fresh)))
        .collect();
    with_names(reduced, &names)
}

// ------------------------------------------------------------------ texts written by hand

fn own_spaces() -> BmhvSpaces {
    BmhvSpaces::new(
        symbol!("word_powers_tests::d"),
        symbol!("word_powers_tests::dh"),
    )
    .unwrap()
}

/// Squares and higher powers of a trace and of an open chain given to the planner directly, without the tensor rules
/// before it: the value of each line, and of the same line through the whole algebra.
#[test]
fn a_power_of_a_word_given_to_the_planner_directly() {
    test_initialize();
    let spaces = own_spaces();
    let mut algebra = Algebra::new(spaces);
    let slot = |space: LorentzSpace, n: i64| {
        Minkowski {}.to_symbolic([
            spaces.dimension(space),
            Atom::var(symbol!(&format!("word_powers_tests::x{n}"))),
        ])
    };
    let head = |n: i64| SPENSO_TAG.rank_one_tensor_symbol(&format!("word_powers_tests::p{n}"));
    let vector = |space: LorentzSpace, n: i64| {
        function!(head(n), Minkowski {}.to_symbolic([spaces.dimension(space)]))
    };
    let at = |n: i64, slot: Atom| function!(head(n), slot);
    let letter = |argument: Atom| {
        function!(
            AGS.gamma,
            SPENSO_TAG.chain_in,
            SPENSO_TAG.chain_out,
            argument
        )
    };
    let bare = |head: Symbol| function!(head, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    let tr = |letters: Vec<Atom>| trace!(Bispinor {}.to_symbolic([Atom::num(4)]); letters);
    let spin = |n: i64| {
        Bispinor {}.to_symbolic([
            Atom::num(4),
            Atom::var(symbol!(&format!("word_powers_tests::i{n}"))),
        ])
    };
    use LorentzSpace::{Bar, Full, Hat};
    let gamma = |space, n| letter(slot(space, n));
    let slash = |space, n| letter(vector(space, n));
    let five = || bare(AGS.gamma5);
    let minus = || bare(AGS.projm);
    let line = |letters: Vec<Atom>| chain!(spin(1), spin(2); letters);
    let two_full = tr(vec![gamma(Full, 1), slash(Full, 1)]);
    let mut lines: Vec<(&str, Atom)> = vec![
        ("tr(g^mu p)^2, full", two_full.pow(2)),
        (
            "tr(g^mu pb)^2",
            tr(vec![gamma(Full, 1), slash(Bar, 1)]).pow(2),
        ),
        (
            "tr(g^mu ph)^2",
            tr(vec![gamma(Full, 1), slash(Hat, 1)]).pow(2),
        ),
        (
            "tr(g^mu p P-)^2",
            tr(vec![gamma(Full, 1), slash(Full, 1), minus()]).pow(2),
        ),
        (
            "tr(g^mu p g^nu q g5)^2",
            tr(vec![
                gamma(Full, 1),
                slash(Full, 1),
                gamma(Full, 2),
                slash(Full, 2),
                five(),
            ])
            .pow(2),
        ),
        (
            "tr(g^mu pb qb kb g5)^2",
            tr(vec![
                gamma(Full, 1),
                slash(Bar, 1),
                slash(Bar, 2),
                slash(Bar, 3),
                five(),
            ])
            .pow(2),
        ),
        (
            "tr(gb^mu p)^2",
            tr(vec![gamma(Bar, 1), slash(Full, 1)]).pow(2),
        ),
        (
            "tr(gb^mu pb)^2",
            tr(vec![gamma(Bar, 1), slash(Bar, 1)]).pow(2),
        ),
        (
            "tr(gh^mu ph)^2",
            tr(vec![gamma(Hat, 1), slash(Hat, 1)]).pow(2),
        ),
        (
            "tr(gb^mu pb gb^nu qb g5)^2",
            tr(vec![
                gamma(Bar, 1),
                slash(Bar, 1),
                gamma(Bar, 2),
                slash(Bar, 2),
                five(),
            ])
            .pow(2),
        ),
        (
            "tr(gb^mu ph gb^nu qh g5)^2",
            tr(vec![
                gamma(Bar, 1),
                slash(Hat, 1),
                gamma(Bar, 2),
                slash(Hat, 2),
                five(),
            ])
            .pow(2),
        ),
        (
            "tr(gb^1..6 g5)^2",
            tr((1..=6).map(|n| gamma(Bar, n)).chain([five()]).collect()).pow(2),
        ),
        ("tr(p q)^3", tr(vec![slash(Full, 1), slash(Full, 2)]).pow(3)),
        (
            "tr(g^mu p g_mu q)^3, summed inside",
            tr(vec![
                gamma(Full, 1),
                slash(Full, 1),
                gamma(Full, 1),
                slash(Full, 2),
            ])
            .pow(3),
        ),
        (
            "tr(g^mu p g_mu q P-)^2, summed inside",
            tr(vec![
                gamma(Full, 1),
                slash(Full, 1),
                gamma(Full, 1),
                slash(Full, 2),
                minus(),
            ])
            .pow(2),
        ),
        (
            "tr(g^mu p)^2 + tr(q k)^2, in a sum",
            two_full.pow(2) + tr(vec![slash(Full, 2), slash(Full, 3)]).pow(2),
        ),
        (
            "tr(g^mu p)^2 tr(g^nu p) q(nu)",
            two_full.pow(2) * tr(vec![gamma(Full, 2), slash(Full, 1)]) * at(2, slot(Full, 2)),
        ),
        (
            "chain(g^mu pb g5)^2",
            line(vec![gamma(Full, 1), slash(Bar, 1), five()]).pow(2),
        ),
        (
            "chain(gb^mu pb g5)^2",
            line(vec![gamma(Bar, 1), slash(Bar, 1), five()]).pow(2),
        ),
        (
            "chain(gh^mu pb)^2",
            line(vec![gamma(Hat, 1), slash(Bar, 1)]).pow(2),
        ),
        (
            "chain(gb^1 gb^2 gb^3 g5)^2",
            line(vec![gamma(Bar, 1), gamma(Bar, 2), gamma(Bar, 3), five()]).pow(2),
        ),
    ];
    // barred letters alone: letters that join the copies beside letters summed inside the word (1 to 4 join, 11 and 12 are
    // summed); the rule for two letters between a pair writes `4 g(n, r) tr(rest)`, with `n` summed inside
    let eight = |last: Vec<Atom>| {
        let names = [11, 12, 1, 11, 2, 3, 12, 4];
        let letters = names.into_iter().map(|n| gamma(Bar, n));
        letters.chain(last).collect::<Vec<_>>()
    };
    let six = |last: Vec<Atom>| {
        let names = [11, 12, 1, 11, 2, 12];
        let letters = names.into_iter().map(|n| gamma(Bar, n));
        letters.chain(last).collect::<Vec<_>>()
    };
    lines.extend([
        (
            "tr(gb^mnr m ab n c)^2, r a b c join",
            tr(eight(vec![])).pow(2),
        ),
        (
            "tr(gb^mnr m ab n c P-)^2, r a b c join",
            tr(eight(vec![minus()])).pow(2),
        ),
        (
            "tr(gb^mnr m ab n c g5)^2, r a b c join",
            tr(eight(vec![five()])).pow(2),
        ),
        ("tr(gb^mnr m a n)^2, r a join", tr(six(vec![])).pow(2)),
        (
            "chain(gb^mnr m a n g5)^2, r a join",
            line(six(vec![five()])).pow(2),
        ),
        (
            "tr(gb^m gb^r gb_m gb^a)^2, r a join",
            tr([11, 1, 11, 2].map(|n| gamma(Bar, n)).to_vec()).pow(2),
        ),
        (
            "tr(g^m gb^r g_m gb^a)^2, r a join, m full",
            tr(vec![
                gamma(Full, 11),
                gamma(Bar, 1),
                gamma(Full, 11),
                gamma(Bar, 2),
            ])
            .pow(2),
        ),
    ]);
    // the letters as the model's vertices give them: every vertex of a fermion line is a barred letter and a projector (its
    // metric to the boson's slot stands outside the word), a scalar's is the projector alone, and full letters come from
    // the propagators only: a full vector, or a full slot after the tensor reduction
    let line_of = |pairs: Vec<(Option<i64>, Atom)>| {
        pairs
            .into_iter()
            .flat_map(|(vertex, propagator)| {
                vertex
                    .map(|n| gamma(Bar, n))
                    .into_iter()
                    .chain([minus(), propagator])
            })
            .collect::<Vec<_>>()
    };
    let scalar_line = |propagators: [Atom; 2]| {
        let [first, second] = propagators;
        vec![minus(), first, bare(AGS.projp), second]
    };
    lines.extend([
        (
            "vertices: tr(gb^1 P- p gb^2 P- q)^2, 1 2 join",
            tr(line_of(vec![
                (Some(1), slash(Full, 1)),
                (Some(2), slash(Full, 2)),
            ]))
            .pow(2),
        ),
        (
            "vertices: tr(gb^1 P- g^2 gb^3 P- g^4)^2, 1 2 3 4 join",
            tr(line_of(vec![
                (Some(1), gamma(Full, 2)),
                (Some(3), gamma(Full, 4)),
            ]))
            .pow(2),
        ),
        (
            "vertices: tr(gb^1 P- g^2 gb^3 P- q)^2, 1 2 3 join",
            tr(line_of(vec![
                (Some(1), gamma(Full, 2)),
                (Some(3), slash(Full, 2)),
            ]))
            .pow(2),
        ),
        (
            "vertices: tr(gb^1 P- g^m gb^2 P- g_m)^2, 1 2 join",
            tr(line_of(vec![
                (Some(1), gamma(Full, 11)),
                (Some(2), gamma(Full, 11)),
            ]))
            .pow(2),
        ),
        (
            "vertices: tr(gb^1 P- g^m gb^2 P- g^n gb^3 P- g_m gb^4 P- g_n)^2, 1 to 4 join",
            tr(line_of(vec![
                (Some(1), gamma(Full, 11)),
                (Some(2), gamma(Full, 12)),
                (Some(3), gamma(Full, 11)),
                (Some(4), gamma(Full, 12)),
            ]))
            .pow(2),
        ),
        (
            "vertices: the same with barred propagators",
            tr(line_of(vec![
                (Some(1), gamma(Bar, 11)),
                (Some(2), gamma(Bar, 12)),
                (Some(3), gamma(Bar, 11)),
                (Some(4), gamma(Bar, 12)),
            ]))
            .pow(2),
        ),
        (
            "vertices: tr(gb^m P- g^1 gb^n P- g^2 gb_m P- g^3 gb_n P- g^4)^2, 1 to 4 join, full",
            tr(line_of(vec![
                (Some(11), gamma(Full, 1)),
                (Some(12), gamma(Full, 2)),
                (Some(11), gamma(Full, 3)),
                (Some(12), gamma(Full, 4)),
            ]))
            .pow(2),
        ),
        (
            "vertices: tr(P- p P+ q)^2, scalars",
            tr(scalar_line([slash(Full, 1), slash(Full, 2)])).pow(2),
        ),
        (
            "vertices: tr(P- g^1 P+ g^2)^2, scalars, 1 2 join",
            tr(scalar_line([gamma(Full, 1), gamma(Full, 2)])).pow(2),
        ),
        (
            "vertices: tr(P- g^1 P+ q)^2, scalars, 1 joins",
            tr(scalar_line([gamma(Full, 1), slash(Full, 2)])).pow(2),
        ),
        (
            "vertices: two loops of names of their own, joined by PiBar(h, v): no power at the start",
            tr(line_of(vec![
                (Some(21), gamma(Full, 1)),
                (Some(22), gamma(Full, 2)),
            ])) * tr(line_of(vec![
                (Some(23), gamma(Full, 1)),
                (Some(24), gamma(Full, 2)),
            ])) * [(3, 21), (4, 22), (3, 23), (4, 24)]
                .map(|(h, v)| function!(BMHV.bar, slot(Full, h), slot(Bar, v)))
                .into_iter()
                .fold(Atom::num(1), |all, one| all * one),
        ),
    ]);
    // a value with full letters that were not split before
    lines.push((
        "tr(g^mu p)^2 k.k, with a scalar product beside it",
        two_full.pow(2) * at(3, slot(Full, 3)).pow(2),
    ));
    let mut different = BTreeSet::new();
    for (name, value) in &lines {
        let reference = guarded(|| algebra.apart(value));
        let planned = guarded(|| algebra.finished(&algebra.planned(value)?));
        let whole = guarded(|| algebra.finished(value));
        let judge = |found: &Outcome<Atom>| match (&reference, found) {
            (Err(error), _) => format!("no reference: {error}"),
            (_, Err(error)) => format!("refused: {error}"),
            (Ok(reference), Ok(found)) => guarded(|| algebra.same(found, reference))
                .map_or_else(|error| format!("not compared: {error}"), str::to_owned),
        };
        let (first, second) = (judge(&planned), judge(&whole));
        println!("BY HAND | {name} | the planner alone: {first} | the whole algebra: {second}");
        let show = |value: &Outcome<Atom>| value.as_ref().map_or("none".into(), short);
        if first == "DIFFERENT" || second == "DIFFERENT" {
            different.insert(*name);
            println!(
                "    reference {} | planner {} | whole {}",
                show(&reference),
                show(&planned),
                show(&whole)
            );
        }
    }
    println!(
        "BY HAND | {} lines, {} different",
        lines.len(),
        different.len()
    );
    assert!(different.is_empty(), "wrong: {different:?}");
}

fn kind(outcome: &str) -> &str {
    outcome.split(':').next().unwrap_or(outcome)
}

// ------------------------------------------------------------------ every short word

/// All ways to name `length` letters, each name once (it joins the copies) or twice (it is summed inside), names
/// numbered in the order of their first letter.
fn namings(length: usize) -> Vec<Vec<usize>> {
    let mut all = vec![Vec::new()];
    for _ in 0..length {
        all = all
            .into_iter()
            .flat_map(|names: Vec<usize>| {
                let next = names.iter().max().map_or(0, |n| n + 1);
                let once = (0..next).filter(|n| names.iter().filter(|m| *m == n).count() == 1);
                once.chain([next])
                    .map(|n| names.iter().copied().chain([n]).collect())
                    .collect::<Vec<Vec<usize>>>()
            })
            .collect();
    }
    all
}

/// The square of every trace of `length` barred and hatted letters (only barred ones if `hatted` is false), alone and
/// with a projector or a `gamma5` at its end: the planner alone and the whole algebra against the reference.
fn every_word(length: usize, hatted: bool, number: usize, shares: usize) {
    test_initialize();
    let spaces = own_spaces();
    let mut algebra = Algebra::new(spaces);
    let letter = |space: LorentzSpace, n: usize| {
        let name = Atom::var(symbol!(&format!("word_powers_tests::x{n}")));
        let slot = Minkowski {}.to_symbolic([spaces.dimension(space), name]);
        function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, slot)
    };
    let mut words = Vec::new();
    for names in namings(length) {
        let blocks = names.iter().max().map_or(0, |n| n + 1);
        for hats in 0..if hatted { 1_usize << blocks } else { 1 } {
            for (ending, last) in [
                ("", None),
                (" P-", Some(AGS.projm)),
                (" g5", Some(AGS.gamma5)),
            ] {
                words.push((names.clone(), hats, ending, last));
            }
        }
    }
    let mut counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut different = 0;
    for (names, hats, ending, last) in words.into_iter().skip(number).step_by(shares) {
        let hat = |n: usize| hats >> n & 1 == 1;
        let space = |n| {
            if hat(n) {
                LorentzSpace::Hat
            } else {
                LorentzSpace::Bar
            }
        };
        let word = names
            .iter()
            .map(|n| letter(space(*n), *n))
            .chain(last.map(|head| function!(head, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out)));
        let value =
            trace!(Bispinor {}.to_symbolic([Atom::num(4)]); word.collect::<Vec<_>>()).pow(2);
        let text = names
            .iter()
            .map(|n| format!("{}{n}", if hat(*n) { "h" } else { "b" }))
            .collect::<Vec<_>>()
            .join(" ");
        let times = |n: &usize| names.iter().filter(|m| *m == n).count();
        let class = match (
            names.iter().any(|n| times(n) == 1),
            names.iter().any(|n| times(n) == 2),
        ) {
            (true, false) => "all letters join the copies",
            (false, _) => "all letters summed inside",
            (true, true) => "letters that join and letters summed inside",
        };
        let reference = guarded(|| algebra.apart(&value));
        let planned = guarded(|| algebra.finished(&algebra.planned(&value)?));
        let whole = guarded(|| algebra.finished(&value));
        for (way, found) in [("planner alone", planned), ("whole algebra", whole)] {
            let outcome = match (&reference, &found) {
                (Err(error), _) => format!("no reference: {error}"),
                (_, Err(error)) => format!("refused: {error}"),
                (Ok(reference), Ok(found)) => guarded(|| algebra.same(found, reference))
                    .map_or_else(|error| format!("not compared: {error}"), str::to_owned),
            };
            *counts
                .entry(format!(
                    "{length} letters | {class} | {way} | {}",
                    kind(&outcome)
                ))
                .or_default() += 1;
            if !outcome.starts_with("equal") {
                different += 1;
                println!("SHORT | tr({text}{ending})^2 | {class} | {way} | {outcome}");
            }
        }
    }
    for (what, times) in &counts {
        println!("COUNT | share {number} of {shares} | {what} | {times}");
    }
    assert_eq!(different, 0, "wrong or refused");
}

macro_rules! short_words {
    ($($name:ident: $length:literal, $hatted:literal, $number:literal of $shares:literal;)*) => {
        $(#[test]
        fn $name() {
            every_word($length, $hatted, $number, $shares);
        })*
    };
}

short_words! {
    short_words_2: 2, true, 0 of 1;
    short_words_4: 4, true, 0 of 1;
    short_words_6_0: 6, true, 0 of 6;
    short_words_6_1: 6, true, 1 of 6;
    short_words_6_2: 6, true, 2 of 6;
    short_words_6_3: 6, true, 3 of 6;
    short_words_6_4: 6, true, 4 of 6;
    short_words_6_5: 6, true, 5 of 6;
    barred_words_8_0: 8, false, 0 of 8;
    barred_words_8_1: 8, false, 1 of 8;
    barred_words_8_2: 8, false, 2 of 8;
    barred_words_8_3: 8, false, 3 of 8;
    barred_words_8_4: 8, false, 4 of 8;
    barred_words_8_5: 8, false, 5 of 8;
    barred_words_8_6: 8, false, 6 of 8;
    barred_words_8_7: 8, false, 7 of 8;
}

// ------------------------------------------------------------------ full letters summed inside, by hand

/// Squares and cubes with a full letter summed inside the base, beside open ones. The
/// expected values are calculated by hand: `g^m g^a g_m = (2 - d) g^a`, `g^m g^a g^b g_m = 4 g(a, b) + (d - 4) g^a g^b`,
/// `g^m g_m = d`, `Tr 1 = 4`, `gb(a, a) = 4`, `d = 4 + dh`. The last two lines are only printed: they ask what a label
/// that is summed in two spaces does, with a power and without one.
#[test]
fn full_letters_summed_inside_a_power() {
    test_initialize();
    let spaces = own_spaces();
    let algebra = Algebra::new(spaces);
    use LorentzSpace::{Bar, Full, Hat};
    let slot = |space: LorentzSpace, n: i64| {
        let name = Atom::var(symbol!(&format!("word_powers_tests::x{n}")));
        Minkowski {}.to_symbolic([spaces.dimension(space), name])
    };
    let tr = |letters: &[(LorentzSpace, i64)]| {
        let letters = letters.iter().map(|(space, n)| {
            function!(
                AGS.gamma,
                SPENSO_TAG.chain_in,
                SPENSO_TAG.chain_out,
                slot(*space, *n)
            )
        });
        trace!(Bispinor {}.to_symbolic([Atom::num(4)]); letters.collect::<Vec<_>>())
    };
    let dh = spaces.dimension(Hat);
    let d = Atom::num(4) + &dh;
    let two_minus_d = Atom::num(2) - &d;
    let metric = ETS.metric_literal(slot(Bar, 1), slot(Bar, 2));
    // the names 1 to 4 join the copies, 11 and 12 are summed inside
    let lines = [
        // all in four dimensions: two letters between the pair 11 leave `4 g(12, 1) Tr(2 3 12 4)`, so the word is
        // `4 Tr(2 3 1 4)`, and the square of `Tr(2 3 1 4)` is 16 * 40
        (
            "tr(gb^m gb^n gb^a gb_m gb^b gb^c gb_n gb^e)^2",
            tr(&[11, 12, 1, 11, 2, 3, 12, 4].map(|n| (Bar, n))).pow(2),
            Atom::num(16 * 640),
        ),
        (
            "tr(g^m g^a gb^b g_m)^2",
            tr(&[(Full, 11), (Full, 1), (Bar, 2), (Full, 11)]).pow(2),
            Atom::num(1024) + Atom::num(512) * &dh + Atom::num(64) * dh.pow(2),
        ),
        (
            "tr(g^m g^a g_m g^b)^2",
            tr(&[(Full, 11), (Full, 1), (Full, 11), (Full, 2)]).pow(2),
            Atom::num(16) * two_minus_d.pow(2) * &d,
        ),
        (
            "tr(g^m g_m gb^a gb^b)^2",
            tr(&[(Full, 11), (Full, 11), (Bar, 1), (Bar, 2)]).pow(2),
            Atom::num(64) * d.pow(2),
        ),
        (
            "tr(g^m gb^a g_m gb^b)^2",
            tr(&[(Full, 11), (Bar, 1), (Full, 11), (Bar, 2)]).pow(2),
            Atom::num(64) * two_minus_d.pow(2),
        ),
        (
            "tr(g^m g^n g_m g_n)^2",
            tr(&[(Full, 11), (Full, 12), (Full, 11), (Full, 12)]).pow(2),
            (Atom::num(4) * &d * &two_minus_d).pow(2),
        ),
        (
            "tr(g^m g^n g_m g_n)^3",
            tr(&[(Full, 11), (Full, 12), (Full, 11), (Full, 12)]).pow(3),
            (Atom::num(4) * &d * &two_minus_d).pow(3),
        ),
        (
            "(tr(g^m gb^a g_m gb^b) + gb(a, b))^2",
            (tr(&[(Full, 11), (Bar, 1), (Full, 11), (Bar, 2)]) + &metric).pow(2),
            Atom::num(4) * (Atom::num(4) * &two_minus_d + Atom::num(1)).pow(2),
        ),
        (
            "(tr(g^m g^a g_m gb^b) + g(a, bb))^2",
            (tr(&[(Full, 11), (Full, 1), (Full, 11), (Bar, 2)])
                + BmhvSpaces::embedding(Bar, slot(Full, 1), slot(Bar, 2)))
            .pow(2),
            Atom::num(4) * (Atom::num(4) * &two_minus_d + Atom::num(1)).pow(2),
        ),
    ];
    // one label for two indices in two spaces: 11 is summed in `d` inside the word and in 4 outside of it, once without
    // a power; the outer factor is 256
    let outer = tr(&[(Bar, 11), (Bar, 3)]) * tr(&[(Bar, 3), (Bar, 11), (Bar, 4), (Bar, 4)]);
    let word = tr(&[(Full, 11), (Bar, 1), (Full, 11), (Bar, 2)]);
    let two_spaces = [
        (
            "tr(g^m gb^a g_m gb^b) tr(gb^a gb^b), and m barred outside",
            &word * tr(&[(Bar, 1), (Bar, 2)]) * &outer,
            Atom::num(64 * 256) * &two_minus_d,
        ),
        (
            "tr(g^m gb^a g_m gb^b)^2, and m barred outside",
            word.pow(2) * &outer,
            Atom::num(64 * 256) * two_minus_d.pow(2),
        ),
    ];
    let mut different = 0;
    for (name, value, expected) in lines.iter().chain(&two_spaces) {
        let expected = expected.expand();
        for (way, found) in [
            (
                "planner alone",
                guarded(|| algebra.finished(&algebra.planned(value)?)),
            ),
            (
                "whole algebra",
                guarded(|| algebra.finished_as_it_stands(value)),
            ),
        ] {
            let equal = found.as_ref().is_ok_and(|found| *found == expected);
            let apart = two_spaces.iter().any(|(other, _, _)| other == name);
            different += usize::from(!equal && !apart);
            let word = if equal { "equal" } else { "DIFFERENT" };
            println!(
                "FULL | {name} | {way} | {word} | {} | by hand {expected}",
                found.map_or_else(|why| format!("refused: {why}"), |v| v.to_string())
            );
        }
    }
    println!("FULL | {different} of {} different", 2 * lines.len());
    assert_eq!(different, 0, "wrong or refused");
}
