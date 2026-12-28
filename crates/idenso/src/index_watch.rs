//! Detectors for one name of a summed index in the copies of a power, and counters of
//! what the rules met.
//!
//! `f^n` with an index summed inside `f` is a product of `n` sums. A rewriting that enters the base once writes one name
//! into all copies, and the expanded product `(p(x) q(x))^2 = p(x)^2 q(x)^2` is another expression. A place that opens
//! such a power hands its result to [`check`], which looks for that case itself:
//!
//! - a name given by the place that stands more than twice in one term of the expanded value, the copies of a power
//!   counted, whatever holds it (`Reading::Given`);
//! - any index that stands more than twice in one product, a sum inside the base of a power being the copy's own
//!   (`Reading::Any`): `g(x, y)^4` is found, `trace(.. x .. x ..)^2` is not.
//!
//! An index is a slot's representation, dimension and label. Nothing is changed and nothing is refused here: the first
//! finding is kept for the caller ([`take_found`]). Without [`start`] on this thread no value is read.

use std::{
    cell::{Cell, RefCell},
    collections::{BTreeMap, HashMap, HashSet},
};

use spenso::{
    network::tags::SPENSO_TAG,
    structure::{abstract_index::DUMMY_INDEX_TAG, representation::RepName},
};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::{epsilon::EPSILON_SYMBOL, tensor::ReductionStatus};

/// How often a place was asked, and how much it had to decide on.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Place {
    /// Values read.
    pub asked: u64,
    /// Powers of a tensor with open slots only, `p(x)^2`, `g(x, y)^2`: one sum over the copies, not the case.
    pub powers_of_tensors: u64,
    /// Powers of an expression with a sum of its own, or that is a sum or a Dirac word with slots: the case, if the
    /// place writes a name into them.
    pub powers_of_sums: u64,
    /// Powers, of any exponent, with a Dirac matrix, chain or trace in the base: what the rules for such words do not
    /// know.
    pub powers_of_words: u64,
    /// Values with a name given by the place.
    pub with_given: u64,
    /// Values with the case itself.
    pub found: u64,
    /// Values with an index that stands more than twice only once every sum and power is multiplied out, and that the
    /// place did not give: `(p(x)^2 + q(x)^2) r(x) s(x)`. Counted, not refused: while the sum stays closed its name is
    /// its own.
    pub only_multiplied_out: u64,
}

/// The case itself.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Found {
    pub place: &'static str,
    /// The slot whose name the copies share.
    pub slot: Atom,
    pub times: u64,
    /// The term that holds it.
    pub term: Atom,
}

/// The rounds of the BMHV algebra's scheduler by the status they end with. "Deferred" hands the value on as it stands,
/// and no caller looks at the status: a pair of epsilons would go on unopened. A pair that its rule does not take, one
/// with a sum in an epsilon, is left in a round that ends as complete: [`Rounds::two_epsilons_left`] counts both.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Rounds {
    pub ended: u64,
    pub capped: u64,
    pub deferred: u64,
    /// Of the deferred ones: with an epsilon; with two or more of them in one product.
    pub deferred_with_epsilon: u64,
    pub deferred_with_two_epsilons: u64,
    /// Rounds of any status with two or more epsilons in one product of the value they leave.
    pub two_epsilons_left: u64,
}

/// What a thread has seen since [`start`].
#[derive(Clone, Debug, Default)]
pub struct Seen {
    pub places: BTreeMap<&'static str, Place>,
    pub found: Option<Found>,
    pub rounds: Rounds,
}

thread_local! {
    static SEEN: RefCell<Option<Seen>> = const { RefCell::new(None) };
    /// The place whose passes are read ([`passes`]), and Spenso's counter when it began.
    static PASSES: Cell<Option<(&'static str, usize)>> = const { Cell::new(None) };
}

/// Look from now on; what an outer watch has seen is handed back for [`stop`].
pub fn start() -> Option<Seen> {
    SEEN.replace(Some(Seen::default()))
}

/// The end of a watch: what it has seen; `outer` goes on.
pub fn stop(outer: Option<Seen>) -> Seen {
    SEEN.replace(outer).unwrap_or_default()
}

/// What the watch of this thread has seen so far.
pub fn seen() -> Option<Seen> {
    SEEN.with_borrow(Clone::clone)
}

/// The first finding, once.
pub fn take_found() -> Option<Found> {
    SEEN.with_borrow_mut(|seen| seen.as_mut().and_then(|seen| seen.found.take()))
}

/// Whether a watch is on.
pub fn is_on() -> bool {
    SEEN.with_borrow(Option::is_some)
}

/// Which names are counted.
#[derive(Clone, Copy)]
pub enum Reading<'f> {
    /// The names given by the place.
    Given(&'f dyn Fn(AtomView<'_>) -> bool),
    /// Every name.
    Any,
    /// Every name, in the expanded value as for `Given`, all its dimensions taken together: the rules split a pair in
    /// `d` into a barred and a hatted pair of the same name, so a name summed in `d` and in four dimensions can meet
    /// itself. The slot is given with the name in the place of the dimension.
    Joined,
}

/// `value` as it comes to `place`: its powers are counted.
pub fn look(place: &'static str, value: AtomView<'_>) {
    if is_on() {
        record(place, value, false, None, false);
    }
}

/// `value` as `place` reads it, with a case that `place` itself recognises: the slot, and how often its index stands.
pub fn report(place: &'static str, value: AtomView<'_>, found: Option<(Atom, u64)>) {
    if is_on() {
        let found = found.map(|(slot, times)| (slot, times, value.to_owned()));
        record(place, value, false, found, false);
    }
}

/// `value` is what `place` made: look for the case in it.
pub fn check(place: &'static str, value: AtomView<'_>, given: &dyn Fn(AtomView<'_>) -> bool) {
    if !is_on() {
        return;
    }
    let mut holds_given = false;
    value.visitor(&mut |part| {
        holds_given |= matches!(part, AtomView::Fun(f) if is_slot(part) && given(f.get(1)));
        !holds_given
    });
    let found = holds_given
        .then(|| repeated(value, Reading::Given(given)))
        .flatten()
        .or_else(|| repeated(value, Reading::Any));
    let closed = found.is_none() && repeated(value, Reading::Given(&|_| true)).is_some();
    record(place, value, holds_given, found, closed);
}

fn record(
    place: &'static str,
    value: AtomView<'_>,
    holds_given: bool,
    found: Option<(Atom, u64, Atom)>,
    only_multiplied_out: bool,
) {
    let mut own = Place {
        asked: 1,
        with_given: u64::from(holds_given),
        found: u64::from(found.is_some()),
        only_multiplied_out: u64::from(only_multiplied_out),
        ..Place::default()
    };
    count_powers(value, &mut own);
    word_powers::sums(place, value);
    SEEN.with_borrow_mut(|seen| {
        let Some(seen) = seen else { return };
        let entry = seen.places.entry(place).or_default();
        entry.asked += own.asked;
        entry.powers_of_tensors += own.powers_of_tensors;
        entry.powers_of_sums += own.powers_of_sums;
        entry.powers_of_words += own.powers_of_words;
        entry.with_given += own.with_given;
        entry.found += own.found;
        entry.only_multiplied_out += own.only_multiplied_out;
        if let Some((slot, times, term)) = found
            && seen.found.is_none()
        {
            seen.found = Some(Found {
                place,
                slot,
                times,
                term,
            });
        }
    });
}

/// [`check`] for a place that takes its names `d_N` from Spenso's counter: `before` is the counter when it began.
pub fn check_since(place: &'static str, value: AtomView<'_>, before: usize) {
    check(place, value, &|label| {
        spenso_dummy(label).is_some_and(|n| n >= before)
    });
}

/// Writes texts out, if asked: the calls of `plan_reduction` in which a power of a Dirac word appears behind a
/// pass, as files `call_N.txt` in the folder that the environment variable GAMMALOOP_WORD_POWERS names. One line each:
/// the node, the functions above, the settings, the value the call starts from, every value with such a power (its pass, its number of
/// powers, the largest exponent), and the value the call ends with. Nothing is changed.
pub mod word_powers {
    use std::cell::{Cell, RefCell};

    use super::*;

    /// How many values with such a power, how many powers, the largest exponent.
    type Sums = BTreeMap<(&'static str, String), [u64; 3]>;

    thread_local! {
        static FULL: Cell<Option<Symbol>> = const { Cell::new(None) };
        static BEHIND: Cell<bool> = const { Cell::new(false) };
        static CALL: RefCell<Option<Vec<String>>> = const { RefCell::new(None) };
        static NODE: RefCell<String> = const { RefCell::new(String::new()) };
        static WRITTEN: Cell<usize> = const { Cell::new(0) };
        static PASS: Cell<usize> = const { Cell::new(0) };
        static FRAMES: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
    }

    /// The counts of the process, from every thread.
    static SUMS: std::sync::Mutex<Sums> = std::sync::Mutex::new(BTreeMap::new());

    fn with_sums<T>(work: impl FnOnce(&mut Sums) -> T) -> T {
        work(&mut SUMS.lock().unwrap_or_else(|broken| broken.into_inner()))
    }

    /// One more `kind` at `place`: how many there are now.
    fn one_more(place: &'static str, kind: String) -> u64 {
        with_sums(|sums| {
            let entry = sums.entry((place, kind)).or_default();
            entry[0] += 1;
            entry[0]
        })
    }

    /// A function on the way to the algebra, and the line that called it; gone when the frame is dropped.
    pub struct Frame(bool);

    #[track_caller]
    pub fn frame(what: &str) -> Frame {
        if !is_on() {
            return Frame(false);
        }
        let at = std::panic::Location::caller();
        let file = at.file().rsplit('/').next().unwrap_or_default();
        FRAMES.with_borrow_mut(|frames| frames.push(format!("{what}, {file}:{}", at.line())));
        Frame(true)
    }

    impl Drop for Frame {
        fn drop(&mut self) {
            if self.0 {
                FRAMES.with_borrow_mut(Vec::pop);
            }
        }
    }

    /// Whether [`count_here`] was called.
    static HERE: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

    /// Counts from here on in this process, also if GAMMALOOP_WORD_POWERS names no folder. No text is written then.
    pub fn count_here() {
        HERE.store(true, std::sync::atomic::Ordering::Relaxed);
    }

    /// Whether anything is counted: the folder is named, or the process asked for it ([`count_here`]).
    pub fn is_on() -> bool {
        folder().is_some() || HERE.load(std::sync::atomic::Ordering::Relaxed)
    }

    fn folder() -> Option<&'static str> {
        static FOLDER: std::sync::LazyLock<Option<String>> =
            std::sync::LazyLock::new(|| std::env::var("GAMMALOOP_WORD_POWERS").ok());
        FOLDER.as_deref()
    }

    /// How often `slot` stands in one term of `view`, the copies of a power counted.
    fn times(view: AtomView<'_>, slot: AtomView<'_>) -> u64 {
        if view == slot {
            return 1;
        }
        match view {
            AtomView::Fun(f) => f.iter().map(|part| times(part, slot)).sum(),
            AtomView::Mul(product) => product.iter().map(|part| times(part, slot)).sum(),
            AtomView::Add(sum) => sum.iter().map(|part| times(part, slot)).max().unwrap_or(0),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                times(base, slot) * copies(exponent)
            }
            _ => 0,
        }
    }

    /// The powers in `value` whose base holds a Lorentz index: what the base is, the exponent, how many full slots
    /// join the copies and how many are summed inside each, how many full letters in the base stand on an index, how
    /// many slots are hatted; whether a full slot is there; and the power. Without `full` every dimension that is not
    /// a number is read as the full one.
    pub(super) fn powers(value: AtomView<'_>, full: Option<Symbol>) -> Vec<(String, bool, Atom)> {
        static LORENTZ: std::sync::LazyLock<Symbol> = std::sync::LazyLock::new(|| {
            let slot = spenso::structure::representation::Minkowski {}.to_symbolic([Atom::num(4)]);
            match slot.as_view() {
                AtomView::Fun(slot) => slot.get_symbol(),
                _ => unreachable!("a representation is a function"),
            }
        });
        // of a Lorentz slot: whether its dimension is a number, and whether it is the full one
        let space = |part: AtomView<'_>| match part {
            AtomView::Fun(slot) if is_slot(part) && slot.get_symbol() == *LORENTZ => {
                let dimension = slot.get(0);
                let number = matches!(dimension, AtomView::Num(_));
                Some((
                    number,
                    !number && full.is_none_or(|full| dimension.contains_symbol(full)),
                ))
            }
            _ => None,
        };
        let mut found = Vec::new();
        value.visitor(&mut |part| {
            let AtomView::Pow(power) = part else {
                return true;
            };
            let (base, exponent) = power.get_base_exp();
            let (mut slots, mut lorentz) = (std::collections::BTreeSet::new(), false);
            let (mut hatted, mut letters) = (0, 0);
            let mut every = std::collections::BTreeSet::new();
            base.visitor(&mut |part| {
                if let AtomView::Fun(f) = part
                    && f.get_symbol() == crate::dirac::AGS.gamma
                    && let Some(last) = f.iter().last()
                    && matches!(space(last), Some((_, true)))
                {
                    letters += 1;
                }
                let Some((number, is_full)) = space(part) else {
                    return true;
                };
                lorentz = true;
                hatted += u64::from(!number && !is_full);
                if is_full {
                    slots.insert(part.to_owned());
                }
                every.insert(part.to_owned());
                false
            });
            if lorentz {
                let kind = match base {
                    AtomView::Add(_) => "a sum",
                    AtomView::Mul(_) => "a product",
                    AtomView::Fun(f)
                        if f.get_symbol() == SPENSO_TAG.trace
                            || f.get_symbol() == SPENSO_TAG.chain =>
                    {
                        "a word"
                    }
                    _ => "one tensor",
                };
                let holds = match base {
                    AtomView::Add(_) | AtomView::Mul(_) if holds_word(base) => " with a word",
                    _ => "",
                };
                let joined = slots
                    .iter()
                    .filter(|slot| times(base, slot.as_view()) % 2 == 1)
                    .count();
                let inside = every
                    .iter()
                    .filter(|slot| times(base, slot.as_view()) % 2 == 0)
                    .count();
                let exponent = i64::try_from(exponent)
                    .map_or("not an integer".to_owned(), |exponent| exponent.to_string());
                let unknown = if full.is_none() { " (full or hatted)" } else { "" };
                found.push((
                    format!(
                        "power of {kind}{holds}, exponent {exponent}: full slots{unknown} {joined} joined {} inside, \
                         full letters on an index {letters}, hatted slots {hatted}, slots of any dimension {} joined {inside} inside",
                        slots.len() - joined,
                        every.len() - inside,
                    ),
                    !slots.is_empty(),
                    part.to_owned(),
                ));
            }
            true
        });
        found
    }

    /// Counts the [`powers`] of `value` at `place`; the first three values of each kind with a full slot are written out.
    fn count(place: &'static str, value: AtomView<'_>, full: Option<Symbol>) {
        let mut kinds: BTreeMap<String, (u64, bool, Atom)> = BTreeMap::new();
        for (kind, slot, power) in powers(value, full) {
            kinds.entry(kind).or_insert((0, slot, power)).0 += 1;
        }
        for (kind, (powers, slot, first)) in kinds {
            let times = with_sums(|sums| {
                let entry = sums.entry((place, kind.clone())).or_default();
                entry[0] += 1;
                entry[1] += powers;
                entry[0]
            });
            if slot && times <= 3 {
                let node = NODE.with_borrow(Clone::clone);
                write(
                    "powers_full.tsv",
                    place,
                    &kind,
                    &node,
                    &first,
                    value,
                );
            }
        }
    }

    fn write(
        file: &str,
        place: &str,
        kind: &str,
        node: &str,
        first: &Atom,
        value: AtomView<'_>,
    ) {
        use std::io::Write;
        let Some(folder) = folder() else { return };
        let whole = value.to_canonical_string();
        let whole = if whole.len() <= 200_000 {
            whole
        } else {
            format!("{} characters", whole.len())
        };
        let first = first.to_canonical_string();
        let line = format!("{place}\t{kind}\t{node}\t{first}\t{whole}\n");
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(format!("{folder}/{file}"))
            .and_then(|mut file| file.write_all(line.as_bytes()))
            .expect("the folder of GAMMALOOP_WORD_POWERS can be written");
    }

    /// The powers in `value`, as `place` reads it, whose base is a sum or a product that holds a tensor: counted by what
    /// the base holds, and the first three of each kind written out. All powers with an index: [`powers`].
    pub fn sums(place: &'static str, value: AtomView<'_>) {
        if !is_on() {
            return;
        }
        count(place, value, FULL.get());
        let mut found: BTreeMap<String, (u64, u64, Atom)> = BTreeMap::new();
        value.visitor(&mut |part| {
            let AtomView::Pow(power) = part else {
                return true;
            };
            let (base, exponent) = power.get_base_exp();
            let head = match base {
                AtomView::Add(_) => "sum",
                AtomView::Mul(_) => "product",
                _ => return true,
            };
            let (mut tensor, mut slot, mut epsilon) = (false, false, false);
            base.visitor(&mut |part| {
                if let AtomView::Fun(f) = part {
                    slot |= is_slot(part);
                    epsilon |= f.get_symbol() == *EPSILON_SYMBOL;
                    tensor |= f.get_symbol().has_tag(&SPENSO_TAG.tensor)
                        || f.get_symbol() == SPENSO_TAG.dot;
                }
                true
            });
            if tensor || slot || epsilon {
                let kind = format!(
                    "{head}{}{}{}{}",
                    if holds_word(base) { ", a word" } else { "" },
                    if epsilon { ", an epsilon" } else { "" },
                    if slot { ", an index" } else { "" },
                    if i64::try_from(exponent).is_ok_and(|n| n > 0) {
                        ""
                    } else {
                        ", exponent not positive"
                    },
                );
                let entry = found.entry(kind).or_insert_with(|| (0, 0, part.to_owned()));
                entry.0 += 1;
                entry.1 = entry.1.max(copies(exponent));
            }
            true
        });
        for (kind, (powers, largest, first)) in found {
            let times = with_sums(|sums| {
                let entry = sums.entry((place, kind.clone())).or_default();
                entry[0] += 1;
                entry[1] += powers;
                entry[2] = entry[2].max(largest);
                entry[0]
            });
            if times <= 3 {
                let kind = format!("{kind}\t{largest}");
                let node = NODE.with_borrow(Clone::clone);
                write("sums.tsv", place, &kind, &node, &first, value);
            }
        }
    }

    /// The Dirac words in the product `value` at `place`: the collected ones (traces and chains, the copies of a power
    /// counted) and how many of them stand below a power; the closed loops of separate matrices, and, if two have the
    /// same letters up to the names of their slots, at how many places the names agree in the pair that agrees most.
    /// The first ten of each kind with two words or two loops are written.
    pub fn words(place: &'static str, value: AtomView<'_>) {
        if !is_on() {
            return;
        }
        for (kind, two) in word_kinds(value) {
            let times = with_sums(|sums| {
                let entry = sums.entry((place, kind.clone())).or_default();
                entry[0] += 1;
                entry[0]
            });
            if two && times <= 10 {
                let node = NODE.with_borrow(Clone::clone);
                write(
                    "words.tsv",
                    place,
                    &kind,
                    &node,
                    &Atom::num(1),
                    value,
                );
            }
        }
    }

    /// A letter without its spinor slots and the names of its Lorentz slots, and those names.
    type Letter = (String, Vec<String>);

    /// The closed loops of separate matrices in a product: every factor with two spinor slots is a step from the name
    /// of one to that of the other. The second number: such factors in no closed loop.
    fn loops(factors: &[AtomView<'_>]) -> (Vec<Vec<Letter>>, usize) {
        let mut steps: Vec<([String; 2], Letter)> = Vec::new();
        for factor in factors {
            let AtomView::Fun(f) = factor else { continue };
            let spinor = |part: AtomView<'_>| is_slot(part) && holds_word(part);
            let ends: Vec<String> = f
                .iter()
                .filter(|part| spinor(*part))
                .map(|part| part.to_canonical_string())
                .collect();
            let Ok(ends) = <[String; 2]>::try_from(ends) else {
                continue;
            };
            let (mut head, mut names) = (f.get_symbol().get_stripped_name().to_owned(), Vec::new());
            for part in f.iter().filter(|part| !spinor(*part)) {
                match label(part) {
                    Some((_, dimension, name)) => {
                        head += &format!(" {}", dimension.to_canonical_string());
                        names.push(name.to_canonical_string());
                    }
                    None => head += &format!(" {}", part.to_canonical_string()),
                }
            }
            steps.push((ends, (head, names)));
        }
        let (mut closed, mut others) = (Vec::new(), 0);
        while let Some(([start, mut at], letter)) = steps.pop() {
            let mut letters = vec![letter];
            while at != start {
                let Some(next) = steps.iter().position(|(ends, _)| ends.contains(&at)) else {
                    break;
                };
                let ([a, b], letter) = steps.remove(next);
                at = if a == at { b } else { a };
                letters.push(letter);
            }
            if at == start {
                closed.push(letters);
            } else {
                others += letters.len();
            }
        }
        (closed, others)
    }

    /// If `a` and `b` have the same letters up to the names, read from any letter of `b` on in either direction: at how
    /// many places the names agree at most, and how many names there are.
    fn agreement(a: &[Letter], b: &[Letter]) -> Option<(usize, usize)> {
        if a.len() != b.len() {
            return None;
        }
        let all = a.iter().map(|(_, names)| names.len()).sum();
        let mut best = None;
        for reversed in [false, true] {
            let mut b = b.to_vec();
            if reversed {
                b.reverse();
            }
            for _ in 0..b.len() {
                b.rotate_left(1);
                if a.iter().zip(&b).all(|(a, b)| a.0 == b.0) {
                    let names = |word: &[Letter]| {
                        word.iter()
                            .flat_map(|(_, names)| names.clone())
                            .collect::<Vec<_>>()
                    };
                    let same = names(a)
                        .iter()
                        .zip(names(&b))
                        .filter(|(a, b)| *a == b)
                        .count();
                    best = best.max(Some(same));
                }
            }
        }
        best.map(|same| (same, all))
    }

    pub(super) fn word_kinds(value: AtomView<'_>) -> Vec<(String, bool)> {
        fn collect<'a>(view: AtomView<'a>, copies_of: u64, factors: &mut Vec<(AtomView<'a>, u64)>) {
            match view {
                AtomView::Mul(product) => product
                    .iter()
                    .for_each(|part| collect(part, copies_of, factors)),
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    collect(base, copies_of * copies(exponent), factors);
                }
                _ => factors.push((view, copies_of)),
            }
        }
        let is_word = |view: &AtomView<'_>| {
            matches!(view, AtomView::Fun(f)
                if f.get_symbol() == SPENSO_TAG.trace || f.get_symbol() == SPENSO_TAG.chain)
        };
        let mut kinds = Vec::new();
        let terms: Vec<AtomView<'_>> = match value {
            AtomView::Add(sum) => sum.iter().collect(),
            single => vec![single],
        };
        for term in terms {
            let mut factors = Vec::new();
            collect(term, 1, &mut factors);
            let words = || factors.iter().filter(|(view, _)| is_word(view));
            let number: u64 = words().map(|(_, copies)| copies).sum();
            let below: u64 = words().map(|(_, n)| if *n > 1 { *n } else { 0 }).sum();
            let separate: Vec<AtomView<'_>> = factors
                .iter()
                .filter(|(view, _)| !is_word(view))
                .map(|(view, _)| *view)
                .collect();
            let (closed, others) = loops(&separate);
            let mut best: Option<(usize, usize)> = None;
            for (at, one) in closed.iter().enumerate() {
                for other in &closed[at + 1..] {
                    best = best.max(agreement(one, other));
                }
            }
            let pair = match best {
                Some((same, all)) if same == all => ", two equal loops".to_owned(),
                Some((same, all)) => {
                    format!(", two loops of one shape with {same} of {all} names the same")
                }
                None if closed.len() > 1 => ", no two loops of one shape".to_owned(),
                None => String::new(),
            };
            kinds.push((
                format!(
                    "collected words {number}, below a power {below}; closed loops of separate matrices {}, matrices in \
                     no closed loop {}{pair}",
                    closed.len(),
                    if others > 0 { "yes" } else { "no" },
                ),
                number > 1 || closed.len() > 1,
            ));
        }
        kinds
    }

    /// What `value` holds at `place`: a trace, a chain, a matrix that stands alone, a letter of the full dimension `full`
    /// on an index or with a vector, and such a letter below a power. Values are counted, the first one of a full
    /// letter below a power is written out.
    pub fn facts(place: &'static str, value: AtomView<'_>, full: Symbol) {
        fn read(
            view: AtomView<'_>,
            full: Symbol,
            power: bool,
            inside: bool,
            facts: &mut std::collections::BTreeSet<std::borrow::Cow<'static, str>>,
        ) {
            match view {
                AtomView::Fun(f) => {
                    let head = f.get_symbol();
                    let word = head == SPENSO_TAG.trace || head == SPENSO_TAG.chain;
                    if head == SPENSO_TAG.trace {
                        facts.insert("a trace".into());
                        // a letter that is a sum counts once
                        let of = |head: Symbol| {
                            f.iter().filter(|part| part.contains_symbol(head)).count()
                        };
                        let axial = of(crate::dirac::AGS.gamma5) % 2 == 1;
                        facts.insert(
                            format!(
                                "a trace with {:02} gammas{}",
                                of(crate::dirac::AGS.gamma),
                                if axial { " and gamma5" } else { "" }
                            )
                            .into(),
                        );
                    } else if head == SPENSO_TAG.chain {
                        facts.insert("a chain".into());
                    } else if head == crate::dirac::AGS.gamma {
                        if !inside {
                            facts.insert("a separate matrix".into());
                        }
                        if let Some(AtomView::Fun(slot)) = f.iter().last() {
                            let slotted = is_slot(slot.as_view());
                            let mut of_full = false;
                            slot.as_view().visitor(&mut |part| {
                                of_full |=
                                    matches!(part, AtomView::Var(v) if v.get_symbol() == full);
                                !of_full
                            });
                            if of_full {
                                facts.insert(
                                    match (slotted, inside) {
                                        (true, true) => "a full letter with an index in a word",
                                        (true, false) => "a full letter with an index, separate",
                                        (false, _) => "a full letter with a vector",
                                    }
                                    .into(),
                                );
                                if power {
                                    facts.insert("a full letter below a power".into());
                                }
                            }
                        }
                    }
                    for part in f.iter() {
                        read(part, full, power, inside || word, facts);
                    }
                }
                AtomView::Mul(product) => product
                    .iter()
                    .for_each(|part| read(part, full, power, inside, facts)),
                AtomView::Add(sum) => sum
                    .iter()
                    .for_each(|part| read(part, full, power, inside, facts)),
                AtomView::Pow(p) => read(p.get_base(), full, true, inside, facts),
                _ => {}
            }
        }
        if !is_on() {
            return;
        }
        FULL.set(Some(full));
        count(place, value, Some(full));
        let mut found = std::collections::BTreeSet::from(["values".into()]);
        read(value, full, false, false, &mut found);
        for kind in found {
            let times = with_sums(|sums| {
                let entry = sums.entry((place, format!("holds: {kind}"))).or_default();
                entry[0] += 1;
                entry[0]
            });
            if let Some(folder) = folder()
                && kind == "a full letter below a power"
                && times <= 3
            {
                let number = WRITTEN.replace(WRITTEN.get() + 1);
                std::fs::write(
                    format!("{folder}/full_below_a_power_{number}.txt"),
                    format!("{place}\n{}\n", value.to_canonical_string()),
                )
                .expect("the folder of GAMMALOOP_WORD_POWERS can be written");
            }
        }
    }

    /// The name of a product with two or more factors that are sums with a tensor, or powers of such a sum.
    pub const TWO_SUMS: &str = "a product with two or more sums that hold a tensor";

    /// What `view` holds if it is a sum with a tensor.
    fn sum_with_tensor(view: AtomView<'_>) -> Option<&'static str> {
        let AtomView::Add(_) = view else { return None };
        let (mut tensor, mut index) = (false, false);
        view.visitor(&mut |part| {
            if let AtomView::Fun(f) = part {
                index |= is_slot(part);
                tensor |= f.get_symbol().has_tag(&SPENSO_TAG.tensor)
                    || f.get_symbol().has_tag(&SPENSO_TAG.representation)
                    || [SPENSO_TAG.dot, SPENSO_TAG.trace, SPENSO_TAG.chain]
                        .contains(&f.get_symbol())
                    || f.get_symbol() == *EPSILON_SYMBOL;
            }
            !index
        });
        index
            .then_some("with an index")
            .or(tensor.then_some("with vectors only"))
    }

    /// Whether `product` has two or more factors that are sums with a tensor, or powers of such a sum.
    fn has_two_sums(product: AtomView<'_>) -> bool {
        let AtomView::Mul(product) = product else {
            return false;
        };
        let sums = product.iter().filter(|part| match part {
            AtomView::Pow(power) => sum_with_tensor(power.get_base_exp().0).is_some(),
            _ => sum_with_tensor(*part).is_some(),
        });
        sums.count() > 1
    }

    /// The sums that hold a tensor and stand inside a product of `value`: for each, whether it is a factor, the base of a
    /// power or stands in an argument (of which function), and whether it holds an index or only compact vectors. A
    /// value that is a sum at the top is a sum of texts; its terms are read one by one.
    pub(super) fn inner_sums(value: AtomView<'_>) -> Vec<(String, Atom)> {
        fn read(view: AtomView<'_>, place: &str, found: &mut Vec<(String, Atom)>) {
            match view {
                AtomView::Add(sum) => {
                    if let Some(holds) = sum_with_tensor(view) {
                        found.push((format!("{place}, a sum {holds}"), view.to_owned()));
                    }
                    sum.iter().for_each(|part| read(part, place, found));
                }
                AtomView::Mul(product) => {
                    if has_two_sums(view) {
                        found.push((TWO_SUMS.to_owned(), view.to_owned()));
                    }
                    product
                        .iter()
                        .for_each(|part| read(part, "a factor", found));
                }
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    read(base, "the base of a power", found);
                    read(exponent, "an exponent", found);
                }
                AtomView::Fun(f) => {
                    let place = format!("an argument of {}", f.get_symbol().get_stripped_name());
                    f.iter().for_each(|part| read(part, &place, found));
                }
                _ => {}
            }
        }
        let mut found = Vec::new();
        match value {
            AtomView::Add(sum) => sum.iter().for_each(|part| read(part, "a term", &mut found)),
            _ => read(value, "the text", &mut found),
        }
        found
    }

    /// The texts at `place`: how many hold a sum of [`inner_sums`], by kind; and in how many an index stands more than
    /// twice in a term once every product and power is multiplied out, which is what two sums, or the copies of one,
    /// with a common name inside look like. The first three of each kind are written out.
    pub fn sums_inside(place: &'static str, value: AtomView<'_>) {
        if !is_on() {
            return;
        }
        let callers = FRAMES.with_borrow(|frames| frames.join(" > "));
        let note = |kind: String, first: &Atom| {
            if !callers.is_empty() {
                one_more(place, format!("{kind} | {callers}"));
            }
            let times = one_more(place, kind.clone());
            if times <= 3 && !first.is_one() {
                let node = NODE.with_borrow(Clone::clone);
                write("sums_inside.tsv", place, &kind, &node, first, value);
            }
        };
        note("texts".into(), &Atom::num(1));
        let sums = inner_sums(value);
        if let Some((_, first)) = sums.first() {
            note("a sum with a tensor inside a product".into(), first);
        }
        for (kind, first) in sums.into_iter().collect::<BTreeMap<_, _>>() {
            note(kind, &first);
        }
        if let Some((slot, _, _)) = repeated(value, Reading::Given(&|_| true)) {
            note("an index more than twice, multiplied out".into(), &slot);
        } else if let Some((slot, _, _)) = repeated(value, Reading::Joined) {
            note(format!("{TWO_DIMENSIONS}, multiplied out"), &slot);
        }
    }

    /// The name of a kind: a name that stands more than twice in a term only with its dimensions taken together.
    pub const TWO_DIMENSIONS: &str = "one name more than twice in two dimensions";

    /// What the rules did with a power, or with a product of two sums.
    pub(crate) enum Rules<'a> {
        /// They wrote every copy by itself.
        EachCopy,
        /// They wrote every copy by itself, each with names of its own: what it is now, and whether a name was drawn.
        Apart(&'a Atom, bool),
        /// A rule for the whole product applied: other factors were rewritten, or the product was multiplied out. What it is
        /// now, and whether a name was drawn.
        Beside(&'a Atom, bool),
        /// They went into it once: what it is now, and whether a name was drawn.
        Once(&'a Atom, bool),
    }

    /// Whether [`rules`] is asked for a power with this base: a function, or a sum that holds a tensor.
    pub(crate) fn watches_power(base: AtomView<'_>) -> bool {
        is_on() && (matches!(base, AtomView::Fun(_)) || sum_with_tensor(base).is_some())
    }

    /// Whether [`rules`] is asked for this product: two or more of its factors are sums with a tensor.
    pub(crate) fn watches_product(product: AtomView<'_>) -> bool {
        is_on() && has_two_sums(product)
    }

    /// The rules of `place` met `value`, a power or a product of two sums. A power whose base they went into once and
    /// changed has the same new text in every copy: whether a name was drawn there, and whether an index stands more than
    /// twice in a term once everything is multiplied out, before and behind. The first three texts of each kind are written.
    pub(crate) fn rules(place: &'static str, value: AtomView<'_>, done: Rules<'_>) {
        if !is_on() {
            return;
        }
        let what = match value {
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let exponent = exponent.to_canonical_string();
                let head = match base {
                    AtomView::Add(_) => {
                        format!("a sum {}", sum_with_tensor(base).unwrap_or("of scalars"))
                    }
                    AtomView::Fun(f) => {
                        let head = f.get_symbol();
                        let name = if head == SPENSO_TAG.trace {
                            "a trace"
                        } else if head == SPENSO_TAG.chain {
                            "a chain"
                        } else if head == *EPSILON_SYMBOL {
                            "an epsilon"
                        } else if head == SPENSO_TAG.dot {
                            "a scalar product"
                        } else {
                            "another function"
                        };
                        let inner = inner_sums(base);
                        format!(
                            "{name}{}",
                            if inner.is_empty() {
                                ""
                            } else {
                                " that holds a sum"
                            }
                        )
                    }
                    _ => "another base".to_owned(),
                };
                format!("a power of {head}, exponent {exponent}")
            }
            _ => TWO_SUMS.to_owned(),
        };
        let twice = |value: AtomView<'_>| repeated(value, Reading::Given(&|_| true)).is_some();
        let joined = |value: AtomView<'_>| repeated(value, Reading::Joined).is_some();
        let before = twice(value);
        let before_joined = !before && joined(value);
        // The result: an index too often in it, and for a product whether two of its sums have become equal (or a sum was
        // multiplied by itself), so that a power of a sum stands there now.
        let behind = |new: AtomView<'_>| {
            let twice = twice(new);
            let squared = matches!(value, AtomView::Mul(_))
                && inner_sums(new)
                    .iter()
                    .any(|(kind, _)| kind.starts_with("the base of a power"));
            format!(
                "an index more than twice behind it {}{}{}",
                if twice { "yes" } else { "no" },
                if !twice && joined(new) {
                    format!(", {TWO_DIMENSIONS} behind it")
                } else {
                    String::new()
                },
                if squared {
                    ", a power of a sum behind it"
                } else {
                    ""
                }
            )
        };
        let (how, new) = match done {
            Rules::EachCopy => ("each copy by itself".to_owned(), None),
            Rules::Apart(new, drawn) => (
                format!(
                    "each copy by itself, a name drawn {}, {}",
                    if drawn { "yes" } else { "no" },
                    behind(new.as_view())
                ),
                Some(new),
            ),
            Rules::Beside(new, drawn) => (
                format!(
                    "a rule for the whole product, a name drawn {}, {}",
                    if drawn { "yes" } else { "no" },
                    behind(new.as_view())
                ),
                Some(new),
            ),
            Rules::Once(new, _) if new.as_view() == value => {
                ("entered once, not changed".into(), None)
            }
            Rules::Once(new, drawn) => (
                format!(
                    "entered once, CHANGED, a name drawn {}, {}",
                    if drawn { "yes" } else { "no" },
                    behind(new.as_view())
                ),
                Some(new),
            ),
        };
        let kind = format!(
            "{what}: {how}{}",
            if before {
                ", an index more than twice before".to_owned()
            } else if before_joined {
                format!(", {TWO_DIMENSIONS} before")
            } else {
                String::new()
            }
        );
        if one_more(place, kind.clone()) <= 3 {
            let node = NODE.with_borrow(Clone::clone);
            let new = new.map_or(value, |new| new.as_view());
            write(
                "rules.tsv",
                place,
                &kind,
                &node,
                &value.to_owned(),
                new,
            );
        }
    }

    /// `value` had a sum with a name inside that stands beside the sum too, so the sums got names of their own.
    pub(crate) fn note_names_apart(step: &'static str, value: AtomView<'_>) {
        note(step, "sums with one name, made apart".to_owned(), value);
    }

    const TAKEN_OVER: &str = "the planner's contraction of a sum";

    /// A scalar that stands as a weight in a sum the planner contracts, once for each sum: whether it holds an index with
    /// a name. `taken_over`: how often a term of this sum took names over before.
    pub(crate) fn scalar_of_a_sum(value: AtomView<'_>, taken_over: usize) -> bool {
        let mut named = false;
        value.visitor(&mut |part| {
            named |= is_slot(part);
            !named
        });
        note(TAKEN_OVER, "a scalar".to_owned(), value);
        if named {
            note(
                TAKEN_OVER,
                "a scalar that holds an index with a name".to_owned(),
                value,
            );
            if taken_over > 0 {
                note(
                    TAKEN_OVER,
                    "a scalar that holds an index with a name, after names were taken over"
                        .to_owned(),
                    value,
                );
            }
        }
        named
    }

    /// The pair `slot` of two separate matrices of the product `factors` is split into the parts of its space: whether its
    /// name stands in the product in another dimension.
    pub(crate) fn pair_split(factors: &[Atom], slot: AtomView<'_>, name: AtomView<'_>) {
        const PLACE: &str = "split_full_partners";
        let mut elsewhere = false;
        for factor in factors {
            factor.visitor(&mut |part| {
                elsewhere |= is_slot(part)
                    && part != slot
                    && matches!((part, slot), (AtomView::Fun(part), AtomView::Fun(slot))
                        if part.get_symbol() == slot.get_symbol() && part.iter().last() == Some(name));
                !elsewhere
            });
        }
        note(PLACE, "a pair split".to_owned(), slot);
        if elsewhere {
            let product = Atom::mul_many(factors.iter().cloned());
            note(
                PLACE,
                "a pair split, its name in the same product in another dimension".to_owned(),
                product.as_view(),
            );
        }
    }

    /// A term took over the names of an earlier equal term of its sum, which has `named` scalars that hold an index with
    /// a name; the heads of the tensors of the term.
    pub(crate) fn names_taken_over(named: usize, heads: &[String]) {
        if !is_on() {
            return;
        }
        let with = if named > 0 {
            ", in a sum with a scalar that holds an index with a name"
        } else {
            ""
        };
        note(
            TAKEN_OVER,
            format!(
                "the names of an equal term taken over{with}: {}",
                heads.join(" ")
            ),
            Atom::num(1).as_view(),
        );
    }

    /// One more `kind` at `place`; the first three are written out with `value`.
    pub fn note(place: &'static str, kind: String, value: AtomView<'_>) {
        if !is_on() {
            return;
        }
        if one_more(place, kind.clone()) <= 3 {
            let node = NODE.with_borrow(Clone::clone);
            write(
                "notes.tsv",
                place,
                &kind,
                &node,
                &Atom::num(1),
                value,
            );
        }
    }

    /// How often each kind was counted at `place` in this process.
    pub fn counted(place: &str) -> BTreeMap<String, u64> {
        with_sums(|sums| {
            sums.iter()
                .filter(|((at, _), _)| *at == place)
                .map(|((_, kind), [values, ..])| (kind.clone(), *values))
                .collect()
        })
    }

    /// The rule for three gammas with an epsilon, which draws a new name, on a word with `gammas` gammas.
    pub(crate) fn three_gammas(gammas: usize) {
        if is_on() {
            with_sums(|sums| {
                let kind = format!("a word with {gammas:02} gammas");
                sums.entry(("the rule for three gammas", kind)).or_default()[0] += 1;
            });
        }
    }

    /// The end of an evaluation: the counts of the process up to here as lines of `sums_count.tsv`.
    pub fn finish() {
        let Some(folder) = folder() else { return };
        let text: String = with_sums(|sums| {
            sums.iter()
                .map(|((place, kind), [values, powers, largest])| {
                    format!("{place}\t{kind}\t{values}\t{powers}\t{largest}\n")
                })
                .collect()
        });
        std::fs::write(format!("{folder}/sums_count.tsv"), text)
            .expect("the folder of GAMMALOOP_WORD_POWERS can be written");
    }

    /// The node that is computed next.
    pub fn at_node(node: &str) {
        if is_on() {
            NODE.replace(node.to_owned());
        }
    }

    /// Runs `work` on `start`; `value` reads the value it ends with.
    pub(crate) fn call<T>(
        settings: impl std::fmt::Debug,
        start: AtomView<'_>,
        value: impl FnOnce(&T) -> Option<Atom>,
        work: impl FnOnce() -> T,
    ) -> T {
        if !is_on() {
            return work();
        }
        let outer = (CALL.replace(Some(Vec::new())), PASS.replace(0));
        BEHIND.set(false);
        let result = work();
        let lines = CALL.replace(outer.0).unwrap_or_default();
        PASS.set(outer.1);
        if let Some(folder) = folder()
            && !lines.is_empty()
        {
            let above = std::backtrace::Backtrace::force_capture().to_string();
            let above: Vec<&str> = above
                .lines()
                .map(str::trim)
                .filter(|line| line.contains("gammalooprs::") || line.contains("idenso::"))
                .collect();
            let end = value(&result).map_or("none".to_owned(), |end| end.to_canonical_string());
            let number = WRITTEN.replace(WRITTEN.get() + 1);
            let text = format!(
                "node\t{}\nabove\t{}\nsettings\t{settings:?}\nstart\t{}\n{}\nend\t{end}\n",
                NODE.with_borrow(Clone::clone),
                above.join(" < "),
                start.to_canonical_string(),
                lines.join("\n"),
            );
            let thread = format!("{:?}", std::thread::current().id()).replace(['(', ')'], "_");
            std::fs::write(format!("{folder}/call_{thread}{number}.txt"), text)
                .expect("the folder of GAMMALOOP_WORD_POWERS can be written");
        }
        result
    }

    /// The value behind one pass.
    pub(crate) fn pass(value: AtomView<'_>) {
        if !is_on() {
            return;
        }
        let number = PASS.replace(PASS.get() + 1);
        if let Some(full) = FULL.get() {
            facts("behind a pass", value, full);
        }
        let (mut powers, mut largest) = (0, 0);
        value.visitor(&mut |part| {
            if let AtomView::Pow(power) = part {
                let (base, exponent) = power.get_base_exp();
                if holds_word(base) {
                    powers += 1;
                    largest = largest.max(copies(exponent));
                }
            }
            true
        });
        if BEHIND.replace(powers > 0) && powers == 0 {
            sums("the pass behind a power of a word", value);
            CALL.with_borrow_mut(|lines| {
                if let Some(lines) = lines {
                    lines.push(format!("after\t{number}\t{}", value.to_canonical_string()));
                }
            });
        }
        if powers > 0 {
            CALL.with_borrow_mut(|lines| {
                if let Some(lines) = lines {
                    lines.push(format!(
                        "value\t{number}\t{powers}\t{largest}\t{}",
                        value.to_canonical_string()
                    ));
                }
            });
        }
    }
}

/// Runs `work` of `place`, which has passes: the value behind every one ([`pass`]) is read like the last one, as a later
/// pass can contract the name away that an earlier one wrote into both copies. `before` as in [`check_since`].
pub fn passes<T>(place: &'static str, before: usize, work: impl FnOnce() -> T) -> T {
    struct Outer(Option<(&'static str, usize)>);
    impl Drop for Outer {
        fn drop(&mut self) {
            PASSES.set(self.0);
        }
    }
    let _outer = Outer(PASSES.replace(Some((place, before))));
    work()
}

/// The value behind one pass.
pub(crate) fn pass(value: AtomView<'_>) {
    word_powers::pass(value);
    if let Some((place, before)) = PASSES.get() {
        check_since(place, value, before);
    }
}

/// A round of the scheduler ended with `status` and left `value`.
pub(crate) fn round(status: ReductionStatus, value: AtomView<'_>) {
    SEEN.with_borrow_mut(|seen| {
        let Some(Seen { rounds, .. }) = seen else {
            return;
        };
        let epsilons = epsilons(value).all;
        rounds.ended += 1;
        rounds.two_epsilons_left += u64::from(epsilons > 1);
        match status {
            ReductionStatus::Complete => {}
            ReductionStatus::Capped => rounds.capped += 1,
            ReductionStatus::Deferred => {
                rounds.deferred += 1;
                rounds.deferred_with_epsilon += u64::from(epsilons > 0);
                rounds.deferred_with_two_epsilons += u64::from(epsilons > 1);
            }
        }
    });
}

/// The largest number of Levi-Civita tensors in one product of a value, the copies of a power counted and the terms of
/// a sum apart: of all products; of those with a vector in an epsilon, `eps(q(mink(4)), ..)`; of those with a dressed
/// argument, a sum or a multiple of a vector. 0: no such product.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Epsilons {
    pub all: u64,
    pub with_vector: u64,
    pub dressed: u64,
}

impl Epsilons {
    fn times(self, other: Self) -> Self {
        let either = |a: u64, b: u64| match (a, b) {
            (0, 0) => 0,
            (a, 0) => a + other.all,
            (0, b) => self.all + b,
            (a, b) => (a + other.all).max(self.all + b),
        };
        Self {
            all: self.all + other.all,
            with_vector: either(self.with_vector, other.with_vector),
            dressed: either(self.dressed, other.dressed),
        }
    }

    fn or(self, other: Self) -> Self {
        Self {
            all: self.all.max(other.all),
            with_vector: self.with_vector.max(other.with_vector),
            dressed: self.dressed.max(other.dressed),
        }
    }
}

/// [`Epsilons`] of `value`.
pub fn epsilons(value: AtomView<'_>) -> Epsilons {
    match value {
        AtomView::Fun(f) => {
            let own = u64::from(f.get_symbol() == *EPSILON_SYMBOL);
            let own = Epsilons {
                all: own,
                with_vector: own * u64::from(f.iter().any(|part| !is_slot(part))),
                dressed: own * u64::from(f.iter().any(|part| !matches!(part, AtomView::Fun(_)))),
            };
            f.iter()
                .fold(own, |product, part| product.times(epsilons(part)))
        }
        AtomView::Mul(product) => product
            .iter()
            .fold(Epsilons::default(), |all, part| all.times(epsilons(part))),
        AtomView::Add(sum) => sum
            .iter()
            .fold(Epsilons::default(), |all, part| all.or(epsilons(part))),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let base = epsilons(base);
            let copies = i64::try_from(exponent).map_or(1, i64::unsigned_abs).max(1);
            let others = base.all.saturating_mul(copies - 1);
            let with = |one: u64| if one == 0 { 0 } else { one + others };
            Epsilons {
                all: base.all + others,
                with_vector: with(base.with_vector),
                dressed: with(base.dressed),
            }
            .times(epsilons(exponent))
        }
        _ => Epsilons::default(),
    }
}

/// The number of a Spenso name `d_N`.
pub fn spenso_dummy(label: AtomView<'_>) -> Option<usize> {
    match label {
        AtomView::Var(v) if v.get_symbol().has_tag(DUMMY_INDEX_TAG) => v
            .get_symbol()
            .get_stripped_name()
            .rsplit('_')
            .next()?
            .parse()
            .ok(),
        _ => None,
    }
}

/// `rep(dimension, label)`.
pub fn is_slot(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(f)
        if f.get_nargs() == 2 && f.get_symbol().has_tag(&SPENSO_TAG.representation))
}

/// An index: a slot's representation, dimension and label.
pub type Label<'a> = (Symbol, AtomView<'a>, AtomView<'a>);

fn label(slot: AtomView<'_>) -> Option<Label<'_>> {
    match slot {
        AtomView::Fun(f) if is_slot(slot) => Some((f.get_symbol(), f.get(0), f.get(1))),
        _ => None,
    }
}

/// How many copies a power stands for: of a negative power its inverses, of a power that is not a number two.
fn copies(exponent: AtomView<'_>) -> u64 {
    i64::try_from(exponent).map_or(2, i64::unsigned_abs)
}

/// Whether `view` holds a spinor slot: a Dirac matrix, chain or trace.
fn holds_word(view: AtomView<'_>) -> bool {
    static SPINOR: std::sync::LazyLock<Symbol> = std::sync::LazyLock::new(|| {
        let slot = crate::representations::Bispinor {}.to_symbolic([Atom::num(4)]);
        match slot.as_view() {
            AtomView::Fun(slot) => slot.get_symbol(),
            _ => unreachable!("a representation is a function"),
        }
    });
    view.contains_symbol(*SPINOR)
}

fn count_powers(value: AtomView<'_>, counts: &mut Place) {
    value.visitor(&mut |part| {
        if let AtomView::Pow(power) = part {
            let (base, exponent) = power.get_base_exp();
            counts.powers_of_words += u64::from(holds_word(base));
            if copies(exponent) > 1 {
                let mut labels = HashMap::new();
                let mut slots = false;
                base.visitor(&mut |part| {
                    if let Some(label) = label(part) {
                        slots = true;
                        *labels.entry(label).or_insert(0u64) += 1;
                        return false;
                    }
                    true
                });
                let word = matches!(base, AtomView::Fun(f)
                    if [SPENSO_TAG.trace, SPENSO_TAG.chain, SPENSO_TAG.bracket].contains(&f.get_symbol()));
                if slots {
                    if word || matches!(base, AtomView::Add(_)) || labels.values().any(|n| *n > 1) {
                        counts.powers_of_sums += 1;
                    } else {
                        counts.powers_of_tensors += 1;
                    }
                }
            }
        }
        true
    });
}

/// The first index that stands more than twice in one product of `value` as `reading` counts: its slot, how often, and
/// the term of `value`.
pub fn repeated(value: AtomView<'_>, reading: Reading<'_>) -> Option<(Atom, u64, Atom)> {
    let of_term = |term: AtomView<'_>| -> Option<(Atom, u64, Atom)> {
        let over = match reading {
            Reading::Given(given) => {
                let mut labels = HashMap::new();
                expanded_labels(
                    term,
                    1,
                    &|label| given(label.2).then_some(label),
                    &mut labels,
                );
                first_over(&labels)
            }
            Reading::Joined => {
                let mut labels = HashMap::new();
                expanded_labels(
                    term,
                    1,
                    &|(head, _, name)| Some((head, name, name)),
                    &mut labels,
                );
                first_over(&labels)
            }
            Reading::Any => {
                let mut over = None;
                product_labels(term, &mut over);
                over
            }
        };
        over.map(|((symbol, dimension, label), times)| {
            let slot = symbolica::atom::FunctionBuilder::new(symbol)
                .add_arg(dimension)
                .add_arg(label)
                .finish();
            (slot, times, term.to_owned())
        })
    };
    match value {
        AtomView::Add(sum) => sum.iter().find_map(of_term),
        _ => of_term(value),
    }
}

fn first_over<'a>(labels: &HashMap<Label<'a>, u64>) -> Option<(Label<'a>, u64)> {
    labels
        .iter()
        .filter(|(_, times)| **times > 2)
        .map(|(label, times)| (*label, *times))
        .min()
}

/// How often each index stands at most in one term of the expanded product that `view` is a factor of, itself `times`
/// there. `key` says under which label an index is counted, or that it is not.
fn expanded_labels<'a>(
    view: AtomView<'a>,
    times: u64,
    key: &dyn Fn(Label<'a>) -> Option<Label<'a>>,
    labels: &mut HashMap<Label<'a>, u64>,
) {
    if let Some(label) = label(view) {
        if let Some(label) = key(label).filter(|label| !is_component(label.2)) {
            *labels.entry(label).or_default() += times;
        }
        return;
    }
    match view {
        AtomView::Fun(f) => f
            .iter()
            .for_each(|part| expanded_labels(part, times, key, labels)),
        AtomView::Mul(product) => product
            .iter()
            .for_each(|part| expanded_labels(part, times, key, labels)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            expanded_labels(base, times.saturating_mul(copies(exponent)), key, labels);
        }
        AtomView::Add(sum) => {
            let mut most: HashMap<Label<'a>, u64> = HashMap::new();
            for term in sum.iter() {
                let mut own = HashMap::new();
                expanded_labels(term, times, key, &mut own);
                for (label, times) in own {
                    let known = most.entry(label).or_default();
                    *known = times.max(*known);
                }
            }
            for (label, times) in most {
                *labels.entry(label).or_default() += times;
            }
        }
        _ => {}
    }
}

/// How often each index stands in the product `view`: a sum has the indices that stand once in one of its terms, the
/// base of a power those that stand once in it, for every copy. The first one above two, here or in a product inside,
/// goes to `over`. A component marker is no index; a number is one.
pub fn product_labels<'a>(
    view: AtomView<'a>,
    over: &mut Option<(Label<'a>, u64)>,
) -> HashMap<Label<'a>, u64> {
    fn add<'a>(
        view: AtomView<'a>,
        labels: &mut HashMap<Label<'a>, u64>,
        over: &mut Option<(Label<'a>, u64)>,
    ) {
        if let Some(label) = label(view) {
            if !is_component(label.2) {
                *labels.entry(label).or_default() += 1;
            }
            return;
        }
        match view {
            AtomView::Fun(f) => f.iter().for_each(|part| add(part, labels, over)),
            AtomView::Mul(product) => product.iter().for_each(|part| add(part, labels, over)),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let copies = copies(exponent);
                for (label, times) in product_labels(base, over) {
                    if times % 2 == 1 {
                        *labels.entry(label).or_default() += copies;
                    }
                }
            }
            AtomView::Add(sum) => {
                let mut open = HashSet::new();
                for term in sum.iter() {
                    open.extend(
                        product_labels(term, over)
                            .into_iter()
                            .filter(|(_, times)| times % 2 == 1)
                            .map(|(label, _)| label),
                    );
                }
                for label in open {
                    *labels.entry(label).or_default() += 1;
                }
            }
            _ => {}
        }
    }
    let mut labels = HashMap::new();
    add(view, &mut labels, over);
    if over.is_none() {
        *over = first_over(&labels);
    }
    labels
}

/// A label that names one component (`cind`, `find`), not a sum.
pub fn is_component(label: AtomView<'_>) -> bool {
    use spenso::structure::abstract_index::AIND_SYMBOLS;
    let mut found = false;
    label.visitor(&mut |part| {
        found |= matches!(part, AtomView::Fun(f)
            if [AIND_SYMBOLS.cind, AIND_SYMBOLS.find].contains(&f.get_symbol()));
        !found
    });
    found
}

#[cfg(test)]
mod tests {
    use spenso::structure::{
        abstract_index::{AbstractIndex, dummy_counter},
        dimension::Dimension,
        representation::Minkowski,
        slot::{DummyAind, ParseableAind},
    };
    use symbolica::{function, symbol};

    use super::*;

    /// Symbolica writes `(T(x) U(x))^2` as `T(x)^2 U(x)^2`. A counter that reads one power at a time sees two harmless
    /// squares there; those that count the names of a whole product see the name four times. One line `WATCH` a text.
    #[test]
    fn every_counter_on_a_square_that_symbolica_takes_apart() {
        crate::test_support::test_initialize();
        let word = |v: &str| {
            format!(
                "trace(bis(4),cyclic(gamma(in,out,mink(4,1)),gamma(in,out,index_watch_tests::{v}(mink(4)))))"
            )
        };
        let pair = |dimension: &str| {
            format!(
                "index_watch_tests::T(mink({dimension},1))*index_watch_tests::U(mink({dimension},1))"
            )
        };
        // the text; the counts wanted: names of the whole product with sums closed and multiplied out, powers of a
        // tensor, of a sum or a word, powers with a name summed inside
        type Wanted = (Option<u64>, Option<u64>, u64, u64, usize);
        let texts: [(&str, String, Wanted); 6] = [
            (
                "(T(x) U(x))^2",
                format!("({})^2", pair("4")),
                (Some(4), Some(4), 2, 0, 0),
            ),
            (
                "(T(x) U(x))^2 in d",
                format!("({})^2", pair("d")),
                (Some(4), Some(4), 2, 0, 0),
            ),
            (
                "(T(x) U(x) + 1)^2",
                format!("({}+1)^2", pair("4")),
                (None, Some(4), 0, 1, 1),
            ),
            (
                "(tr(g_x p) tr(g_x q))^2",
                format!("({}*{})^2", word("p"), word("q")),
                (Some(4), Some(4), 0, 2, 0),
            ),
            (
                "tr(g_x p)^2",
                format!("({})^2", word("p")),
                (None, None, 0, 1, 0),
            ),
            (
                "tr(g_x p)^2 T(x) U(x)",
                format!("({})^2*{}", word("p"), pair("4")),
                (Some(4), Some(4), 0, 1, 0),
            ),
        ];
        for (name, text, wanted) in texts {
            let value = symbolica::try_parse!(&text, default_namespace = "spenso").unwrap();
            let times = |reading| repeated(value.as_view(), reading).map(|(_, times, _)| times);
            let (closed, open) = (times(Reading::Any), times(Reading::Given(&|_| true)));
            assert_eq!(times(Reading::Joined), open, "{name}");
            let outer = start();
            look("look", value.as_view());
            let place = stop(outer).places["look"].clone();
            let powers = word_powers::powers(value.as_view(), None);
            let inside = powers
                .iter()
                .filter(|(kind, ..)| !kind.ends_with(" 0 inside"))
                .count();
            // what the counter inside the rules is given: one power, without its neighbours
            let alone = powers
                .iter()
                .filter(|(.., power)| {
                    repeated(power.as_view(), Reading::Given(&|_| true)).is_some()
                })
                .count();
            println!(
                "WATCH | {name} | {} | whole product, sums closed: {closed:?} | multiplied out: {open:?} | powers of \
                 tensors {}, of sums and words {} | powers with a name inside {inside} | powers that alone hold a name \
                 more than twice {alone} | {}",
                value.to_plain_string(),
                place.powers_of_tensors,
                place.powers_of_sums,
                powers
                    .iter()
                    .map(|(kind, ..)| kind.as_str())
                    .collect::<Vec<_>>()
                    .join("; "),
            );
            let found = (
                closed,
                open,
                place.powers_of_tensors,
                place.powers_of_sums,
                inside,
            );
            assert_eq!(found, wanted, "{name}");
            assert_eq!(alone, inside, "{name}");
        }
    }

    /// A pass writes one new name into both copies of a square, the next one contracts it away: found
    /// behind the first pass, while the last value alone shows nothing. Outside [`passes`] no pass is read, and an outer
    /// place goes on behind an inner one.
    #[test]
    fn a_name_that_a_later_pass_contracts_away_is_found() {
        let before = dummy_counter();
        let d = AbstractIndex::new_dummy().to_atom();
        let slot = Minkowski {}.new_rep(4).to_symbolic([d]);
        let vector = |n: i64| function!(symbol!("index_watch_tests::p"), n, &slot);
        let square = (vector(1) * vector(2) + Atom::num(1)).pow(2);
        let last = Atom::num(24);
        let outer = start();
        passes("outer", before, || {
            passes("passes", before, || {
                pass(square.as_view());
                pass(last.as_view());
            });
            pass(last.as_view());
        });
        pass(square.as_view());
        check_since("last", last.as_view(), before);
        let seen = stop(outer);
        let counts = |place: &str| {
            let place = &seen.places[place];
            (place.asked, place.with_given, place.found)
        };
        assert_eq!(counts("passes"), (2, 1, 1));
        assert_eq!((counts("outer"), counts("last")), ((1, 0, 0), (1, 0, 0)));
        assert_eq!(seen.found.map(|found| found.place), Some("passes"));
    }

    /// An index that stands an even number of times in a closed sum, or in the base of a power, and in the factors beside
    /// it too: found if the place gave the name; if not, the level of the
    /// product does not show it, and it is counted. With a name of its own for the sum there is neither.
    #[test]
    fn an_index_of_even_number_in_a_sum_or_a_power_is_found_or_counted() {
        let v = |n: i64, x: i64| {
            function!(
                symbol!("index_watch_tests::p"),
                n,
                Minkowski {}.new_rep(4).to_symbolic([Atom::num(x)])
            )
        };
        let sum = |x: i64| v(1, x).pow(2) + v(2, x).pow(2);
        let beside = v(3, 1) * v(4, 1);
        let forms = [
            (sum(1) * &beside, false),
            ((v(1, 1) * v(2, 1) + Atom::num(1)).pow(2), false),
            // Symbolica distributes this power, so each name stands at the level of the product
            ((v(1, 1) * v(2, 1)).pow(2), true),
        ];
        let read = |value: &Atom, given: bool| {
            let outer = start();
            check("here", value.as_view(), &|_| given);
            let place = stop(outer).places["here"].clone();
            (place.found, place.only_multiplied_out)
        };
        for (value, shown) in &forms {
            assert_eq!(read(value, true), (1, 0), "{value}");
            let old = if *shown { (1, 0) } else { (0, 1) };
            assert_eq!(read(value, false), old, "{value}");
        }
        for given in [true, false] {
            assert_eq!(read(&(sum(2) * &beside), given), (0, 0));
        }
    }

    /// A name summed in four dimensions in one sum and in `d` in the other: no index stands more than twice, the name
    /// does. A pair that is split into its barred and its hatted part stands in two terms, and a name once in each of
    /// two dimensions is an ordinary contraction: neither is the case.
    #[test]
    fn a_name_in_two_dimensions_is_found() {
        let v = |n: i64, dimension: Dimension| {
            let slot = Minkowski {}.new_rep(dimension).to_symbolic([Atom::num(1)]);
            function!(symbol!("index_watch_tests::p"), n, slot)
        };
        let named = |name: Symbol| Dimension::from(name);
        let four = || Dimension::from(4);
        let d = || named(symbol!("index_watch_tests::d"));
        let hat = || named(symbol!("index_watch_tests::dh"));
        let one = Atom::num(1);
        let shared = (v(1, four()) * v(2, four()) + &one) * (v(3, d()) * v(4, d()) + Atom::num(2));
        let split = v(1, four()) * v(2, four()) + v(1, hat()) * v(2, hat());
        let read = |value: &Atom, reading: Reading<'_>| {
            repeated(value.as_view(), reading).map(|(_, times, _)| times)
        };
        for (value, joined) in [
            (shared.clone(), Some(4)),
            (v(1, four()) * v(2, four()) * v(3, d()) * v(4, d()), Some(4)),
            (split.clone(), None),
            (&split * v(3, Dimension::from(7)), Some(3)),
            (v(1, four()) * v(2, d()), None),
            ((&split + &one) * (&split + Atom::num(2)), Some(4)),
        ] {
            assert_eq!(read(&value, Reading::Joined), joined, "{value}");
        }
        assert_eq!(read(&shared, Reading::Given(&|_| true)), None);
    }

    /// A round that ends deferred with a pair of epsilons is counted; without a watch nothing is.
    #[test]
    fn the_rounds_of_the_scheduler_are_counted() {
        let slot = |n: i64| Minkowski {}.new_rep(4).to_symbolic([Atom::num(n)]);
        let vector = |n: i64| {
            let compact = Minkowski {}.new_rep(4).to_symbolic([]);
            function!(symbol!("index_watch_tests::p"), n, compact)
        };
        let epsilon = |last: Atom| function!(*EPSILON_SYMBOL, slot(1), slot(2), slot(3), last);
        let of = |value: &Atom| {
            let Epsilons {
                all,
                with_vector,
                dressed,
            } = epsilons(value.as_view());
            (all, with_vector, dressed)
        };
        let (bare, open) = (epsilon(vector(1)), epsilon(slot(4)));
        let sum = epsilon(vector(1) + vector(2));
        assert_eq!(of(&vector(1)), (0, 0, 0));
        assert_eq!(of(&(&open * &open)), (2, 0, 0));
        assert_eq!(of(&(&open * &bare + &sum)), (2, 2, 1));
        assert_eq!(of(&(&sum * &open * vector(2) + &bare)), (2, 2, 2));
        assert_eq!(of(&(Atom::num(1) + &sum).pow(3)), (3, 3, 3));
        // the value of a squared chiral trace
        let [a, b] = [
            symbol!("index_watch_tests::a"),
            symbol!("index_watch_tests::b"),
        ]
        .map(Atom::var);
        let chiral = |epsilon: &Atom| (&a + &b * epsilon).pow(2);
        assert_eq!(of(&chiral(&open)), (2, 0, 0));
        assert_eq!(of(&(vector(1) * chiral(&bare))), (2, 2, 0));
        assert_eq!(of(&(&open + &bare).pow(2)), (2, 2, 0));

        // the powers with a full slot, and which of its names join the copies
        let full = symbol!("index_watch_tests::d");
        let on = |head: &str, n: i64, dimension: Dimension| {
            let slot = Minkowski {}.new_rep(dimension).to_symbolic([Atom::num(n)]);
            function!(symbol!(head), slot)
        };
        let of_full = |head: &str, n: i64| on(head, n, full.into());
        let [p, q] = ["index_watch_tests::p1", "index_watch_tests::q1"];
        let inside = of_full(p, 1) * of_full(q, 1) + of_full(p, 2) * of_full(q, 2);
        let joined = of_full(p, 1) + of_full(q, 1);
        let word = {
            let matrix = |a: i64, b: i64, last: Atom| {
                let spinor = |n: i64| {
                    crate::representations::Bispinor {}
                        .new_rep(4)
                        .to_symbolic([Atom::num(n)])
                };
                function!(crate::dirac::AGS.gamma, spinor(a), spinor(b), last)
            };
            let slot = Minkowski {}.new_rep(full).to_symbolic([Atom::num(1)]);
            function!(
                SPENSO_TAG.trace,
                matrix(1, 2, slot),
                matrix(2, 1, vector(1))
            )
        };
        let read = |value: &Atom| {
            word_powers::powers(value.as_view(), Some(full))
                .into_iter()
                .map(|(kind, slot, _)| (kind, slot))
                .collect::<Vec<_>>()
        };
        let line = |text: &str, slot: bool| vec![(text.to_owned(), slot)];
        assert_eq!(
            read(&inside.pow(2)),
            line(
                "power of a sum, exponent 2: full slots 0 joined 2 inside, full letters on an index 0, hatted slots 0, slots of any dimension 0 joined 2 inside",
                true
            )
        );
        assert_eq!(
            read(&(vector(1) * joined.pow(3))),
            line(
                "power of a sum, exponent 3: full slots 1 joined 0 inside, full letters on an index 0, hatted slots 0, slots of any dimension 1 joined 0 inside",
                true
            )
        );
        assert_eq!(
            read(&word.pow(2)),
            line(
                "power of a word, exponent 2: full slots 1 joined 0 inside, full letters on an index 1, hatted slots 0, slots of any dimension 1 joined 0 inside",
                true
            )
        );
        assert_eq!(
            read(&(on(p, 1, Dimension::Concrete(4)) + on(q, 1, Dimension::Concrete(4))).pow(2)),
            line(
                "power of a sum, exponent 2: full slots 0 joined 0 inside, full letters on an index 0, hatted slots 0, slots of any dimension 1 joined 0 inside",
                false
            )
        );
        assert_eq!(read(&inside), Vec::new());

        // loops of separate matrices: the second is the first from its second letter on, with other spinor names
        let spinor = |n: i64| {
            crate::representations::Bispinor {}
                .new_rep(4)
                .to_symbolic([Atom::num(n)])
        };
        let matrix = |a: i64, b: i64, n: i64| {
            let last = Minkowski {}.new_rep(full).to_symbolic([Atom::num(n)]);
            function!(crate::dirac::AGS.gamma, spinor(a), spinor(b), last)
        };
        let first = matrix(1, 2, 21) * matrix(2, 1, 22);
        let kind = |value: &Atom| word_powers::word_kinds(value.as_view());
        let text = |loops: usize, pair: &str| {
            let text = format!(
                "collected words 0, below a power 0; closed loops of separate matrices {loops}, matrices in no closed \
                 loop no{pair}"
            );
            vec![(text, loops > 1)]
        };
        assert_eq!(kind(&first), text(1, ""));
        let same = &first * matrix(3, 4, 22) * matrix(4, 3, 21);
        assert_eq!(kind(&same), text(2, ", two equal loops"));
        let other = &first * matrix(3, 4, 22) * matrix(4, 3, 23);
        assert_eq!(
            kind(&other),
            text(2, ", two loops of one shape with 1 of 2 names the same")
        );
        let square = kind(&word.pow(2));
        assert!(
            square[0]
                .0
                .starts_with("collected words 2, below a power 2;"),
            "{square:?}"
        );

        let values = [vector(1), &open + &vector(1), open.pow(2)];
        round(ReductionStatus::Deferred, values[2].as_view());
        let outer = start();
        for value in &values {
            round(ReductionStatus::Complete, value.as_view());
            round(ReductionStatus::Deferred, value.as_view());
        }
        round(ReductionStatus::Capped, values[0].as_view());
        assert_eq!(
            stop(outer).rounds,
            Rounds {
                ended: 7,
                capped: 1,
                deferred: 3,
                deferred_with_epsilon: 2,
                deferred_with_two_epsilons: 1,
                two_epsilons_left: 2,
            }
        );
    }
}
