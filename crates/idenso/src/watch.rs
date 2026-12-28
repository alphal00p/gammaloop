//! Counters and stops of the algebra, in every build: how often each branch ran, and the end of the process by name
//! ([`stop`], return code 86) when an input leaves the domain on which a rewriting rule is an identity.
use std::{
    collections::{BTreeMap, HashSet},
    sync::{
        Mutex,
        atomic::{AtomicU64, Ordering},
    },
};

use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{BaseRepName, Minkowski},
};
use symbolica::atom::{Atom, AtomCore, AtomView};

static COUNTERS: Mutex<BTreeMap<String, &'static AtomicU64>> = Mutex::new(BTreeMap::new());

/// The counter of `name`, made at its first use.
pub fn counter(name: &str) -> &'static AtomicU64 {
    let mut counters = COUNTERS.lock().unwrap();
    if let Some(found) = counters.get(name) {
        return found;
    }
    let new: &'static AtomicU64 = Box::leak(Box::new(AtomicU64::new(0)));
    counters.insert(name.to_owned(), new);
    new
}

/// Every counter by name.
#[must_use]
pub fn counts() -> BTreeMap<String, u64> {
    COUNTERS
        .lock()
        .unwrap()
        .iter()
        .map(|(name, value)| (name.clone(), value.load(Ordering::Relaxed)))
        .collect()
}

/// Adds one to the counter of a fixed name (looked up once per place).
#[macro_export]
macro_rules! branch_ran {
    ($name:literal) => {{
        static COUNTER: std::sync::LazyLock<&'static std::sync::atomic::AtomicU64> =
            std::sync::LazyLock::new(|| $crate::watch::counter($name));
        COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }};
}

/// The places that decide a zero by the exact reduction, which knows a vector by its short name.
pub const DECIDES: [&str; 3] = [
    "exact zero, a group of terms of a key",
    "exact zero, the optional check of a node (GAMMALOOP_BMHV_CHECK_ALGEBRA)",
    "exact zero, the comparison of two records",
];

/// Counts one decision of the place `DECIDES[place]` by its outcome.
pub fn decided(place: usize, outcome: Result<bool, ()>) {
    let what = match outcome {
        Ok(true) => "zero",
        Ok(false) => "not zero",
        Err(()) => "refused",
    };
    counter(&format!("{}: {what}", DECIDES[place])).fetch_add(1, Ordering::Relaxed);
}

/// Makes the counters of [`DECIDES`] and of condition 1, so that one that never ran is written with its zero.
pub fn register() {
    for place in DECIDES {
        for what in ["zero", "not zero", "refused"] {
            counter(&format!("{place}: {what}"));
        }
    }
    counter(BARRED);
    for name in NO_VECTOR {
        counter(name);
    }
    for name in ENTRANCES {
        COUNTED.iter().for_each(|what| largest(&format!("entrance {name}: {what}"), 0));
        HELD.iter().chain(&PAIRED).for_each(|what| largest(&format!("largest: entrance {name}: {what}"), 0));
    }
    for what in RULES {
        for place in STAGES {
            counter(&format!("{what}, at: {place}"));
        }
    }
}

/// The largest `value` seen under `name`.
pub fn largest(name: &str, value: usize) {
    counter(name).fetch_max(value as u64, Ordering::Relaxed);
}

/// Ends the process with the name of the broken condition (return code 86): no caller can turn it into a value.
pub fn stop(name: &str, what: &str) -> ! {
    eprintln!("STOPPED BY NAME: {name}: {what}");
    std::process::exit(86)
}

/// Counts the check of the condition `name` and stops when it does not hold.
pub fn hold(name: &'static str, result: Result<(), String>) {
    counter(name).fetch_add(1, Ordering::Relaxed);
    if let Err(what) = result {
        stop(name, &what);
    }
}

/// What the traces without gamma5 bind that is no vector, and the pair values that hold a name (`evaluate_bound_terminal_trace`).
pub const NO_VECTOR: [&str; 5] = [
    "bound traces",
    "factors of a coefficient at a bound trace that are no vectors",
    "largest number of them at one trace",
    "pair values with a name",
    "pair values with a name for a letter that stands twice",
];

/// A trace that binds factors of its coefficient, `no_vectors` of them no vectors.
pub fn bound_trace(no_vectors: usize) {
    counter(NO_VECTOR[0]).fetch_add(1, Ordering::Relaxed);
    counter(NO_VECTOR[1]).fetch_add(no_vectors as u64, Ordering::Relaxed);
    largest(NO_VECTOR[2], no_vectors);
}

/// The value of a pair of letters: whether an index is summed in it, and whether one of the letters stands twice in the
/// trace. Only then can the value come twice into one product.
pub fn pair_value(named: bool, twice: bool) {
    counter(NO_VECTOR[3]).fetch_add(u64::from(named), Ordering::Relaxed);
    counter(NO_VECTOR[4]).fetch_add(u64::from(named && twice), Ordering::Relaxed);
}

/// The collector writes a power as copies of its base, and each copy takes a function in it as it stands: an index summed
/// inside that function has one label in every copy.
pub const POWER_OF_A_LEAF: &str =
    "collector, a power whose base holds a function with an index summed inside";

pub const BARRED: &str = "condition 1, only barred arguments in an identity of four dimensions";

/// Condition 1: every argument is a Minkowski slot or a compact vector of dimension four (`mink(4, ..)`).
///
/// # Errors
///
/// The first argument without a Minkowski representation or with one of another dimension.
pub fn barred<'a>(arguments: impl IntoIterator<Item = AtomView<'a>>) -> Result<(), String> {
    let minkowski = Minkowski::selfless_symbol();
    let four = Atom::num(4);
    for argument in arguments {
        let (mut seen, mut foreign) = (0, false);
        argument.visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == minkowski
            {
                seen += 1;
                foreign |= f.get_nargs() == 0 || f.get(0) != four.as_view();
                return false;
            }
            true
        });
        if seen == 0 || foreign {
            return Err(argument.to_canonical_string());
        }
    }
    Ok(())
}

/// Condition 1 at the product of two antisymmetric tensors with `slots` Minkowski slots each: [`barred`] for the
/// Levi-Civita tensor of four dimensions, the one of the scheme. A tensor with another number of slots, or of another
/// representation (colour), obeys no identity of four dimensions and is no matter of this condition.
///
/// # Errors
///
/// As for [`barred`].
pub fn of_an_epsilon<'a>(
    slots: usize,
    arguments: impl IntoIterator<Item = AtomView<'a>>,
) -> Result<(), String> {
    if slots == 4 { barred(arguments) } else { Ok(()) }
}

/// The counts of [`held`], in the order of its numbers.
pub const HELD: [&str; 15] = [
    "epsilons",
    "external vectors in epsilons",
    "edge momenta in epsilons",
    "loop vectors in epsilons",
    "other vectors in epsilons",
    "multiples or sums in epsilons",
    "epsilons with a multiple or a sum in every place",
    "external vectors on an index of an epsilon",
    "edge momenta on an index of an epsilon",
    "loop vectors on an index of an epsilon",
    "other vectors on an index of an epsilon",
    "external vectors",
    "edge momenta",
    "loop vectors",
    "other vectors",
];

/// The kind of a vector by its name: external `P`, `p`; the momentum of an edge `Q`; loop `K`, `k`; another one.
fn kind(head: symbolica::atom::Symbol) -> usize {
    match head.get_stripped_name() {
        "P" | "p" => 0,
        "Q" => 1,
        "K" | "k" => 2,
        _ => 3,
    }
}

fn is_slot(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(f) if f.get_symbol() == Minkowski::selfless_symbol() && f.get_nargs() == 2)
}

fn is_epsilon(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(f) if f.get_symbol() == *crate::epsilon::EPSILON_SYMBOL)
}

/// An embedding or a metric: it hands an index on.
fn hands_on(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(f) if f.get_nargs() == 2
        && [crate::dirac::BMHV.bar, crate::dirac::BMHV.hat, ETS.metric].contains(&f.get_symbol()))
}

/// The indices of the epsilons of `term`, with those that embeddings and metrics join to them.
fn indices_of_epsilons(term: AtomView<'_>) -> Vec<Atom> {
    let (mut found, mut links): (Vec<Atom>, Vec<[Atom; 2]>) = (Vec::new(), Vec::new());
    term.visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            if is_epsilon(part) {
                found.extend(f.iter().filter(|a| is_slot(*a)).map(|a| a.to_owned()));
            } else if hands_on(part) && is_slot(f.get(0)) && is_slot(f.get(1)) {
                links.push([f.get(0).to_owned(), f.get(1).to_owned()]);
            }
        }
        true
    });
    loop {
        let before = found.len();
        for [a, b] in &links {
            match (found.contains(a), found.contains(b)) {
                (true, false) => found.push(b.clone()),
                (false, true) => found.push(a.clone()),
                _ => {}
            }
        }
        if found.len() == before {
            return found;
        }
    }
}

/// The numbers of [`HELD`] of one summand: added over factors, times a positive power, the largest over the terms of a
/// sum inside it (each number by itself), so never too small.
fn numbers(view: AtomView<'_>, joined: &[Atom], on: bool) -> [u64; HELD.len()] {
    let mut out = [0; HELD.len()];
    let mut add = |more: [u64; HELD.len()], times: u64| {
        for (a, b) in out.iter_mut().zip(more) {
            *a += times * b;
        }
    };
    match view {
        AtomView::Num(_) | AtomView::Var(_) => {}
        AtomView::Mul(product) => product.iter().for_each(|f| add(numbers(f, joined, on), 1)),
        AtomView::Add(sum) => {
            for term in sum.iter() {
                for (a, b) in out.iter_mut().zip(numbers(term, joined, on)) {
                    *a = (*a).max(b);
                }
            }
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let times = match i64::try_from(exponent) {
                Ok(n) => n.unsigned_abs(),
                Err(_) => 1,
            };
            add(numbers(base, joined, on), times);
        }
        AtomView::Fun(f) => {
            if is_epsilon(view) {
                let mut own = [0; HELD.len()];
                own[0] = 1;
                let dressed = f.iter().filter(|a| !matches!(a, AtomView::Fun(_))).count();
                own[5] = dressed as u64;
                own[6] = u64::from(dressed == f.get_nargs());
                for argument in f.iter().filter(|a| !is_slot(*a)) {
                    let mut inside = numbers(argument, &[], false);
                    if inside[11..].iter().sum::<u64>() == 0 {
                        inside[14] = 1;
                    }
                    for k in 0..4 {
                        own[1 + k] += inside[11 + k];
                        own[11 + k] += inside[11 + k];
                    }
                }
                add(own, 1);
            } else if f.get_symbol().has_tag(&SPENSO_TAG.rank1) || kind(f.get_symbol()) < 3 && f.get_nargs() > 0 {
                let k = kind(f.get_symbol());
                let mut own = [0; HELD.len()];
                own[11 + k] = 1;
                if on || f.iter().any(|a| joined.iter().any(|slot| slot.as_view() == a)) {
                    own[7 + k] = 1;
                }
                add(own, 1);
            } else {
                let here = on || hands_on(view) && f.iter().any(|a| joined.iter().any(|slot| slot.as_view() == a));
                f.iter().for_each(|a| add(numbers(a, joined, here), 1));
            }
        }
    }
    out
}

/// The numbers of [`HELD`] of the term of `value` that holds most of each.
#[must_use]
pub fn held(value: AtomView<'_>) -> [u64; HELD.len()] {
    let one = |term: AtomView<'_>| numbers(term, &indices_of_epsilons(term), false);
    match value {
        AtomView::Add(sum) => sum.iter().map(one).fold([0; HELD.len()], |a, b| std::array::from_fn(|i| a[i].max(b[i]))),
        term => one(term),
    }
}

/// The pairs of epsilons that can meet in one term of the expansion of a value: whether there is one, whether there is
/// one without an index in common, and the most multiples or sums in the eight places of a pair of either kind.
#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct Pairs {
    pub met: bool,
    pub apart: bool,
    pub dressed: usize,
    pub dressed_apart: usize,
}

impl Pairs {
    fn or(self, more: Self) -> Self {
        Self {
            met: self.met || more.met,
            apart: self.apart || more.apart,
            dressed: self.dressed.max(more.dressed),
            dressed_apart: self.dressed_apart.max(more.dressed_apart),
        }
    }

    fn of(left: AtomView<'_>, right: AtomView<'_>) -> Self {
        let (AtomView::Fun(a), AtomView::Fun(b)) = (left, right) else {
            return Self::default();
        };
        let dressed = a.iter().chain(b.iter()).filter(|x| !matches!(x, AtomView::Fun(_))).count();
        let common = a.iter().any(|x| is_slot(x) && b.iter().any(|y| x == y));
        Self { met: true, apart: !common, dressed, dressed_apart: if common { 0 } else { dressed } }
    }
}

/// The different epsilons in `view` and what their pairs hold. Factors meet, the terms of one sum do not.
#[must_use]
pub fn pairs<'a>(view: AtomView<'a>) -> (HashSet<AtomView<'a>>, Pairs) {
    fn meet<'a>(parts: impl Iterator<Item = AtomView<'a>>) -> (HashSet<AtomView<'a>>, Pairs) {
        let (mut all, mut out): (HashSet<AtomView<'a>>, Pairs) = Default::default();
        for part in parts {
            let (more, inside) = pairs(part);
            out = out.or(inside);
            for a in &all {
                for b in &more {
                    out = out.or(Pairs::of(*a, *b));
                }
            }
            all.extend(more);
        }
        (all, out)
    }
    match view {
        AtomView::Num(_) | AtomView::Var(_) => Default::default(),
        AtomView::Mul(product) => meet(product.iter()),
        AtomView::Add(sum) => {
            let (mut all, mut out): (HashSet<AtomView<'a>>, Pairs) = Default::default();
            for term in sum.iter() {
                let (more, inside) = pairs(term);
                out = out.or(inside);
                all.extend(more);
            }
            (all, out)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let (all, mut out) = pairs(base);
            if !matches!(i64::try_from(exponent), Ok(1 | -1)) {
                for a in &all {
                    for b in &all {
                        out = out.or(Pairs::of(*a, *b));
                    }
                }
            }
            (all, out)
        }
        AtomView::Fun(_) if is_epsilon(view) => (HashSet::from([view]), Pairs::default()),
        AtomView::Fun(f) => meet(f.iter()),
    }
}

/// What is counted at an entrance besides the largest numbers of [`HELD`] and [`PAIRED`]; a term is a summand of the value as it is
/// written there.
pub const COUNTED: [&str; 6] = [
    "values",
    "values with an epsilon",
    "values with two epsilons in a term",
    "terms",
    "terms with two epsilons",
    "terms with two epsilons without an index in common",
];

/// The largest numbers of multiples or sums in two epsilons that can meet in one term.
pub const PAIRED: [&str; 2] = [
    "multiples or sums in two epsilons of a term",
    "multiples or sums in two epsilons of a term without an index in common",
];

/// Counts a value at the entrance `name` and keeps the largest numbers of [`HELD`] and [`PAIRED`] seen there in one term.
pub fn entrance(name: &str, value: AtomView<'_>) {
    let numbers = held(value);
    let (mut terms, mut met, mut apart, mut most) = (0, 0, 0, Pairs::default());
    let mut one = |term: AtomView<'_>| {
        let found = pairs(term).1;
        terms += 1;
        met += u64::from(found.met);
        apart += u64::from(found.apart);
        most = most.or(found);
    };
    match value {
        AtomView::Add(sum) => sum.iter().for_each(&mut one),
        term => one(term),
    }
    let counted = [1, u64::from(numbers[0] > 0), u64::from(numbers[0] > 1), terms, met, apart];
    for (what, number) in COUNTED.iter().zip(counted) {
        counter(&format!("entrance {name}: {what}")).fetch_add(number, Ordering::Relaxed);
    }
    for (what, number) in HELD.iter().zip(numbers) {
        largest(&format!("largest: entrance {name}: {what}"), number as usize);
    }
    for (what, number) in PAIRED.iter().zip([most.dressed, most.dressed_apart]) {
        largest(&format!("largest: entrance {name}: {what}"), number);
    }
}

/// Counts two epsilons at the place where they are multiplied.
pub fn multiplied(two: AtomView<'_>) {
    entrance("two epsilons multiplied", two);
    at_stage("two epsilons multiplied");
    if pairs(two).1.apart {
        at_stage("two epsilons without an index in common multiplied");
    }
}

thread_local! {
    static STAGE: std::cell::Cell<&'static str> = const { std::cell::Cell::new(STAGES[0]) };
}

/// Where the algebra runs, for the counts of the epsilon rules.
pub const STAGES: [&str; 10] = [
    "a place without a name",
    "local algebra, before the integration",
    "pre-integration algebra",
    "closed traces before the integration",
    "open_slot_algebra",
    "reduce_prefactor",
    "reduce_prefactor_unregulated",
    "after the integration",
    "canonical form of a key",
    "an index settled before the cut",
];

/// Names the place of the algebra until the value is dropped.
pub struct Stage(&'static str);

#[must_use]
pub fn stage(place: usize) -> Stage {
    Stage(STAGE.replace(STAGES[place]))
}

impl Drop for Stage {
    fn drop(&mut self) {
        STAGE.set(self.0);
    }
}

/// Counts `what` at the present place.
pub fn at_stage(what: &str) {
    counter(&format!("{what}, at: {}", STAGE.get())).fetch_add(1, Ordering::Relaxed);
}

/// What the epsilon rules did, counted by place.
pub const RULES: [&str; 7] = [
    "the epsilon rules ran",
    "two epsilons multiplied",
    "two epsilons without an index in common multiplied",
    "a factor or a sum taken out of an epsilon with 1 of them",
    "a factor or a sum taken out of an epsilon with 2 of them",
    "a factor or a sum taken out of an epsilon with 3 of them",
    "a factor or a sum taken out of an epsilon with 4 of them",
];

/// The names of the entrances, so that one that never ran is written with its zero.
pub const ENTRANCES: [&str; 12] = [
    "open_slot_algebra",
    "reduce_prefactor",
    "reduce_prefactor from the common call",
    "reduce_prefactor from difference_is_zero",
    "reduce_prefactor_unregulated",
    "after the integration",
    "a closed trace before the integration",
    "a product with closed traces before the integration",
    "canonical form of a key",
    "pre-integration algebra",
    "an index settled before the cut",
    "two epsilons multiplied",
];

#[cfg(test)]
mod tests {
    use super::*;
    use spenso::structure::representation::LibraryRep;
    use symbolica::{function, symbol};

    #[test]
    fn a_slot_of_another_dimension_is_named() {
        crate::test_support::test_initialize();
        let mink = Minkowski::selfless_symbol();
        let _ = LibraryRep::from(Minkowski {});
        let p = symbol!("watch_p");
        let slot = |d: Atom, x: &str| function!(mink, d, Atom::var(symbol!(x)));
        let good = [slot(Atom::num(4), "watch_a"), function!(p, 1, function!(mink, 4))];
        assert_eq!(barred(good.iter().map(Atom::as_view)), Ok(()));
        for bad in [
            slot(Atom::var(symbol!("watch_dh")), "watch_a"),
            slot(Atom::num(6), "watch_a"),
            function!(p, 1, function!(mink, Atom::var(symbol!("watch_d")))),
            function!(p, 1),
            function!(p, 1, function!(mink, 4)) + function!(p, 2, function!(mink, Atom::var(symbol!("watch_dh")))),
        ] {
            assert!(barred([good[0].as_view(), bad.as_view()]).is_err(), "{bad}");
        }
        // two slots: no identity of four dimensions; four slots, one of them full: refused
        let of = |d: Atom, slots: usize| {
            let slots: Vec<Atom> = (0..slots).map(|n| slot(d.clone(), &format!("watch_{n}"))).collect();
            of_an_epsilon(slots.len(), slots.iter().map(Atom::as_view))
        };
        assert_eq!(of(Atom::num(2), 2), Ok(()));
        assert_eq!(of(Atom::num(4), 2), Ok(()));
        assert_eq!(of(Atom::num(4), 4), Ok(()));
        assert!(of(Atom::var(symbol!("watch_d")), 4).is_err());
    }

    #[test]
    fn a_term_is_counted_by_what_its_epsilons_hold() {
        crate::test_support::test_initialize();
        let mink = Minkowski::selfless_symbol();
        let _ = LibraryRep::from(Minkowski {});
        let (p, k, q) = (symbol!("watch::P"), symbol!("watch::K"), symbol!("watch::Q"));
        let w = SPENSO_TAG.rank_one_tensor_symbol("watch::w");
        let at = |x: &str| function!(mink, 4, Atom::var(symbol!(x)));
        let full = |x: &str| function!(mink, Atom::var(symbol!("watch_d")), Atom::var(symbol!(x)));
        let v = |h, n: i64| function!(h, n, function!(mink, 4));
        let eps = |a: &Atom, b: &Atom, c: &Atom, d: &Atom| crate::epsilon::epsilon4(a, b, c, d);
        // eps(P1, 2 P2, K1 - K2, a) eps(b, c, d, w) P(3, b) PiBar(P(4), c) Q(1, x) g(x, d) K(5, y)
        let first = eps(&v(p, 1), &(v(p, 2) * 2), &(v(k, 1) - v(k, 2)), &at("watch_a"));
        let second = eps(&at("watch_b"), &at("watch_c"), &at("watch_e"), &function!(w, function!(mink, 4)));
        let term = &first * &second
            * function!(p, 3, at("watch_b"))
            * function!(crate::dirac::BMHV.bar, v(p, 4), at("watch_c"))
            * function!(q, 1, at("watch_x"))
            * function!(ETS.metric, at("watch_x"), at("watch_e"))
            * function!(k, 5, full("watch_y"));
        let of = |value: &Atom| held(value.as_view());
        assert_eq!(of(&term), [2, 2, 0, 1, 1, 2, 0, 2, 1, 0, 0, 4, 1, 2, 1], "{term}");
        // a power counts as often, a sum by its largest term, all four places dressed
        let four = eps(&(v(p, 1) * 2), &(v(p, 2) * 2), &(v(p, 3) * 2), &(v(p, 4) * 2));
        assert_eq!(of(&four.pow(Atom::num(2)))[..7], [2, 8, 0, 0, 0, 8, 2]);
        assert_eq!(of(&(&four + &term))[..7], [2, 4, 0, 1, 1, 4, 1]);
        // two epsilons meet in a product, not in a sum; an index in common tells the two kinds apart
        let of = |value: &Atom| {
            let p = pairs(value.as_view()).1;
            (p.met, p.apart, p.dressed, p.dressed_apart)
        };
        let shared = eps(&at("watch_a"), &(v(p, 5) * 3), &v(p, 6), &at("watch_f"));
        assert_eq!(of(&first), (false, false, 0, 0));
        assert_eq!(of(&(&first + &second)), (false, false, 0, 0));
        assert_eq!(of(&term), (true, true, 2, 2));
        assert_eq!(of(&(&first * &shared)), (true, false, 3, 0));
        assert_eq!(of(&(&first * (&shared + &four))), (true, true, 6, 6));
        assert_eq!(of(&(&first * &shared * &second)), (true, true, 3, 2));
        assert_eq!(of(&four.pow(Atom::num(2))), (true, true, 8, 8));
        assert_eq!(of(&first.pow(Atom::num(2))), (true, false, 4, 0));
        assert_eq!(of(&(&first + &four).pow(Atom::num(2))), (true, true, 8, 8));
        entrance("watch test", (&four + &term).as_view());
        let counts = counts();
        assert_eq!(counts["entrance watch test: values with two epsilons in a term"], 1);
        assert_eq!(counts["largest: entrance watch test: external vectors in epsilons"], 4);
        assert_eq!(counts["entrance watch test: terms"], 2);
        assert_eq!(counts["entrance watch test: terms with two epsilons without an index in common"], 1);
        assert_eq!(counts["largest: entrance watch test: multiples or sums in two epsilons of a term"], 2);
    }

    #[test]
    fn a_branch_is_counted_each_time() {
        for _ in 0..3 {
            branch_ran!("watch test branch");
        }
        largest("watch test size", 7);
        largest("watch test size", 5);
        let counts = counts();
        assert_eq!((counts["watch test branch"], counts["watch test size"]), (3, 7));
    }
}
