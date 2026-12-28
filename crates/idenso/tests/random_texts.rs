//! Small random texts through idenso's contraction and algebra, compared in components. A generator makes them from a fixed seed,
//! so a text here is not one that somebody thought of while reading the contraction.
//!
//! TWO FAMILIES.
//! - `clean`: no name is used twice. In every product, at any depth, a name that one factor sums by itself stands in no other
//!   factor, and no power but 1 and -1 stands over a sum that sums a name by itself. (Terms of one sum may share names.)
//! - `reused`: the same generator, but each term takes its names from a small store, so that at least one name breaks that rule.
//!   The text still has one meaning: a sum, a power and a term sum the names that stand twice in them by themselves.
//! - `hand`: nine texts written by hand, all clean ([`by_hand`]), for a form that the generator seldom makes.
//!
//! A text of each family is of one of two SORTS: with a bracket below a negative power that sums a name by itself (`inverse`),
//! or without. If the terms of such a bracket become one product that still sums a name, the contraction writes the power on
//! each factor, `(p(x) q(x))^-1` as `p(x)^-1 q(x)^-1`, and the sum is lost. With `expand` off, a vector outside such a bracket
//! can also be put on a slot inside it, if the two share a name. These are open faults. The test holds what a caller has to
//! know of them: the value never comes out as another one, and [`idenso::copies::in_a_denominator`] sees what is left of the
//! sum.
//!
//! A TEXT: one to three terms, often with one more simple term, no name open or up to three; at least one bracket and four
//! vectors; metrics, a tensor T of two slots without symmetry, scalar products without names, scalars, brackets in brackets, two
//! brackets without open names in one product, terms that differ in their names alone, powers of brackets; names in 4, d and dh,
//! where d = 4 + dh, one space for each name. For odd numbers names and vectors are written as in graphs, `hedge(n,1)`,
//! `Q(i, slot)` and `K(i, slot)`; for even numbers a name is a symbol and each vector has a head of its own.
//!
//! THE VALUE of a text is found twice without idenso: from the generator's own tree by loops over all components
//! ([`Numbers::sum`]), and by the judge, which reads the text as Symbolica stores it ([`Judge::read`]). Both must agree on
//! every text. What idenso returns is read by the same judge and compared with the value from the tree. Components: 4 has the
//! metric + - - -, dh has three components with the metric - - -, so d is 7 and dh is 3 (with two of them dh^2 and 2 dh would
//! be one number). All components and scalars are random numbers in two prime fields; equal means equal in both, and if they
//! disagree the test ends.
//!
//! A VERDICT is `right`; `wrong` (another value, or other open names); `broken` (what came back has no meaning: a name stands
//! more than twice in a product, two terms have different open names, a power other than 2 stands over something with an open
//! name, or an inverse is one of zero); `unread` (the judge does not know the form); `refused` (an error); or `panic`. A part
//! of a family passes if
//! - no text without an `inverse` is wrong, broken or unread,
//! - no text with one is wrong or unread, and a broken value of it has an index in a denominator,
//! - nothing panics,
//! - every refusal is one of [`REFUSALS`], and no way refuses more texts than [`REFUSED`] and [`BROKEN_OR_REFUSED`] say.
//!
//! A control for each single repair: these texts, those by hand and those of the judge too, can pass without it. Each repair
//! has rows of its own, in bmhv_refusals.rs beside this file or in the test modules under src/.
//!
//! One of the fourteen ways, [`UNTESTED`], refuses a quarter of the texts and does not count as tested. What it does return has to
//! be right as well.
//!
//! The parts with 500 texts each are ignored, since they take 10 to 45 seconds each in the profile dev-optim. All of them:
//! `cargo nextest run --cargo-profile dev-optim -p idenso --test random_texts -P test_gammaloop --run-ignored all`. Run them
//! with nextest: with one process for each test all symbols are registered in the same order, on which the course of a
//! contraction hangs.

use std::{
    cell::{Cell, RefCell},
    collections::{BTreeMap, BTreeSet},
    fmt::Display,
    panic::{AssertUnwindSafe, catch_unwind},
};

use idenso::{
    CookMode, CookSettings,
    copies::in_a_denominator,
    dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
    representations,
    tensor::{AlgebraContraction, AlgebraSettings, ContractSettings, SymbolicTensor},
};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::{
        IndexedStructure,
        representation::{BaseRepName, Minkowski, RepName},
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::rational::Rational,
    function,
    id::Replacement,
    symbol,
};

type Tensor = SymbolicTensor<IndexedStructure>;
type Step<T> = Result<T, String>;

const SEED: u64 = 20_261_227;
/// Texts in each test.
const PART: u64 = 500;

const VECTORS: usize = 12;
const NAMES: usize = 40;
const SCALARS: usize = 5;
/// The components of d: four, and three of dh.
const SIZE: usize = 7;

// ------------------------------------------------------------------------------------------------ the symbols

struct Heads {
    vectors: [Symbol; VECTORS],
    /// Q and K. The vector 2i is `Q(i, slot)` and 2i + 1 is `K(i, slot)`.
    momenta: [Symbol; 2],
    names: [Symbol; NAMES],
    scalars: [Symbol; SCALARS],
    tensor: Symbol,
    hedge: Symbol,
    full: Symbol,
    hat: Symbol,
}

fn heads() -> Heads {
    representations::initialize();
    let heads = Heads {
        scalars: std::array::from_fn(|i| symbol!(format!("random_texts::a{i}"))),
        vectors: std::array::from_fn(|i| {
            SPENSO_TAG.rank_one_tensor_symbol(&format!("random_texts::p{i}"))
        }),
        momenta: ["random_texts::Q", "random_texts::K"]
            .map(|name| SPENSO_TAG.rank_one_tensor_symbol(name)),
        names: std::array::from_fn(|i| symbol!(format!("random_texts::x{i}"))),
        tensor: SPENSO_TAG.tensor_symbol("random_texts::T"),
        hedge: symbol!("random_texts::hedge"),
        full: symbol!("random_texts::d"),
        hat: symbol!("random_texts::dh"),
    };
    // idenso reads each name as a symbol of its own: all get it here, so that their order does not hang on the texts
    for graph in [true, false] {
        let writer = Writer {
            heads: &heads,
            graph,
        };
        for name in 0..NAMES {
            for space in [Four, Full, Hat] {
                let _ = cooking()
                    .try_cook(writer.slot((name, space)).as_view())
                    .unwrap();
            }
        }
    }
    listen();
    heads
}

// ------------------------------------------------------------------------------------------------ the texts as trees

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Space {
    Four,
    Full,
    Hat,
}
use Space::{Four, Full, Hat};

impl Space {
    /// The components of the space among all.
    fn range(self) -> std::ops::Range<usize> {
        match self {
            Four => 0..4,
            Full => 0..SIZE,
            Hat => 4..SIZE,
        }
    }
}

/// A name: its number, and its space, which hangs on the number alone in each text.
type Name = (usize, Space);

#[derive(Clone, Debug)]
enum Factor {
    Vector(usize, Name),
    Metric(Name, Name),
    Tensor(Name, Name),
    Dot(usize, usize, Space),
    Scalar(usize, i64),
    Sum(Sum, i64),
}

#[derive(Clone, Debug)]
struct Term {
    /// Above and below the line.
    number: (i64, i64),
    factors: Vec<Factor>,
}

/// All terms have the same open names, `open`.
#[derive(Clone, Debug)]
struct Sum {
    open: Vec<Name>,
    terms: Vec<Term>,
}

impl Factor {
    /// The ends that the factor shows to its product.
    fn ends(&self) -> Vec<Name> {
        match self {
            Factor::Vector(_, x) => vec![*x],
            Factor::Metric(x, y) | Factor::Tensor(x, y) => vec![*x, *y],
            Factor::Sum(sum, 1) => sum.open.clone(),
            Factor::Sum(sum, 2) => [&sum.open[..], &sum.open[..]].concat(),
            _ => Vec::new(),
        }
    }

    /// A metric with one name twice: it is stored as the number of its space, and its name is gone.
    fn is_number(&self) -> bool {
        matches!(self, Factor::Metric(x, y) if x == y)
    }

    /// The names that the factor sums by itself, at any depth.
    fn summed(&self) -> BTreeSet<Name> {
        let Factor::Sum(sum, power) = self else {
            return match self {
                Factor::Tensor(x, y) if x == y => BTreeSet::from([*x]),
                _ => BTreeSet::new(),
            };
        };
        let mut all: BTreeSet<Name> = sum.terms.iter().flat_map(Term::summed).collect();
        if *power == 2 {
            all.extend(&sum.open);
        }
        all
    }
}

impl Term {
    /// The names that stand twice at the level of this product.
    fn pairs(&self) -> Vec<Name> {
        let mut ends = BTreeMap::new();
        for end in self.factors.iter().flat_map(Factor::ends) {
            *ends.entry(end).or_insert(0) += 1;
        }
        assert!(
            ends.values().all(|count| *count <= 2),
            "a name with three ends: {self:?}"
        );
        ends.into_iter()
            .filter(|(_, count)| *count == 2)
            .map(|(name, _)| name)
            .collect()
    }

    fn summed(&self) -> BTreeSet<Name> {
        let mut pairs = self.pairs();
        pairs.retain(|name| {
            !self
                .factors
                .iter()
                .any(|f| f.is_number() && f.ends().contains(name))
        });
        self.factors
            .iter()
            .flat_map(Factor::summed)
            .chain(pairs)
            .collect()
    }

    /// All names in it, at any depth.
    fn names(&self) -> BTreeSet<Name> {
        let mut all: BTreeSet<Name> = self.factors.iter().flat_map(Factor::ends).collect();
        for factor in &self.factors {
            if let Factor::Sum(sum, _) = factor {
                all.extend(
                    sum.open
                        .iter()
                        .copied()
                        .chain(sum.terms.iter().flat_map(Term::names)),
                );
            }
        }
        all
    }

    fn renamed(&self, new: &dyn Fn(Name) -> Name) -> Term {
        let factor = |factor: &Factor| match factor {
            Factor::Vector(p, x) => Factor::Vector(*p, new(*x)),
            Factor::Metric(x, y) => Factor::Metric(new(*x), new(*y)),
            Factor::Tensor(x, y) => Factor::Tensor(new(*x), new(*y)),
            Factor::Sum(sum, power) => {
                let open = sum.open.iter().map(|x| new(*x)).collect();
                let terms = sum.terms.iter().map(|term| term.renamed(new)).collect();
                Factor::Sum(Sum { open, terms }, *power)
            }
            other => other.clone(),
        };
        Term {
            number: self.number,
            factors: self.factors.iter().map(factor).collect(),
        }
    }
}

/// The rule of the family `clean`, asked at every product of the text as it is stored.
fn is_clean(sum: &Sum) -> bool {
    sum.terms.iter().all(|term| {
        let own: Vec<BTreeSet<Name>> = term.factors.iter().map(Factor::summed).collect();
        let shown = |factor: &Factor| {
            if factor.is_number() {
                Vec::new()
            } else {
                factor.ends()
            }
        };
        let shown: Vec<Vec<Name>> = term.factors.iter().map(shown).collect();
        term.factors.iter().enumerate().all(|(i, factor)| {
            let apart = own[i].iter().all(|name| {
                (0..own.len()).all(|j| j == i || !own[j].contains(name) && !shown[j].contains(name))
            });
            let inside = match factor {
                Factor::Sum(sum, power) => {
                    let sums: BTreeSet<Name> = sum.terms.iter().flat_map(Term::summed).collect();
                    // a name that is open in the sum and summed in one of its terms as well
                    is_clean(sum)
                        && sum.open.iter().all(|name| !sums.contains(name))
                        && (matches!(power, 1 | -1) || sums.is_empty())
                }
                _ => true,
            };
            apart && inside
        })
    })
}

/// How many terms the text has when it is multiplied out.
fn terms(sum: &Sum) -> u64 {
    let term = |term: &Term| {
        term.factors.iter().fold(1u64, |all, factor| match factor {
            Factor::Sum(sum, power) if *power > 0 => {
                all.saturating_mul(terms(sum).saturating_pow(*power as u32))
            }
            _ => all,
        })
    };
    sum.terms.iter().map(term).fold(0, u64::saturating_add)
}

/// Is there a bracket below a negative power that sums a name by itself?
fn has_inverse(sum: &Sum) -> bool {
    sum.terms
        .iter()
        .flat_map(|term| &term.factors)
        .any(|factor| match factor {
            Factor::Sum(sum, power) => {
                *power < 0 && sum.terms.iter().any(|term| !term.summed().is_empty())
                    || has_inverse(sum)
            }
            _ => false,
        })
}

fn walk(sum: &Sum, depth: usize, see: &mut dyn FnMut(&Factor, usize)) {
    for factor in sum.terms.iter().flat_map(|term| &term.factors) {
        see(factor, depth);
        if let Factor::Sum(inner, _) = factor {
            walk(inner, depth + 1, see);
        }
    }
}

// ------------------------------------------------------------------------------------------------ the generator

/// splitmix64
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, end: usize) -> usize {
        (self.next() % end as u64) as usize
    }
    fn chance(&mut self, percent: usize) -> bool {
        self.below(100) < percent
    }
    fn shuffle<T>(&mut self, all: &mut [T]) {
        for i in (1..all.len()).rev() {
            all.swap(i, self.below(i + 1));
        }
    }
}

struct Maker {
    random: Random,
    /// The vectors from which this text draws, four to eight of the twelve.
    vectors: Vec<usize>,
    /// The names in the order in which they are given out, with their spaces.
    names: Vec<Name>,
    /// `Some(n)`: the names come from the first n, again and again.
    store: Option<usize>,
    /// More names were asked for than there are: the text is thrown away.
    short: bool,
    /// Below an inverse power, where no bracket may be zero.
    inverse: bool,
}

impl Maker {
    fn new(seed: u64, reuse: bool) -> Self {
        let mut random = Random(seed);
        let mut vectors: Vec<usize> = (0..VECTORS).collect();
        random.shuffle(&mut vectors);
        vectors.truncate(4 + random.below(5));
        let mut numbers: Vec<usize> = (0..NAMES).collect();
        random.shuffle(&mut numbers);
        // all names in 4, all in d, all in dh, or each in its own
        let spaces: &[Space] = match random.below(20) {
            0..6 => &[Four],
            6..11 => &[Full],
            11 => &[Hat],
            12..15 => &[Four, Full],
            _ => &[Four, Full, Hat],
        };
        let names = numbers
            .into_iter()
            .map(|n| (n, spaces[random.below(spaces.len())]))
            .collect();
        let store = reuse.then(|| 2 + random.below(3));
        Maker {
            random,
            vectors,
            names,
            store,
            short: false,
            inverse: false,
        }
    }

    fn vector(&mut self) -> usize {
        self.vectors[self.random.below(self.vectors.len())]
    }

    /// A name for a pair of this product: a new one, or one of the store that is neither open nor taken here.
    fn name(&mut self, taken: &[Name], next: &mut usize) -> Name {
        self.name_in(None, taken, next)
    }

    fn name_in(&mut self, space: Option<Space>, taken: &[Name], next: &mut usize) -> Name {
        let fits = |name: &Name| !taken.contains(name) && space.is_none_or(|space| space == name.1);
        if let Some(store) = self.store {
            let free: Vec<Name> = self.names[..store]
                .iter()
                .filter(|name| fits(name))
                .copied()
                .collect();
            if !free.is_empty() {
                return free[self.random.below(free.len())];
            }
        }
        loop {
            *next += 1;
            match self.names.get(*next - 1) {
                Some(name) if fits(name) => return *name,
                Some(_) => {}
                None => {
                    self.short = true;
                    return (NAMES, Four);
                }
            }
        }
    }

    fn number(&mut self) -> (i64, i64) {
        let number = 1 + self.random.below(5) as i64;
        let below = if self.random.chance(10) { 7 } else { 1 };
        (
            if self.random.chance(40) {
                -number
            } else {
                number
            },
            below,
        )
    }

    /// The term again with another number and other names, of the same spaces, for all that it sums: contracted, the two are one
    /// term, and sometimes nothing is left of them. `None` if the term sums nothing.
    fn copy(&mut self, term: &Term, open: &[Name], next: &mut usize) -> Option<Term> {
        let mut taken = open.to_vec();
        let mut new = BTreeMap::new();
        for name in term.names().into_iter().filter(|name| !open.contains(name)) {
            let other = self.name_in(Some(name.1), &taken, next);
            taken.push(other);
            new.insert(name, other);
        }
        if new.is_empty() {
            return None;
        }
        let mut copy = term.renamed(&|name| new.get(&name).copied().unwrap_or(name));
        let opposite = (-term.number.0, term.number.1);
        copy.number = self.number();
        if self.inverse {
            while copy.number == opposite {
                copy.number = self.number();
            }
        } else if self.random.chance(25) {
            copy.number = opposite;
        }
        Some(copy)
    }

    /// `plain`: no name is summed inside.
    fn sum(&mut self, open: &[Name], depth: usize, plain: bool, next: &mut usize) -> Sum {
        let count = 2 + usize::from(self.random.chance(25));
        let (start, share) = (*next, self.random.chance(50));
        let mut end = start;
        let mut terms: Vec<Term> = Vec::new();
        for place in 0..count {
            let mut own = end;
            let copy = (place == 1 && self.random.chance(12))
                .then(|| self.copy(&terms[0], open, &mut own))
                .flatten();
            terms.push(match copy {
                Some(copy) => copy,
                None => {
                    own = if share { start } else { end };
                    self.term(open, depth, plain, &mut own)
                }
            });
            end = end.max(own);
        }
        *next = end;
        Sum {
            open: open.to_vec(),
            terms,
        }
    }

    fn term(&mut self, open: &[Name], depth: usize, plain: bool, next: &mut usize) -> Term {
        let mut factors = Vec::new();
        let mut taken = open.to_vec();
        let pairs = match (plain, depth) {
            (true, _) => 0,
            (_, 0) => 1 + self.random.below(3),
            _ => self.random.below(3),
        };
        let mut ends = open.to_vec();
        for _ in 0..pairs {
            let name = self.name(&taken, next);
            taken.push(name);
            ends.extend([name, name]);
        }
        self.random.shuffle(&mut ends);
        while let Some(x) = ends.pop() {
            let y = (!ends.is_empty()).then(|| self.random.below(ends.len()));
            let factor = match (self.random.below(100), y) {
                (0..16, Some(y))
                    if ends[y].1 == x.1 && (ends[y] != x || self.random.chance(20)) =>
                {
                    Factor::Metric(x, ends.swap_remove(y))
                }
                (16..24, Some(y)) => Factor::Tensor(x, ends.swap_remove(y)),
                (24..46, y) if depth < 2 => {
                    let mut own = vec![x];
                    if let Some(y) = y
                        && ends[y] != x
                        && self.random.chance(30)
                    {
                        own.push(ends.swap_remove(y));
                    }
                    // two sums that share both ends of a name are left to the other branches
                    Factor::Sum(self.sum(&own, depth + 1, plain, next), 1)
                }
                _ => Factor::Vector(self.vector(), x),
            };
            factors.push(factor);
        }
        let reuse = self.store.is_some();
        // up to two brackets without open names
        for _ in 0..2 {
            if depth >= 2 || !self.random.chance(35) {
                break;
            }
            let (plain, power) = match self.random.below(20) {
                0..12 => (plain, 1),
                12..14 => (plain, -1),
                14 => (true, -2),
                15 => (plain || !reuse, 3),
                _ => (plain || !reuse, 2),
            };
            let outside = self.inverse;
            self.inverse |= power < 0;
            factors.push(Factor::Sum(self.sum(&[], depth + 1, plain, next), power));
            self.inverse = outside;
        }
        // the square of a bracket with one or two open names
        if depth < 2 && !plain && self.random.chance(8) {
            let mut own = Vec::new();
            for _ in 0..1 + usize::from(self.random.chance(30)) {
                let name = self.name(&taken, next);
                taken.push(name);
                own.push(name);
            }
            factors.push(Factor::Sum(self.sum(&own, depth + 1, !reuse, next), 2));
        }
        if self.random.chance(12) {
            let space = [Four, Full, Hat][self.random.below(3)];
            factors.push(Factor::Dot(self.vector(), self.vector(), space));
        }
        if factors.is_empty() || self.random.chance(40) {
            factors.push(Factor::Scalar(
                self.random.below(SCALARS),
                1 + self.random.below(2) as i64,
            ));
        }
        Term {
            number: self.number(),
            factors,
        }
    }

    fn text(&mut self) -> Sum {
        let mut next = 0;
        let count = match self.random.below(20) {
            0..11 => 0,
            11..16 => 1,
            16..19 => 2,
            _ => 3,
        };
        let mut open: Vec<Name> = Vec::new();
        for _ in 0..count {
            let name = self.name(&open, &mut next);
            open.push(name);
        }
        let mut sum = Sum {
            open: open.clone(),
            terms: Vec::new(),
        };
        let start = next;
        for _ in 0..[1, 1, 2, 2, 3][self.random.below(5)] {
            next = if self.random.chance(50) { start } else { next };
            sum.terms.push(self.term(&open, 0, false, &mut next));
        }
        // the further term
        if self.random.chance(60) {
            let mut factors: Vec<Factor> = open
                .iter()
                .map(|x| Factor::Vector(self.vector(), *x))
                .collect();
            if factors.is_empty() || self.random.chance(30) {
                factors.push(Factor::Scalar(self.random.below(SCALARS), 1));
            }
            let number = self.number();
            sum.terms.push(Term { number, factors });
        }
        sum
    }
}

/// Text `number` of a family: the first of its row of seeds that has a bracket, at least four vectors, at most 30 factors, at
/// most 300 terms when it is multiplied out, is stored with every term of its brackets, and belongs to the family.
fn made(writer: &Writer, reuse: bool, number: u64) -> Sum {
    (0..)
        .filter_map(|attempt: u64| {
            let mut start = Random(SEED ^ (u64::from(reuse) << 60) ^ (number << 20) ^ attempt);
            let mut maker = Maker::new(start.next(), reuse);
            let sum = maker.text();
            (!maker.short).then_some(sum)
        })
        .find(|sum| {
            let (mut factors, mut brackets, mut vectors) = (0, 0, 0);
            walk(sum, 0, &mut |factor, _| {
                factors += 1;
                match factor {
                    Factor::Sum(..) => brackets += 1,
                    Factor::Vector(..) => vectors += 1,
                    Factor::Dot(..) => vectors += 2,
                    _ => {}
                }
            });
            brackets > 0
                && vectors >= 4
                && factors <= 30
                && terms(sum) <= 300
                && is_clean(sum) != reuse
                && writer.is_whole(sum)
        })
        .unwrap()
}

/// Clean texts by hand, most of them with an inverse of terms that are one up to their names. The contraction makes one term of
/// the two, and a power stands over a product of tensors.
fn by_hand() -> Vec<Sum> {
    let v = |p: usize, x: Name| Factor::Vector(p, x);
    let term = |number: i64, factors: Vec<Factor>| Term {
        number: (number, 1),
        factors,
    };
    let bracket = |terms: Vec<Term>, power: i64| {
        Factor::Sum(
            Sum {
                open: Vec::new(),
                terms,
            },
            power,
        )
    };
    let text = |factor: Factor| Sum {
        open: Vec::new(),
        terms: vec![
            term(1, vec![factor, Factor::Scalar(0, 1)]),
            term(1, vec![Factor::Scalar(1, 1)]),
        ],
    };
    // the same factors twice, with the names 0.. and 10..
    let twice =
        |factors: &dyn Fn(usize) -> Vec<Factor>| vec![term(3, factors(0)), term(5, factors(10))];
    let metric = |space: Space| {
        move |n: usize| {
            let (x, y) = ((n, space), (n + 1, space));
            vec![
                Factor::Vector(0, x),
                Factor::Metric(x, y),
                Factor::Vector(1, y),
            ]
        }
    };
    let pair = |n: usize| vec![v(0, (n, Four)), v(1, (n, Four))];
    let one = |n: usize| {
        vec![
            v(0, (n, Full)),
            Factor::Tensor((n, Full), (n + 1, Full)),
            v(1, (n + 1, Full)),
        ]
    };
    let two = |n: usize| {
        let [x, y, z] = [0, 1, 2].map(|i| (n + i, Full));
        vec![v(0, x), Factor::Tensor(x, y), Factor::Tensor(y, z), v(1, z)]
    };
    let ring = |n: usize| {
        let (x, y) = ((n, Four), (n + 1, Full));
        vec![Factor::Tensor(x, y), Factor::Tensor(y, x)]
    };
    let mut kept = twice(&metric(Four));
    kept.push(term(1, vec![Factor::Scalar(2, 1)]));
    let inside = vec![
        term(1, vec![Factor::Scalar(3, 1)]),
        term(2, vec![bracket(twice(&metric(Full)), -1)]),
    ];
    let mut beside = text(bracket(inside, 1));
    beside.terms[0]
        .factors
        .extend([v(2, (20, Four)), v(3, (20, Four))]);
    vec![
        text(bracket(twice(&metric(Four)), -1)),
        text(bracket(twice(&pair), -1)),
        text(bracket(twice(&metric(Hat)), -1)),
        text(bracket(twice(&one), -1)),
        text(bracket(twice(&two), -1)),
        text(bracket(twice(&ring), -1)),
        beside,
        // a third term: the base stays a sum
        text(bracket(kept, -1)),
        // no inverse
        text(bracket(twice(&metric(Four)), 1)),
    ]
}

// ------------------------------------------------------------------------------------------------ the text as Symbolica has it

struct Writer<'a> {
    heads: &'a Heads,
    /// As in graphs: names `hedge(n,1)`, vectors `Q(i, slot)` and `K(i, slot)`. If not: a symbol, and one head for each vector.
    graph: bool,
}

impl Writer<'_> {
    fn dimension(&self, space: Space) -> Atom {
        match space {
            Four => Atom::num(4),
            Full => Atom::var(self.heads.full),
            Hat => Atom::var(self.heads.hat),
        }
    }
    fn slot(&self, name: Name) -> Atom {
        let label = if self.graph {
            function!(self.heads.hedge, name.0 as i64, 1)
        } else {
            Atom::var(self.heads.names[name.0])
        };
        Minkowski {}.to_symbolic([self.dimension(name.1), label])
    }
    fn vector(&self, p: usize, slot: Atom) -> Atom {
        if self.graph {
            function!(self.heads.momenta[p % 2], (p / 2) as i64, slot)
        } else {
            function!(self.heads.vectors[p], slot)
        }
    }
    fn factor(&self, factor: &Factor) -> Atom {
        match factor {
            Factor::Vector(p, x) => self.vector(*p, self.slot(*x)),
            Factor::Metric(x, y) => function!(ETS.metric, self.slot(*x), self.slot(*y)),
            Factor::Tensor(x, y) => function!(self.heads.tensor, self.slot(*x), self.slot(*y)),
            Factor::Dot(p, q, space) => {
                let vector = |p| self.vector(p, Minkowski {}.to_symbolic([self.dimension(*space)]));
                function!(ETS.metric, vector(*p), vector(*q))
            }
            Factor::Scalar(a, power) => Atom::var(self.heads.scalars[*a]).pow(Atom::num(*power)),
            Factor::Sum(sum, power) => self.sum(sum).pow(Atom::num(*power)),
        }
    }
    /// Symbolica adds like terms. A bracket that is left with one term is no bracket any more, and its names would then stand in
    /// the product around it.
    fn is_whole(&self, sum: &Sum) -> bool {
        sum.terms
            .iter()
            .flat_map(|term| &term.factors)
            .all(|factor| match factor {
                Factor::Sum(sum, _) => {
                    let kept = match self.sum(sum).as_view() {
                        AtomView::Add(add) => add.iter().count(),
                        _ => 1,
                    };
                    kept == sum.terms.len() && self.is_whole(sum)
                }
                _ => true,
            })
    }
    fn sum(&self, sum: &Sum) -> Atom {
        let terms: Vec<Atom> = sum
            .terms
            .iter()
            .map(|term| {
                let number = Atom::num(term.number.0) / Atom::num(term.number.1);
                term.factors
                    .iter()
                    .fold(number, |all, factor| all * self.factor(factor))
            })
            .collect();
        Atom::add_many(&terms)
    }
}

// ------------------------------------------------------------------------------------------------ the numbers

/// 2^61 - 1 and 10^18 + 9.
const PRIMES: [u64; 2] = [2_305_843_009_213_693_951, 1_000_000_000_000_000_009];

/// Upper components of the vectors and of T, and the scalars, for one text in one prime field.
struct Numbers {
    prime: u64,
    vectors: [[u64; SIZE]; VECTORS],
    tensor: [[u64; SIZE]; SIZE],
    scalars: [u64; SCALARS],
}

type Values = [usize; NAMES];

impl Numbers {
    fn new(number: u64, prime: u64) -> Self {
        let mut random = Random(number ^ prime);
        let mut draw = || random.next() % prime;
        Numbers {
            prime,
            vectors: std::array::from_fn(|_| std::array::from_fn(|_| draw())),
            tensor: std::array::from_fn(|_| std::array::from_fn(|_| draw())),
            scalars: std::array::from_fn(|_| draw()),
        }
    }
    fn plus(&self, a: u64, b: u64) -> u64 {
        ((u128::from(a) + u128::from(b)) % u128::from(self.prime)) as u64
    }
    fn times(&self, a: u64, b: u64) -> u64 {
        (u128::from(a) * u128::from(b) % u128::from(self.prime)) as u64
    }
    fn minus(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.prime - a }
    }
    fn whole(&self, a: i64) -> u64 {
        let size = a.unsigned_abs() % self.prime;
        if a < 0 { self.minus(size) } else { size }
    }
    fn power(&self, base: u64, power: i64) -> Option<u64> {
        let (mut base, mut left) = if power < 0 {
            if base == 0 {
                return None;
            }
            (
                self.power(base, self.prime as i64 - 2)?,
                power.unsigned_abs(),
            )
        } else {
            (base, power as u64)
        };
        let mut all = 1 % self.prime;
        while left > 0 {
            if left & 1 == 1 {
                all = self.times(all, base);
            }
            base = self.times(base, base);
            left >>= 1;
        }
        Some(all)
    }
    /// The metric at the component i, times `a`.
    fn lowered(&self, i: usize, a: u64) -> u64 {
        if i == 0 { a } else { self.minus(a) }
    }
    fn dot(&self, p: usize, q: usize, space: Space) -> u64 {
        space.range().fold(0, |all, i| {
            let product = self.times(self.vectors[p][i], self.vectors[q][i]);
            self.plus(all, self.lowered(i, product))
        })
    }

    // ---- the value of a tree, by loops over the components of its names

    fn factor(&self, factor: &Factor, at: &mut Values) -> u64 {
        match factor {
            Factor::Vector(p, x) => self.vectors[*p][at[x.0]],
            Factor::Metric(x, y) => {
                if at[x.0] == at[y.0] {
                    self.lowered(at[x.0], 1)
                } else {
                    0
                }
            }
            Factor::Tensor(x, y) => self.tensor[at[x.0]][at[y.0]],
            Factor::Dot(p, q, space) => self.dot(*p, *q, *space),
            Factor::Scalar(a, power) => self.power(self.scalars[*a], *power).unwrap(),
            Factor::Sum(sum, 2) => self.over(&sum.open, at, &mut |at: &mut Values| {
                let value = self.sum(sum, at);
                self.times(value, value)
            }),
            Factor::Sum(sum, power) => self
                .power(self.sum(sum, at), *power)
                .expect("an inverse of zero"),
        }
    }

    /// The sum of `value` over all components of `names`, with the metric; the outer values come back afterwards.
    fn over(
        &self,
        names: &[Name],
        at: &mut Values,
        value: &mut dyn FnMut(&mut Values) -> u64,
    ) -> u64 {
        let Some((name, others)) = names.split_first() else {
            return value(at);
        };
        let before = at[name.0];
        let mut all = 0;
        for i in name.1.range() {
            at[name.0] = i;
            let part = self.over(others, at, value);
            all = self.plus(all, self.lowered(i, part));
        }
        at[name.0] = before;
        all
    }

    fn sum(&self, sum: &Sum, at: &mut Values) -> u64 {
        sum.terms.iter().fold(0, |all, term| {
            // what sums all its names by itself is the same number for all components
            let (apart, joined): (Vec<&Factor>, Vec<&Factor>) =
                term.factors.iter().partition(|factor| match factor {
                    Factor::Sum(sum, power) => sum.open.is_empty() || *power == 2,
                    other => other.ends().is_empty(),
                });
            let below = self.power(self.whole(term.number.1), -1).unwrap();
            let number = self.times(self.whole(term.number.0), below);
            let number = apart.into_iter().fold(number, |all, factor| {
                let value = self.factor(factor, at);
                self.times(all, value)
            });
            // a squared bracket has summed its open names already
            let squared = |name: &Name| {
                let own = |factor: &Factor| matches!(factor, Factor::Sum(sum, 2) if sum.open.contains(name));
                term.factors.iter().any(own)
            };
            let mut names = term.pairs();
            names.retain(|name| !squared(name));
            let value = self.over(&names, at, &mut |at: &mut Values| {
                joined.iter().fold(1, |all, factor| {
                    if all == 0 {
                        return 0;
                    }
                    let value = self.factor(factor, at);
                    self.times(all, value)
                })
            });
            self.plus(all, self.times(number, value))
        })
    }

    /// The value of a whole text at all components of its open names.
    fn tree(&self, sum: &Sum, writer: &Writer) -> Dense {
        let mut open: Vec<(String, Name)> = sum
            .open
            .iter()
            .map(|x| (writer.slot(*x).to_canonical_string(), *x))
            .collect();
        open.sort();
        let mut data = Vec::new();
        let mut at = [0; NAMES];
        for place in 0..SIZE.pow(open.len() as u32) {
            let mut rest = place;
            let mut inside = true;
            for (_, name) in open.iter().rev() {
                at[name.0] = rest % SIZE;
                inside &= name.1.range().contains(&at[name.0]);
                rest /= SIZE;
            }
            data.push(if inside { self.sum(sum, &mut at) } else { 0 });
        }
        Dense {
            names: open.into_iter().map(|(name, _)| name).collect(),
            data,
        }
    }
}

// ------------------------------------------------------------------------------------------------ the judge

/// A tensor by its upper components: SIZE for each name, the last name fastest; outside of a name's space they are 0.
#[derive(Clone, Debug, PartialEq)]
struct Dense {
    names: Vec<String>,
    data: Vec<u64>,
}

impl Dense {
    fn number(value: u64) -> Self {
        Dense {
            names: Vec::new(),
            data: vec![value],
        }
    }
}

/// One argument of a metric, a scalar product or T: a slot with its name, or a vector with a slot that has none.
enum Argument {
    Slot(Space, String),
    Vector(Space, usize),
}

struct Judge<'a> {
    heads: &'a Heads,
    numbers: &'a Numbers,
}

impl Judge<'_> {
    fn space(&self, slot: AtomView<'_>) -> Option<(Space, Option<String>)> {
        let AtomView::Fun(f) = slot else {
            return None;
        };
        if f.get_symbol() != Minkowski::selfless_symbol() || !matches!(f.get_nargs(), 1 | 2) {
            return None;
        }
        let dimension = f.get(0).to_owned();
        let space = if dimension == Atom::num(4) {
            Four
        } else if dimension == Atom::var(self.heads.full) {
            Full
        } else if dimension == Atom::var(self.heads.hat) {
            Hat
        } else {
            return None;
        };
        Some((
            space,
            (f.get_nargs() == 2).then(|| slot.to_canonical_string()),
        ))
    }

    /// A vector with its slot.
    fn vector(&self, value: AtomView<'_>) -> Option<(usize, Space, Option<String>)> {
        let AtomView::Fun(f) = value else {
            return None;
        };
        let of = |heads: &[Symbol]| heads.iter().position(|head| *head == f.get_symbol());
        let (place, slot) = match (
            of(&self.heads.vectors),
            of(&self.heads.momenta),
            f.get_nargs(),
        ) {
            (Some(place), _, 1) => (place, f.get(0)),
            (_, Some(half), 2) => {
                let number = usize::try_from(i64::try_from(f.get(0)).ok()?).ok()?;
                (2 * number.min(VECTORS) + half, f.get(1))
            }
            _ => return None,
        };
        let (space, name) = self.space(slot)?;
        (place < VECTORS).then_some((place, space, name))
    }

    fn argument(&self, value: AtomView<'_>) -> Option<Argument> {
        if let Some((space, name)) = self.space(value) {
            return name.map(|name| Argument::Slot(space, name));
        }
        match self.vector(value)? {
            (place, space, None) => Some(Argument::Vector(space, place)),
            _ => None,
        }
    }

    /// A tensor of two slots, `entry` by its upper components, with what stands in them.
    fn two(&self, a: Argument, b: Argument, entry: &dyn Fn(usize, usize) -> u64) -> Dense {
        let n = self.numbers;
        let inside = |argument: &Argument, i: usize| match argument {
            Argument::Slot(space, _) | Argument::Vector(space, _) => space.range().contains(&i),
        };
        // a vector in a slot is summed with it, and so are two slots of one name
        let closes = |argument: &Argument, i: usize, value: u64| match argument {
            Argument::Slot(..) => value,
            Argument::Vector(_, place) => n.lowered(i, n.times(value, n.vectors[*place][i])),
        };
        let names: Vec<&String> = [&a, &b]
            .into_iter()
            .filter_map(|argument| match argument {
                Argument::Slot(_, name) => Some(name),
                Argument::Vector(..) => None,
            })
            .collect();
        let trace = names.len() == 2 && names[0] == names[1];
        let turned = names.len() == 2 && names[0] > names[1];
        let rank = if trace { 0 } else { names.len() };
        let mut data = vec![0; SIZE.pow(rank as u32)];
        for i in 0..SIZE {
            for j in 0..SIZE {
                if !inside(&a, i) || !inside(&b, j) || trace && i != j {
                    continue;
                }
                let mut value = closes(&b, j, closes(&a, i, entry(i, j)));
                if trace {
                    value = n.lowered(i, value);
                }
                let place = match (rank, &a) {
                    (0, _) => 0,
                    (1, Argument::Slot(..)) => i,
                    (1, _) => j,
                    _ if turned => SIZE * j + i,
                    _ => SIZE * i + j,
                };
                data[place] = n.plus(data[place], value);
            }
        }
        let mut names: Vec<String> = if trace {
            Vec::new()
        } else {
            names.into_iter().cloned().collect()
        };
        names.sort();
        Dense { names, data }
    }

    /// The factors of a chain or a trace as one matrix, by its upper components: T or the metric between the marks `in` and `out`,
    /// turned if they stand the other way round, and the metric of the space between neighbours.
    fn word<'a>(
        &self,
        space: Space,
        factors: impl IntoIterator<Item = AtomView<'a>>,
    ) -> Option<[[u64; SIZE]; SIZE]> {
        let n = self.numbers;
        let marks = [SPENSO_TAG.chain_in, SPENSO_TAG.chain_out].map(Atom::var);
        let mut all: Option<[[u64; SIZE]; SIZE]> = None;
        for factor in factors {
            let AtomView::Fun(f) = factor else {
                return None;
            };
            let entry: &dyn Fn(usize, usize) -> u64 = if f.get_symbol() == self.heads.tensor {
                &|i, j| n.tensor[i][j]
            } else if f.get_symbol() == ETS.metric || f.get_symbol() == SPENSO_TAG.dot {
                // idenso's algebra writes a `dot(p, q)` that it is given as `chain(p, q, dot(in, out))`
                &|i, j| if i == j { n.lowered(i, 1) } else { 0 }
            } else {
                return None;
            };
            let ends: Vec<Atom> = f.iter().map(|end| end.to_owned()).collect();
            let turned = match &ends[..] {
                [a, b] if *a == marks[0] && *b == marks[1] => false,
                [a, b] if *a == marks[1] && *b == marks[0] => true,
                _ => return None,
            };
            let entry = |i, j| if turned { entry(j, i) } else { entry(i, j) };
            all = Some(match all {
                None => std::array::from_fn(|i| std::array::from_fn(|j| entry(i, j))),
                Some(left) => std::array::from_fn(|i| {
                    std::array::from_fn(|j| {
                        space.range().fold(0, |all, k| {
                            n.plus(all, n.lowered(k, n.times(left[i][k], entry(k, j))))
                        })
                    })
                }),
            });
        }
        all
    }

    /// The product of two tensors, summed over the names that both have.
    fn product(&self, a: &Dense, b: &Dense) -> Dense {
        let n = self.numbers;
        if a.names.is_empty() || b.names.is_empty() {
            let (number, other) = if a.names.is_empty() {
                (a.data[0], b)
            } else {
                (b.data[0], a)
            };
            let data = other
                .data
                .iter()
                .map(|value| n.times(number, *value))
                .collect();
            return Dense {
                names: other.names.clone(),
                data,
            };
        }
        let common: Vec<&str> = a
            .names
            .iter()
            .filter(|name| b.names.contains(name))
            .map(String::as_str)
            .collect();
        let mut open: Vec<&str> = a
            .names
            .iter()
            .chain(&b.names)
            .map(String::as_str)
            .filter(|name| !common.contains(name))
            .collect();
        open.sort_unstable();
        // how far one step of each name goes in the entries of a tensor
        let steps = |tensor: &Dense, names: &[&str]| -> Vec<usize> {
            let place = |name: &&str| tensor.names.iter().position(|own| own == name);
            let size = |place: usize| SIZE.pow((tensor.names.len() - 1 - place) as u32);
            names
                .iter()
                .map(|name| place(name).map_or(0, size))
                .collect()
        };
        let digits = |place: usize, names: &[&str]| -> Vec<usize> {
            (0..names.len())
                .rev()
                .map(|k| place / SIZE.pow(k as u32) % SIZE)
                .collect()
        };
        let far = |steps: &[usize], digits: &[usize]| -> usize {
            steps
                .iter()
                .zip(digits)
                .map(|(step, digit)| step * digit)
                .sum()
        };
        let summed: Vec<(usize, usize, bool)> = (0..SIZE.pow(common.len() as u32))
            .map(|inner| {
                let digits = digits(inner, &common);
                let minus = digits.iter().filter(|digit| **digit > 0).count() % 2 == 1;
                (
                    far(&steps(a, &common), &digits),
                    far(&steps(b, &common), &digits),
                    minus,
                )
            })
            .collect();
        let (in_a, in_b) = (steps(a, &open), steps(b, &open));
        let data = (0..SIZE.pow(open.len() as u32))
            .map(|place| {
                let digits = digits(place, &open);
                let (at_a, at_b) = (far(&in_a, &digits), far(&in_b, &digits));
                summed.iter().fold(0, |all, (more_a, more_b, minus)| {
                    let product = n.times(a.data[at_a + more_a], b.data[at_b + more_b]);
                    n.plus(all, if *minus { n.minus(product) } else { product })
                })
            })
            .collect();
        Dense {
            names: open.into_iter().map(str::to_owned).collect(),
            data,
        }
    }

    /// The ends that a bare tensor, or a power of one, shows to its product: `p(x)^2` has two ends of x, though its value has none
    /// that is open. `None` for a bracket, which shows only its open names.
    fn shown(&self, factor: AtomView<'_>) -> Option<Vec<String>> {
        match factor {
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let one = self.shown(base)?;
                // `T(x,x)^2` is the square of a number: its name has two ends, not four
                if self.read(base).is_ok_and(|base| base.names.is_empty()) {
                    return Some(one);
                }
                let copies = usize::try_from(i64::try_from(exponent).ok()?).ok()?;
                Some(std::iter::repeat_n(one, copies.min(9)).flatten().collect())
            }
            AtomView::Fun(f) => {
                if let Some((_, _, name)) = self.vector(factor) {
                    return Some(name.into_iter().collect());
                }
                let slot = |value| match self.argument(value) {
                    Some(Argument::Slot(_, name)) => Some(name),
                    _ => None,
                };
                (f.get_symbol() != SPENSO_TAG.bracket).then(|| f.iter().filter_map(slot).collect())
            }
            _ => None,
        }
    }

    /// The value of a text. A sum, a term and a power sum the names that stand twice in them.
    fn read(&self, value: AtomView<'_>) -> Step<Dense> {
        let n = self.numbers;
        let unknown = || format!("cannot be read: {value}");
        match value {
            AtomView::Num(_) => {
                let number = Rational::try_from(value).map_err(|_| unknown())?;
                let part = |text: String| -> Step<u64> {
                    let (sign, digits) = match text.strip_prefix('-') {
                        Some(digits) => (true, digits),
                        None => (false, &text[..]),
                    };
                    let size = digits.bytes().try_fold(0, |all, digit| {
                        let digit = digit.is_ascii_digit().then(|| u64::from(digit - b'0'))?;
                        Some(n.plus(n.times(all, 10), digit))
                    });
                    let size = size.ok_or_else(unknown)?;
                    Ok(if sign { n.minus(size) } else { size })
                };
                let below = part(number.denominator_ref().to_string())?;
                let below = n.power(below, -1).ok_or_else(unknown)?;
                Ok(Dense::number(
                    n.times(part(number.numerator_ref().to_string())?, below),
                ))
            }
            AtomView::Var(_) => {
                let value = value.to_owned();
                if value == Atom::var(self.heads.full) {
                    return Ok(Dense::number(SIZE as u64));
                }
                if value == Atom::var(self.heads.hat) {
                    return Ok(Dense::number(SIZE as u64 - 4));
                }
                let place = self
                    .heads
                    .scalars
                    .iter()
                    .position(|a| value == Atom::var(*a));
                Ok(Dense::number(n.scalars[place.ok_or_else(unknown)?]))
            }
            AtomView::Add(sum) => {
                let mut all: Option<Dense> = None;
                for term in sum.iter() {
                    let term = self.read(term)?;
                    match &mut all {
                        None => all = Some(term),
                        Some(all) if all.names == term.names => {
                            for (value, more) in all.data.iter_mut().zip(term.data) {
                                *value = n.plus(*value, more);
                            }
                        }
                        Some(_) => return Err(format!("terms with other open names: {value}")),
                    }
                }
                all.ok_or_else(unknown)
            }
            AtomView::Mul(product) => {
                let mut factors = product
                    .iter()
                    .map(|factor| self.read(factor))
                    .collect::<Step<Vec<_>>>()?;
                let mut ends: BTreeMap<String, usize> = BTreeMap::new();
                for (factor, value) in product.iter().zip(&factors) {
                    for name in self.shown(factor).unwrap_or_else(|| value.names.clone()) {
                        *ends.entry(name).or_default() += 1;
                    }
                }
                if let Some((name, _)) = ends.iter().find(|(_, count)| **count > 2) {
                    return Err(format!("{name} has more than two ends in {value}"));
                }
                let mut all = Dense::number(1);
                while !factors.is_empty() {
                    let next = factors
                        .iter()
                        .position(|factor| factor.names.iter().any(|name| all.names.contains(name)))
                        .unwrap_or(0);
                    all = self.product(&all, &factors.swap_remove(next));
                    if all.names.len() > 6 {
                        return Err(format!("cannot be read, too many open names: {value}"));
                    }
                }
                Ok(all)
            }
            AtomView::Pow(power) => {
                let (base_of, exponent) = power.get_base_exp();
                let base = self.read(base_of)?;
                let exponent = i64::try_from(exponent).map_err(|_| unknown())?;
                if base.names.is_empty() {
                    let value = n.power(base.data[0], exponent);
                    let value = value
                        .ok_or_else(|| format!("an inverse of zero in {}", one_line(base_of)))?;
                    return Ok(Dense::number(value));
                }
                match exponent {
                    2 => Ok(self.product(&base, &base)),
                    _ => Err(format!("a power of an open base: {value}")),
                }
            }
            AtomView::Fun(f) => {
                if let Some((place, space, name)) = self.vector(value) {
                    // without a name a vector stands only in the slot of another tensor
                    let name = name.ok_or_else(unknown)?;
                    let data = (0..SIZE)
                        .map(|i| {
                            if space.range().contains(&i) {
                                n.vectors[place][i]
                            } else {
                                0
                            }
                        })
                        .collect();
                    return Ok(Dense {
                        names: vec![name],
                        data,
                    });
                }
                let head = f.get_symbol();
                if head == SPENSO_TAG.bracket && f.get_nargs() == 1 {
                    return self.read(f.get(0));
                }
                if head == SPENSO_TAG.chain && f.get_nargs() > 2 {
                    let ends = [f.get(0), f.get(1)].map(|end| self.argument(end));
                    let [Some(a), Some(b)] = ends else {
                        return Err(unknown());
                    };
                    let [first, last] = [&a, &b].map(|end| match end {
                        Argument::Slot(space, _) | Argument::Vector(space, _) => *space,
                    });
                    let word = self.word(first, f.iter().skip(2)).filter(|_| first == last);
                    let word = word.ok_or_else(unknown)?;
                    return Ok(self.two(a, b, &|i, j| word[i][j]));
                }
                if head == SPENSO_TAG.trace && f.get_nargs() == 2 {
                    let Some((space, None)) = self.space(f.get(0)) else {
                        return Err(unknown());
                    };
                    let word = match f.get(1) {
                        AtomView::Fun(all) if all.get_symbol().get_name() == "spenso::cyclic" => {
                            self.word(space, all.iter())
                        }
                        one => self.word(space, [one]),
                    };
                    let word = word.ok_or_else(unknown)?;
                    let trace = |all, i: usize| n.plus(all, n.lowered(i, word[i][i]));
                    return Ok(Dense::number(space.range().fold(0, trace)));
                }
                if f.get_nargs() == 2
                    && let (Some(a), Some(b)) = (self.argument(f.get(0)), self.argument(f.get(1)))
                {
                    let metric = |i: usize, j: usize| if i == j { n.lowered(i, 1) } else { 0 };
                    if head == ETS.metric || head == SPENSO_TAG.dot {
                        return Ok(self.two(a, b, &metric));
                    }
                    if head == self.heads.tensor {
                        return Ok(self.two(a, b, &|i, j| n.tensor[i][j]));
                    }
                }
                Err(unknown())
            }
        }
    }
}

// ------------------------------------------------------------------------------------------------ the ways through idenso

fn one_line(value: impl Display) -> String {
    value.to_string().replace('\n', " ").replace('|', "/")
}

fn cooking() -> CookSettings {
    CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true)
}

/// A text with labels of any form, as a caller gives it to idenso.
fn admitted(value: &Atom) -> Step<Tensor> {
    let cooked = cooking().try_cook(value.as_view()).map_err(one_line)?;
    SymbolicTensor::infer_indexed(cooked).map_err(|error| format!("read: {}", one_line(error)))
}

fn written(value: &Tensor) -> Atom {
    cooking().uncook(value.expression().as_view())
}

fn contraction(value: &Tensor, settings: ContractSettings<'_>) -> Step<Tensor> {
    value
        .contract(settings)
        .map_err(|error| format!("contract: {}", one_line(error)))
}

/// Metrics between two names, and nothing else.
fn metrics(value: &Tensor) -> Step<Tensor> {
    contraction(
        value,
        ContractSettings {
            rank_one: false,
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        },
    )
}

fn algebra(value: &Tensor, settings: &AlgebraSettings) -> Step<Tensor> {
    value
        .simplify_algebra(settings)
        .map_err(|error| format!("algebra: {}", one_line(error)))
}

fn dots(value: &Tensor) -> Step<Tensor> {
    value
        .to_dots()
        .map_err(|error| format!("to_dots: {}", one_line(error)))
}

/// The algebra, then the scalar products.
fn simplify(value: &Tensor, settings: &AlgebraSettings) -> Step<Tensor> {
    dots(&algebra(value, settings)?)
}

/// The canonical form of a sum of monomials: multiplied out, the scalar products behind symbols, `canonize`, and back.
fn canonical(value: &Tensor) -> Step<Atom> {
    let monomials = value.expression().expand();
    if monomials.is_zero() {
        return Ok(monomials);
    }
    let is_dot =
        |view: AtomView<'_>| matches!(view, AtomView::Fun(f) if f.get_symbol() == SPENSO_TAG.dot);
    let mut products = Vec::new();
    monomials.as_view().visitor(&mut |view| {
        if is_dot(view) {
            products.push(view.to_owned());
        }
        !is_dot(view)
    });
    products.sort_by_cached_key(|product| product.to_canonical_string());
    products.dedup();
    let alias = |i: usize| Atom::var(symbol!(format!("random_texts::product{i}")));
    let hidden = monomials.replace_map(|view, _, out| {
        if is_dot(view)
            && let Some(i) = products
                .iter()
                .position(|product| product.as_view() == view)
        {
            **out = alias(i);
        }
    });
    let canonized = SymbolicTensor::infer_indexed(hidden)
        .map_err(|error| format!("read, before canonize: {}", one_line(error)))?
        .canonize()
        .map_err(|error| format!("canonize: {}", one_line(error)))?;
    let back: Vec<Replacement> = (0..products.len())
        .map(|i| Replacement::new(alias(i).to_pattern(), products[i].clone()))
        .collect();
    Ok(cooking().uncook(canonized.expression().replace_multiple(&back).as_view()))
}

const WAYS: [&str; 14] = [
    "the metrics alone",
    "the algebra alone",
    "the algebra alone, BMHV",
    "the algebra to dots, BMHV",
    "the local algebra",
    UNTESTED,
    "to_dots alone",
    "simplify",
    "simplify, BMHV",
    "metrics, read again, simplify, BMHV",
    "simplify, BMHV, expand, canonize",
    CANONICAL,
    "contract alone",
    "contract alone, expand off",
];

/// The text is multiplied out before the algebra. That is Symbolica's step, and it would spoil a text of the family `reused` before
/// idenso sees it: this way is for clean texts.
const CANONICAL: &str = "expand, simplify, BMHV, expand, canonize";

/// The algebra writes the tensor T of two slots as a part of a chain or a trace, and the reader refuses that form without its
/// placeholders: 837 of 3,696 clean texts and 542 of 1,796 reused ones. So this way is NOT tested.
const UNTESTED: &str = "the local algebra, read again, to_dots";

fn through(way: &str, value: &Atom, heads: &Heads) -> Step<Atom> {
    // without gamma matrices and epsilon tensors
    let plain = AlgebraSettings::default();
    let local = AlgebraSettings {
        contract: AlgebraContraction::Dots,
        ..plain.clone()
    };
    // with both, in the BMHV scheme
    let spaces = BmhvSpaces::new(heads.full, heads.hat).map_err(one_line)?;
    let gamma = GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces));
    let bmhv = AlgebraSettings {
        gamma: Some(gamma),
        epsilon: true,
        ..Default::default()
    };
    let to_dots = AlgebraSettings {
        contract: AlgebraContraction::Dots,
        ..bmhv.clone()
    };
    let tensor = admitted(value)?;
    Ok(match way {
        "the metrics alone" => written(&metrics(&tensor)?),
        "the algebra alone" => written(&algebra(&tensor, &plain)?),
        "the algebra alone, BMHV" => written(&algebra(&tensor, &bmhv)?),
        "the algebra to dots, BMHV" => written(&algebra(&tensor, &to_dots)?),
        "the local algebra" => written(&algebra(&tensor, &local)?),
        UNTESTED => written(&dots(&admitted(&written(&algebra(&tensor, &local)?))?)?),
        "to_dots alone" => written(&dots(&tensor)?),
        "simplify" => written(&simplify(&tensor, &plain)?).expand_num(),
        "simplify, BMHV" => written(&simplify(&tensor, &bmhv)?).expand_num(),
        "metrics, read again, simplify, BMHV" => {
            let again = admitted(&written(&metrics(&tensor)?))?;
            written(&simplify(&again, &bmhv)?).expand_num()
        }
        "simplify, BMHV, expand, canonize" => canonical(&simplify(&tensor, &bmhv)?)?,
        CANONICAL => canonical(&simplify(&admitted(&value.expand())?, &bmhv)?)?,
        "contract alone" => written(&contraction(&tensor, ContractSettings::default())?),
        "contract alone, expand off" => {
            let settings = ContractSettings {
                expand: false,
                ..Default::default()
            };
            written(&contraction(&tensor, settings)?)
        }
        _ => panic!("no such way: {way}"),
    })
}

// ------------------------------------------------------------------------------------------------ the verdict

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Verdict {
    Right,
    Wrong,
    Broken,
    Unread,
    Refused,
    Panic,
}

thread_local! {
    /// Idenso is at work: a panic is a verdict, and is not printed by itself.
    static WORKS: Cell<bool> = const { Cell::new(false) };
    /// Where the last such panic was.
    static PLACE: RefCell<String> = const { RefCell::new(String::new()) };
}

fn listen() {
    let before = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        if WORKS.get() {
            let place = info
                .location()
                .map(|place| format!("{}:{}", place.file(), place.line()));
            PLACE.with(|last| *last.borrow_mut() = place.unwrap_or_default());
        } else {
            before(info);
        }
    }));
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Family {
    Clean,
    Reused,
    Hand,
}
use Family::{Clean, Hand, Reused};

impl Family {
    fn name(self) -> &'static str {
        match self {
            Clean => "clean",
            Reused => "reused",
            Hand => "hand",
        }
    }
    /// The numbers of the texts of one part.
    fn numbers(self, part: u64) -> std::ops::Range<u64> {
        match self {
            Hand => 0..by_hand().len() as u64,
            _ => part * PART..(part + 1) * PART,
        }
    }
    fn ways(self) -> impl Iterator<Item = &'static str> {
        WAYS.into_iter()
            .filter(move |way| self != Reused || *way != CANONICAL)
    }
}

/// A text with its value in both prime fields.
struct Case {
    /// The family, and whether a bracket below a negative power sums a name.
    sort: &'static str,
    number: u64,
    tree: Sum,
    text: Atom,
    numbers: [Numbers; 2],
    values: [Dense; 2],
}

impl Case {
    fn new(heads: &Heads, family: Family, number: u64) -> Self {
        let writer = Writer {
            heads,
            graph: number % 2 == 1,
        };
        let tree = match family {
            Hand => by_hand().swap_remove(number as usize),
            _ => made(&writer, family == Reused, number),
        };
        assert!(writer.is_whole(&tree) && is_clean(&tree) == (family != Reused));
        let sort = match (family, has_inverse(&tree)) {
            (Clean, false) => "clean",
            (Clean, true) => "clean, inverse",
            (Reused, false) => "reused",
            (Reused, true) => "reused, inverse",
            (Hand, false) => "hand",
            (Hand, true) => "hand, inverse",
        };
        let numbers = PRIMES.map(|prime| Numbers::new(number, prime));
        let values = [0, 1].map(|i| numbers[i].tree(&tree, &writer));
        Case {
            sort,
            number,
            text: writer.sum(&tree),
            tree,
            numbers,
            values,
        }
    }

    /// Is `value` the value of this text? The error is the judge's.
    fn holds(&self, heads: &Heads, value: &Atom) -> Step<bool> {
        let mut same = [false; 2];
        for (same, (numbers, wanted)) in same.iter_mut().zip(self.numbers.iter().zip(&self.values))
        {
            *same = if value.is_zero() {
                // a zero has no names
                wanted.data.iter().all(|value| *value == 0)
            } else {
                Judge { heads, numbers }.read(value.as_view())? == *wanted
            };
        }
        assert_eq!(
            same[0], same[1],
            "the two prime fields disagree on text {}",
            self.number
        );
        Ok(same[0])
    }

    /// The verdict on one way, the message for one that is not right, and whether the value has an index in a denominator.
    fn verdict(&self, heads: &Heads, way: &str) -> (Verdict, String, bool) {
        WORKS.set(true);
        let result = catch_unwind(AssertUnwindSafe(|| through(way, &self.text, heads)));
        WORKS.set(false);
        match result {
            Err(cause) => {
                let message = cause
                    .downcast_ref::<String>()
                    .cloned()
                    .or_else(|| cause.downcast_ref::<&str>().map(|text| (*text).to_owned()))
                    .unwrap_or_default();
                let place = PLACE.with(|place| place.borrow().clone());
                (
                    Verdict::Panic,
                    format!("{} AT {place}", one_line(message)),
                    false,
                )
            }
            Ok(Err(message)) => (Verdict::Refused, message, false),
            Ok(Ok(value)) => match self.holds(heads, &value) {
                Ok(true) => (Verdict::Right, String::new(), false),
                Ok(false) => (Verdict::Wrong, one_line(&value), false),
                Err(message) => {
                    let known = !message.starts_with("cannot be read");
                    let verdict = if known {
                        Verdict::Broken
                    } else {
                        Verdict::Unread
                    };
                    let below = in_a_denominator(value.as_view()).is_some();
                    (
                        verdict,
                        format!("{} IN {}", one_line(message), one_line(&value)),
                        below,
                    )
                }
            },
        }
    }
}

/// The words of every refusal that a text may get. The first two belong to [`UNTESTED`] alone.
const REFUSALS: [&str; 6] = [
    "Spenso chain placeholders are only valid as tensor ports inside chain or trace factors",
    "inner products require rank-one tensor operands",
    "two sums have one name",
    "occurs on more than two compatible",
    "a non-scalar tensor power requires a non-negative integer exponent",
    "Negative non-even power on non-scalar node",
];

/// How many texts each part may refuse at most, for the sorts without an inverse.
const REFUSED: [(&str, &str, &[u64]); 5] = [
    ("clean", UNTESTED, &[108, 110, 119, 99, 100, 93, 115, 93]),
    ("reused", UNTESTED, &[133, 132, 149, 128]),
    ("reused", "the metrics alone", &[0, 1, 0, 2]),
    (
        "reused",
        "metrics, read again, simplify, BMHV",
        &[0, 1, 1, 2],
    ),
    ("reused", "simplify, BMHV, expand, canonize", &[0, 1, 1, 2]),
];

/// How many texts with an inverse each part may refuse or break at most, all ways but [`UNTESTED`] together, and that one alone.
const BROKEN_OR_REFUSED: [(&str, &[u64], &[u64]); 3] = [
    (
        "clean, inverse",
        &[4, 2, 0, 6, 0, 2, 2, 2],
        &[13, 13, 10, 18, 12, 18, 15, 9],
    ),
    ("reused, inverse", &[1, 3, 1, 15], &[18, 16, 20, 22]),
    ("hand, inverse", &[28], &[2]),
];

/// One part of a family through all ways. Prints every verdict that is not `right`, and the tables.
fn part(family: Family, part: u64) {
    let heads = heads();
    let own = family.name();
    let mut table: BTreeMap<(&str, &str, Verdict), u64> = BTreeMap::new();
    // what must not be: each is printed, and the test fails at the end, so that one run shows them all
    let mut bad = Vec::new();
    for number in family.numbers(part) {
        let case = Case::new(&heads, family, number);
        let judged = case.holds(&heads, &case.text);
        assert_eq!(
            judged,
            Ok(true),
            "{own} {number}: {}, made from {:?}",
            case.text,
            case.tree
        );
        let inverse = case.sort != own;
        for way in family.ways() {
            let (verdict, message, below) = case.verdict(&heads, way);
            *table.entry((case.sort, way, verdict)).or_default() += 1;
            let good = match verdict {
                Verdict::Right => continue,
                Verdict::Broken => inverse && below,
                Verdict::Refused => REFUSALS
                    .iter()
                    .position(|words| message.contains(words))
                    .is_some_and(|i| i > 1 || way == UNTESTED),
                Verdict::Wrong | Verdict::Unread | Verdict::Panic => false,
            };
            let line = format!("{verdict:?} | {} | {number} | {way} | {message}", case.sort);
            println!("{line}");
            if !good {
                println!("TEXT | {} | {number} | {}", case.sort, one_line(&case.text));
                bad.push(line);
            }
        }
    }
    for ((sort, way, verdict), count) in &table {
        println!("TABLE | {sort} | {part} | {way} | {verdict:?} | {count}");
    }
    let place = part as usize;
    for ((sort, way, verdict), count) in &table {
        if *verdict == Verdict::Refused && *sort == own {
            let most = REFUSED.iter().find(|(of, on, _)| (of, on) == (sort, way));
            let most = most.map_or(0, |(_, _, most)| most[place]);
            if *count > most {
                bad.push(format!("{sort}, {way}: {count} refused, not {most}"));
            }
        }
    }
    for (sort, most, most_untested) in BROKEN_OR_REFUSED {
        let count = |untested: bool| -> u64 {
            let of = |(of, way, verdict): &(&str, &str, Verdict)| {
                *of == sort && (*way == UNTESTED) == untested && *verdict != Verdict::Right
            };
            table
                .iter()
                .filter(|(key, _)| of(key))
                .map(|(_, count)| count)
                .sum()
        };
        for (untested, most) in [(false, most), (true, most_untested)] {
            let count = count(untested);
            if count > 0 && count > most[place] {
                bad.push(format!(
                    "{sort}: {count} refused or broken, not {}",
                    most[place]
                ));
            }
        }
    }
    assert!(bad.is_empty(), "{own}, part {part}: {bad:#?}");
}

macro_rules! parts {
    ($($name:ident: $family:ident, $part:literal;)*) => {
        $(#[test]
        #[ignore = "slow: 500 random texts through every way"]
        fn $name() {
            part($family, $part);
        })*
    };
}

parts! {
    clean_0: Clean, 0;
    clean_1: Clean, 1;
    clean_2: Clean, 2;
    clean_3: Clean, 3;
    clean_4: Clean, 4;
    clean_5: Clean, 5;
    clean_6: Clean, 6;
    clean_7: Clean, 7;
    reused_0: Reused, 0;
    reused_1: Reused, 1;
    reused_2: Reused, 2;
    reused_3: Reused, 3;
}

#[test]
fn the_texts_by_hand() {
    part(Hand, 0);
}

/// Texts by hand that the judge has to tell apart or to refuse, without a contraction.
#[test]
fn the_judge() {
    let heads = heads();
    // x and y are names in 4, the vectors p, q, r, s are the first four, a and b the first two scalars.
    let writer = Writer {
        heads: &heads,
        graph: false,
    };
    let v = |p: usize, x: usize| writer.factor(&Factor::Vector(p, (x, Four)));
    let dot = |p: usize, q: usize| writer.factor(&Factor::Dot(p, q, Four));
    let a = |i: usize| Atom::var(heads.scalars[i]);
    let numbers = PRIMES.map(|prime| Numbers::new(7, prime));
    let read = |value: &Atom| {
        [0, 1].map(|i| {
            Judge {
                heads: &heads,
                numbers: &numbers[i],
            }
            .read(value.as_view())
        })
    };
    let (x, y) = (0, 1);
    let pq = |x: usize| v(0, x) * v(1, x);
    // T with names in d, and what the contraction makes of two of them that share a name
    let t = |x: usize, y: usize| writer.factor(&Factor::Tensor((x, Full), (y, Full)));
    let slot = |x: usize| writer.slot((x, Full));
    let [forth, back] = {
        let [a, b] = [SPENSO_TAG.chain_in, SPENSO_TAG.chain_out].map(Atom::var);
        [
            function!(heads.tensor, &a, &b),
            function!(heads.tensor, &b, &a),
        ]
    };
    let chain = |a: Atom, b: Atom, all: [&Atom; 2]| SPENSO_TAG.chain(&a, &b, all);
    let space = Minkowski {}.to_symbolic([Atom::var(heads.full)]);
    let p = writer.vector(0, space.clone());
    let q = writer.vector(1, space.clone());
    let [p_at, q_at] = [0, 1].map(|p| {
        let writer = &writer;
        move |x: usize| writer.factor(&Factor::Vector(p, (x, Full)))
    });
    let link = function!(
        SPENSO_TAG.dot,
        Atom::var(SPENSO_TAG.chain_in),
        Atom::var(SPENSO_TAG.chain_out)
    );
    // text, its value, and the value that a pair closed between two sums of one name gives
    let texts = [
        (
            (a(0) + pq(x)) * pq(x) + a(1),
            a(0) * dot(0, 1) + dot(0, 1).pow(Atom::num(2)) + a(1),
            a(0) * dot(0, 1) + dot(0, 0) * dot(1, 1) + a(1),
        ),
        (
            (a(0) + pq(x)).pow(Atom::num(2)),
            (a(0) + dot(0, 1)).pow(Atom::num(2)),
            a(0).pow(Atom::num(2)) + a(0) * dot(0, 1) * 2 + dot(0, 0) * dot(1, 1),
        ),
        (
            (a(0) + pq(x)) * (a(1) + v(0, x) * v(2, x)),
            (a(0) + dot(0, 1)) * (a(1) + dot(0, 2)),
            a(0) * a(1) + a(0) * dot(0, 2) + a(1) * dot(0, 1) + dot(0, 0) * dot(1, 2),
        ),
        (
            (pq(x) + v(2, x) * v(3, x)) * v(4, x),
            (dot(0, 1) + dot(2, 3)) * v(4, x),
            dot(0, 4) * v(1, x) + dot(2, 4) * v(3, x),
        ),
        (
            writer.factor(&Factor::Metric((x, Four), (y, Four))) * v(0, x) * v(1, y),
            dot(0, 1),
            dot(0, 0),
        ),
        (
            writer
                .factor(&Factor::Metric((x, Four), (y, Four)))
                .pow(Atom::num(2)),
            Atom::num(4),
            Atom::num(16),
        ),
        (
            chain(slot(0), slot(2), [&forth, &forth]),
            t(0, 1) * t(1, 2),
            t(0, 1) * t(2, 1),
        ),
        (
            chain(slot(0), slot(2), [&forth, &back]),
            t(0, 1) * t(2, 1),
            t(0, 1) * t(1, 2),
        ),
        (
            chain(slot(0), slot(2), [&back, &forth]),
            t(1, 0) * t(1, 2),
            t(0, 1) * t(1, 2),
        ),
        (
            chain(slot(2), slot(0), [&forth, &forth]),
            t(2, 1) * t(1, 0),
            t(0, 1) * t(1, 2),
        ),
        (
            chain(slot(0), slot(0), [&forth, &back]),
            t(0, 1).pow(Atom::num(2)),
            t(0, 1) * t(1, 0),
        ),
        (
            chain(p.clone(), slot(2), [&forth, &forth]),
            p_at(0) * t(0, 1) * t(1, 2),
            p_at(0) * t(1, 0) * t(1, 2),
        ),
        (
            SPENSO_TAG.chain(&p, &q, [&link]),
            p_at(0) * q_at(0),
            p_at(0) * p_at(0),
        ),
        (chain(slot(0), slot(2), [&link, &forth]), t(0, 2), t(2, 0)),
        (
            chain(p.clone(), p, [&forth, &back]),
            p_at(0) * t(0, 1) * t(2, 1) * p_at(2),
            p_at(0) * t(0, 1) * t(1, 2) * p_at(2),
        ),
        (
            SPENSO_TAG.trace(&space, [spenso::cyclic!(forth.clone(), forth.clone())]),
            t(0, 1) * t(1, 0),
            t(0, 1).pow(Atom::num(2)),
        ),
        (
            SPENSO_TAG.trace(&space, [spenso::cyclic!(forth.clone())]),
            t(0, 0),
            t(0, 0) * t(1, 1),
        ),
        (
            SPENSO_TAG.trace(&space, [forth.clone()]),
            t(0, 0),
            t(0, 0) * t(1, 1),
        ),
        (
            t(0, 0).pow(Atom::num(2)) * a(0),
            t(0, 0) * t(1, 1) * a(0),
            t(0, 0) * a(0),
        ),
        (
            Atom::var(heads.hat).pow(Atom::num(2)),
            Atom::num(9),
            Atom::var(heads.hat) * 2,
        ),
        (
            Atom::var(heads.full),
            Atom::var(heads.hat) + 4,
            Atom::var(heads.hat).pow(Atom::num(2)),
        ),
    ];
    for (i, (text, right, wrong)) in texts.iter().enumerate() {
        let [found, right, wrong] =
            [text, right, wrong].map(|value| read(value).map(Result::unwrap));
        assert_eq!(found, right, "text {i} by hand");
        assert!(
            (0..2).all(|k| found[k] != wrong[k]),
            "text {i}: the wrong value is not seen"
        );
    }
    for text in [
        v(0, x) * v(1, x) * v(2, x),
        v(0, x).pow(Atom::num(2)) * v(1, x).pow(Atom::num(2)),
        v(0, x).pow(Atom::num(2)) * v(1, x),
        v(0, x) + v(1, y),
        v(0, x).pow(Atom::num(3)),
        Atom::var(heads.names[0]),
        chain(
            slot(0),
            Minkowski {}.to_symbolic([Atom::num(4), Atom::var(heads.names[2])]),
            [&forth, &forth],
        ),
        chain(slot(0), slot(2), [&forth, &t(3, 4)]),
        chain(slot(0), slot(2), [&forth, &forth]) * v(0, x) * p_at(0) * p_at(0),
        t(0, 0).pow(Atom::num(2)) * p_at(0) * a(0),
        v(0, x).pow(Atom::num(-1)) * v(1, x).pow(Atom::num(-1)),
    ] {
        assert!(
            read(&text).iter().all(Result::is_err),
            "read without a question: {text}"
        );
    }
    // the metric is + - - - in 4 and - - - in dh
    let trace = |space: Space| read(&writer.factor(&Factor::Metric((x, space), (x, space))));
    for (space, value) in [(Four, 4), (Full, 7), (Hat, 3)] {
        assert!(
            trace(space)
                .into_iter()
                .all(|found| found == Ok(Dense::number(value)))
        );
    }
}
