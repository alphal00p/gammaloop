//! Rewriting below a power.
//!
//! `X^n` with indices summed inside `X` is a product of `n` sums. A rewriting that enters the base once and puts a new
//! summed index there gives one name to all copies: `X^2 = X(a) X(a)` with `X(a) = A(x, a) B(x)` becomes
//! `A(x, a)^2 B(x)^2`, which is another expression. [`rewrite_copies`] rewrites every copy apart. As soon as the copies
//! are different texts they are factors of one product, so the indices summed inside each of them get names of their
//! own as well.

use std::collections::{HashMap, HashSet};

use spenso::{network::tags::SPENSO_TAG, structure::abstract_index::AIND_SYMBOLS};
use symbolica::atom::{
    Atom, AtomCore, AtomView, FunctionBuilder, PowView, Symbol, representation::FunView,
};

use crate::tensor::inference::TensorInferenceError;

/// An index: a slot's representation, dimension and label.
type Index<'a> = (Symbol, AtomView<'a>, AtomView<'a>);

fn index(view: AtomView<'_>) -> Option<Index<'_>> {
    match view {
        AtomView::Fun(f)
            if f.get_nargs() == 2 && f.get_symbol().has_tag(&SPENSO_TAG.representation) =>
        {
            // a component marker is no summed index
            (!matches!(f.get(1), AtomView::Fun(label)
                if [AIND_SYMBOLS.cind, AIND_SYMBOLS.find].contains(&label.get_symbol())))
            .then(|| (f.get_symbol(), f.get(0), f.get(1)))
        }
        _ => None,
    }
}

/// Whether the arguments of `function` are data of a scalar: a slot there is no port, and its label stays as it is.
fn is_metadata(function: FunView<'_>) -> bool {
    SPENSO_TAG.is_scalar_metadata(function.get_symbol())
}

/// How many copies of its base a power stands for; two if the exponent is no number.
fn copies(exponent: AtomView<'_>) -> usize {
    i64::try_from(exponent).map_or(2, i64::unsigned_abs) as usize
}

/// How often each index stands in the product that `view` is a factor of: a sum counts with its open indices, a power
/// with those of its base, for every copy.
fn count<'a>(view: AtomView<'a>, times: &mut HashMap<Index<'a>, usize>) {
    if let Some(index) = index(view) {
        *times.entry(index).or_default() += 1;
        return;
    }
    match view {
        AtomView::Fun(f) if is_metadata(f) => {}
        AtomView::Fun(f) => f.iter().for_each(|part| count(part, times)),
        AtomView::Mul(product) => product.iter().for_each(|part| count(part, times)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            for index in open(base) {
                *times.entry(index).or_default() += copies(exponent);
            }
        }
        AtomView::Add(sum) => {
            for index in sum.iter().flat_map(open).collect::<HashSet<_>>() {
                *times.entry(index).or_default() += 1;
            }
        }
        _ => {}
    }
}

/// How often each index stands at most in one term of the expanded product that `view` is a factor of, itself `copies`
/// times there.
fn count_expanded<'a>(view: AtomView<'a>, copies: usize, times: &mut HashMap<Index<'a>, usize>) {
    if let Some(index) = index(view) {
        *times.entry(index).or_default() += copies;
        return;
    }
    match view {
        AtomView::Fun(f) if is_metadata(f) => {}
        AtomView::Fun(f) => f
            .iter()
            .for_each(|part| count_expanded(part, copies, times)),
        AtomView::Mul(product) => product
            .iter()
            .for_each(|part| count_expanded(part, copies, times)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            count_expanded(base, copies * self::copies(exponent), times);
        }
        AtomView::Add(sum) => {
            let mut most: HashMap<Index<'a>, usize> = HashMap::new();
            for term in sum.iter() {
                let mut own = HashMap::new();
                count_expanded(term, copies, &mut own);
                for (index, n) in own {
                    let known = most.entry(index).or_default();
                    *known = n.max(*known);
                }
            }
            for (index, n) in most {
                *times.entry(index).or_default() += n;
            }
        }
        _ => {}
    }
}

/// The slot of an index that stands more than twice in one term of `value` multiplied out, `(p(x) q(x) + c)^2` or
/// `(p(x) q(x) + c) r(x) s(x)`: two sums over one name, which nothing tells apart in that term.
pub fn crowded_when_expanded(value: AtomView<'_>) -> Option<Atom> {
    let mut times = HashMap::new();
    count_expanded(value, 1, &mut times);
    first_slot(
        times
            .iter()
            .filter(|(_, n)| **n > 2)
            .map(|(index, _)| index),
    )
}

/// The first slot, the data of scalars set aside, that stands in the base of a power whose exponent is no natural
/// number. The base stays closed when the text is multiplied out, but a series writes all its powers.
pub fn in_a_denominator(value: AtomView<'_>) -> Option<Atom> {
    let mut found = Vec::new();
    value.visitor(&mut |part| {
        if let AtomView::Pow(power) = part {
            let (base, exponent) = power.get_base_exp();
            if !i64::try_from(exponent).is_ok_and(|n| n >= 0) {
                collect_indices(base, false, &mut found);
            }
        }
        !matches!(part, AtomView::Fun(f) if is_metadata(f))
    });
    first_slot(found.iter())
}

/// The labels that stand in two dimensions of one representation in one term of `value` multiplied out, as their two
/// slots: `p(mink(4, x)) q(mink(dh, x))`. The rules that pair by the label alone take the two indices for one. In two
/// terms of a sum an open label may stand in two dimensions.
pub fn in_two_dimensions(value: AtomView<'_>) -> Vec<(Atom, Atom)> {
    let mut found = HashSet::new();
    dimensions(value, &mut found);
    let mut found: Vec<_> = found.into_iter().collect();
    found.sort_unstable();
    let slot = |(representation, dimension, label): Index<'_>| {
        FunctionBuilder::new(representation)
            .add_arg(dimension)
            .add_arg(label)
            .finish()
    };
    found
        .into_iter()
        .map(|(one, other)| (slot(one), slot(other)))
        .collect()
}

/// The indices of `view`; into `found`, the pairs with one label that stand beside each other in it.
fn dimensions<'a>(
    view: AtomView<'a>,
    found: &mut HashSet<(Index<'a>, Index<'a>)>,
) -> HashSet<Index<'a>> {
    if let Some(index) = index(view) {
        return HashSet::from([index]);
    }
    let parts: Vec<_> = match view {
        AtomView::Fun(f) if !is_metadata(f) => f.iter().collect(),
        AtomView::Mul(product) => product.iter().collect(),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            vec![base; copies(exponent).min(2)]
        }
        AtomView::Add(sum) => {
            return sum
                .iter()
                .flat_map(|term| dimensions(term, found))
                .collect();
        }
        _ => Vec::new(),
    };
    let mut known: HashSet<Index<'a>> = HashSet::new();
    for part in parts {
        let own = dimensions(part, found);
        for one in &own {
            for other in &known {
                if one.0 == other.0 && one.2 == other.2 && one.1 != other.1 {
                    found.insert(((*one).min(*other), (*one).max(*other)));
                }
            }
        }
        known.extend(own);
    }
    known
}

/// The first label that is open in the dimension `full` and in another one of the same representation, in one term of
/// `value` or in one copy of the base of a power: `p(mink(d, x)) q(mink(4, x))`, as its two slots. Nothing says whether it
/// is one index or two, and the copies of `(p(mink(d, x)) q(mink(4, x)) + ..)^2` would close it in each dimension. A pair in
/// each of two dimensions is right, and so is an open index of the one beside a pair of the other.
pub fn open_in_two_dimensions(value: AtomView<'_>, full: AtomView<'_>) -> Option<(Atom, Atom)> {
    // term by term: a label may stand in one dimension in one term and in another one in the next
    if let AtomView::Add(sum) = value {
        return sum
            .iter()
            .find_map(|term| open_in_two_dimensions(term, full));
    }
    let mut dimensions: HashMap<(Symbol, AtomView<'_>), Vec<AtomView<'_>>> = HashMap::new();
    value.visitor(&mut |part| {
        if let Some((representation, dimension, label)) = index(part) {
            let known = dimensions.entry((representation, label)).or_default();
            if !known.contains(&dimension) {
                known.push(dimension);
            }
            return false;
        }
        !matches!(part, AtomView::Fun(f) if is_metadata(f))
    });
    let mut pairs: Vec<[Index<'_>; 2]> = Vec::new();
    for ((representation, label), known) in dimensions {
        if known.contains(&full) {
            for other in known.into_iter().filter(|other| *other != full) {
                pairs.push([
                    (representation, full, label),
                    (representation, other, label),
                ]);
            }
        }
    }
    pairs.sort_unstable();
    let slot = |(representation, dimension, label): Index<'_>| {
        FunctionBuilder::new(representation)
            .add_arg(dimension)
            .add_arg(label)
            .finish()
    };
    pairs.into_iter().find_map(|pair| {
        let mut in_a_copy = false;
        let in_a_term = open_ways(value, &pair, &mut in_a_copy).contains(&[true; 2]);
        (in_a_copy || in_a_term).then(|| (slot(pair[0]), slot(pair[1])))
    })
}

/// Which of the two indices `pair` are open in a term of `view` multiplied out, one entry for each way in which that
/// happens; `in_a_copy` becomes true if both are open in the base of a power.
fn open_ways(
    view: AtomView<'_>,
    pair: &[Index<'_>; 2],
    in_a_copy: &mut bool,
) -> HashSet<[bool; 2]> {
    if let Some(index) = index(view) {
        return HashSet::from([[pair[0] == index, pair[1] == index]]);
    }
    let factors: Vec<HashSet<[bool; 2]>> = match view {
        AtomView::Fun(f) if !is_metadata(f) => f
            .iter()
            .map(|part| open_ways(part, pair, in_a_copy))
            .collect(),
        AtomView::Mul(product) => product
            .iter()
            .map(|part| open_ways(part, pair, in_a_copy))
            .collect(),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let base = open_ways(base, pair, in_a_copy);
            *in_a_copy |= base.contains(&[true; 2]);
            // two copies more than two or three open and close the same indices
            let n = copies(exponent);
            vec![base; n.min(2 + n % 2)]
        }
        AtomView::Add(sum) => {
            return sum
                .iter()
                .flat_map(|term| open_ways(term, pair, in_a_copy))
                .collect();
        }
        _ => Vec::new(),
    };
    let nothing = HashSet::from([[false; 2]]);
    factors.iter().fold(nothing, |ways, factor| {
        ways.iter()
            .flat_map(|[a, b]| factor.iter().map(move |[c, d]| [a ^ c, b ^ d]))
            .collect()
    })
}

fn first_slot<'a>(indices: impl Iterator<Item = &'a Index<'a>>) -> Option<Atom> {
    indices.min().map(|(representation, dimension, label)| {
        FunctionBuilder::new(*representation)
            .add_arg(*dimension)
            .add_arg(*label)
            .finish()
    })
}

/// The indices of `view` that are open there, that is, stand an odd number of times in one of its products, the copies
/// of a power counted.
fn open(view: AtomView<'_>) -> HashSet<Index<'_>> {
    let mut times = HashMap::new();
    count(view, &mut times);
    times
        .into_iter()
        .filter_map(|(index, n)| (n % 2 == 1).then_some(index))
        .collect()
}

/// The indices that are open in a term of `view`, as representation, dimension and label.
pub fn open_indices(view: AtomView<'_>) -> Vec<(Symbol, Atom, Atom)> {
    let mut found: Vec<_> = open(view).into_iter().collect();
    found.sort_unstable();
    let owned = |(representation, dimension, label): Index<'_>| {
        (representation, dimension.to_owned(), label.to_owned())
    };
    found.into_iter().map(owned).collect()
}

/// The slots of the indices that are open in a term of `view`.
pub(crate) fn open_slots(view: AtomView<'_>) -> Vec<Atom> {
    open_indices(view)
        .into_iter()
        .map(|(representation, dimension, label)| {
            FunctionBuilder::new(representation)
                .add_arg(dimension)
                .add_arg(label)
                .finish()
        })
        .collect()
}

/// Whether the index `slot` is open in `view`.
pub(crate) fn is_open(view: AtomView<'_>, slot: AtomView<'_>) -> bool {
    index(slot).is_some_and(|slot| open(view).contains(&slot))
}

/// Every index that stands anywhere in `view`, the data of scalars included, in the order of its first place.
fn indices<'a>(view: AtomView<'a>, found: &mut Vec<Index<'a>>) {
    collect_indices(view, true, found);
}

fn collect_indices<'a>(view: AtomView<'a>, metadata: bool, found: &mut Vec<Index<'a>>) {
    if let Some(index) = index(view) {
        if !found.contains(&index) {
            found.push(index);
        }
        return;
    }
    match view {
        AtomView::Fun(f) if !metadata && is_metadata(f) => {}
        AtomView::Fun(f) => f
            .iter()
            .for_each(|part| collect_indices(part, metadata, found)),
        AtomView::Mul(product) => product
            .iter()
            .for_each(|part| collect_indices(part, metadata, found)),
        AtomView::Add(sum) => sum
            .iter()
            .for_each(|part| collect_indices(part, metadata, found)),
        AtomView::Pow(power) => collect_indices(power.get_base_exp().0, metadata, found),
        AtomView::Num(_) | AtomView::Var(_) => {}
    }
}

/// The indices summed inside `base`, at any depth.
fn summed(base: AtomView<'_>) -> Vec<Index<'_>> {
    let open = open(base);
    let mut summed = Vec::new();
    collect_indices(base, false, &mut summed);
    summed.retain(|index| !open.contains(index));
    summed
}

/// The power `base^n`, `|n| >= 2`, with `rewrite` applied to every copy of its base, or `None` for another exponent.
/// If the copies come out as the same text, no new index stands in them, and without an index summed in it the result is
/// the power of that text. With one it is not: the text can be a product now, `4 g(m, r) tr(.. m ..)`, and the square of
/// a product is `g(m, r)^2 tr(.. m ..)^2`, so the copies get names of their own then too.
///
/// Which indices are summed is read behind `rewrite`, not before: a full index that it splits keeps its label in the
/// barred and in the hatted space, and is another index there.
pub fn rewrite_copies(
    power: PowView<'_>,
    fresh: &dyn Fn() -> Atom,
    rewrite: &mut dyn FnMut(AtomView<'_>) -> Atom,
) -> Option<Atom> {
    let (base, exponent) = power.get_base_exp();
    let n = i64::try_from(exponent)
        .ok()
        .filter(|n| n.unsigned_abs() >= 2)?;
    let first = rewrite(base);
    if first.as_view() == base {
        return Some(first.pow(n));
    }
    let mut next = Some(rewrite(base));
    if next.as_ref() == Some(&first) && summed(first.as_view()).is_empty() {
        return Some(first.pow(n));
    }
    let mut product = first;
    for _ in 1..n.unsigned_abs() {
        let copy = next.take().unwrap_or_else(|| rewrite(base));
        let own = with_own_names(&copy, &product, fresh);
        product *= own;
    }
    Some(if n < 0 { product.pow(-1) } else { product })
}

/// `copy` with a new name for every index summed inside it whose label stands in `product` already.
fn with_own_names(copy: &Atom, product: &Atom, fresh: &dyn Fn() -> Atom) -> Atom {
    let mut standing = Vec::new();
    indices(product.as_view(), &mut standing);
    let standing: HashSet<_> = standing.iter().map(|index| (index.0, index.2)).collect();
    let mut inside = summed(copy.as_view());
    inside.retain(|index| standing.contains(&(index.0, index.2)));
    if inside.is_empty() {
        return copy.clone();
    }
    let names: Vec<Atom> = inside.iter().map(|_| fresh()).collect();
    copy.replace_map(|part, _, out| {
        if let AtomView::Fun(function) = part
            && is_metadata(function)
        {
            // the data of a scalar keep their labels, and nothing below is visited
            **out = part.to_owned();
        } else if let Some(index) = index(part)
            && let Some(place) = inside.iter().position(|known| *known == index)
        {
            **out = FunctionBuilder::new(index.0)
                .add_arg(index.1)
                .add_arg(&names[place])
                .finish();
        }
    })
}

/// The factors of a product, each with names of its own: an index summed inside one factor whose label stands in another
/// factor gets a new name, and a power `n >= 2` with an index summed in its base becomes its copies. Then the product may
/// be multiplied out. `None` if every factor has its own names already.
///
/// `(A(x) B(x) + C) D(x) E(x)` is a product of two sums over one name. Multiplied out as it stands, `x` stands four times
/// in one term, and nothing tells the two sums apart any more.
pub fn apart(factors: &[AtomView<'_>], fresh: &dyn Fn() -> Atom) -> Option<Vec<Atom>> {
    let mut changed = false;
    let mut own: Vec<Atom> = Vec::with_capacity(factors.len());
    for factor in factors {
        if let AtomView::Pow(power) = factor
            && let (base, exponent) = power.get_base_exp()
            && let Ok(n) = usize::try_from(i64::try_from(exponent).unwrap_or(1))
            && n >= 2
            && !summed(base).is_empty()
        {
            own.extend(std::iter::repeat_n(base.to_owned(), n));
            changed = true;
        } else {
            own.push(factor.to_owned());
        }
    }
    for at in 0..own.len() {
        if !matches!(own[at].as_view(), AtomView::Fun(_))
            && !is_denominator(own[at].as_view())
            && !summed(own[at].as_view()).is_empty()
        {
            let others = others(&own, at);
            let new = with_own_names(&own[at], &others, fresh);
            changed |= new != own[at];
            own[at] = new;
        }
    }
    changed.then_some(own)
}

/// The power `base^n`, `n >= 2`, as the product of its copies, each with its own names for the indices summed inside it.
/// `None` if none is: then the power may be written.
pub(crate) fn power_apart(base: AtomView<'_>, n: usize, fresh: &dyn Fn() -> Atom) -> Option<Atom> {
    (n >= 2 && !summed(base).is_empty()).then(|| {
        (1..n).fold(base.to_owned(), |product, _| {
            let own = with_own_names(&base.to_owned(), &product, fresh);
            product * own
        })
    })
}

/// The product of `factors`, in which an index summed inside one factor has a name that no other factor holds. `None` if
/// the names are apart as they are: then the factors may be multiplied.
///
/// Asked wherever a rewriting multiplies values that it made or stored one by one: in the product an index of one value
/// cannot be told from the same name in another.
pub(crate) fn product_apart(factors: &[AtomView<'_>], fresh: &dyn Fn() -> Atom) -> Option<Atom> {
    let inside: Vec<Vec<Index<'_>>> = factors
        .iter()
        .map(|factor| {
            if is_denominator(*factor) {
                Vec::new()
            } else {
                summed(*factor)
            }
        })
        .collect();
    let any = inside.iter().enumerate().any(|(at, summed)| {
        !summed.is_empty()
            && factors.iter().enumerate().any(|(place, other)| {
                let mut standing = Vec::new();
                if !is_denominator(*other) {
                    indices(*other, &mut standing);
                }
                place != at
                    && standing.iter().any(|index| {
                        summed
                            .iter()
                            .any(|own| (own.0, own.2) == (index.0, index.2))
                    })
            })
    });
    any.then(|| {
        let mut own: Vec<Atom> = factors.iter().map(|factor| factor.to_owned()).collect();
        for at in 0..own.len() {
            if !inside[at].is_empty() {
                own[at] = with_own_names(&own[at], &others(&own, at), fresh);
            }
        }
        Atom::mul_many(own)
    })
}

/// A power with a negative exponent. Nothing multiplies its base out with the factors beside it, so the names inside it
/// need not be apart from theirs; the steps that open a denominator ask for names themselves.
fn is_denominator(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Pow(power) if i64::try_from(power.get_base_exp().1).is_ok_and(|n| n < 0))
}

/// Whether any slot stands in `view`, the data of scalars set aside.
pub(crate) fn has_a_slot(view: AtomView<'_>) -> bool {
    let mut found = Vec::new();
    collect_indices(view, false, &mut found);
    !found.is_empty()
}

/// Whether an index is summed inside `view`, at any depth.
pub(crate) fn has_a_sum(view: AtomView<'_>) -> bool {
    !summed(view).is_empty()
}

/// Whether an index is summed in `view`, a pair of two factors included, and whether one is summed inside a bracket, that
/// is, in a sum that is a factor or an argument, or below a power: only there can two sums over one name come to stand in
/// one term.
pub fn sums(view: AtomView<'_>) -> (bool, bool) {
    let terms: Vec<_> = match view {
        AtomView::Add(sum) => sum.iter().collect(),
        term => vec![term],
    };
    let mut bracket = false;
    for term in terms {
        term.visitor(&mut |part| {
            bracket |= match part {
                AtomView::Add(_) => has_a_sum(part),
                AtomView::Pow(power) => has_a_sum(power.get_base_exp().0),
                _ => false,
            };
            !bracket && !matches!(part, AtomView::Fun(f) if is_metadata(f))
        });
    }
    (bracket || has_a_sum(view), bracket)
}

/// Whether an index is summed inside one function of `view`, `chain(.. gamma(m) .. gamma(m) ..)`. A pair of two factors,
/// `p(x) q(x)`, is none.
pub(crate) fn has_a_sum_in_a_function(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            found |= index(part).is_none() && !is_metadata(f) && has_a_sum(part);
        }
        !found && !matches!(part, AtomView::Fun(f) if is_metadata(f))
    });
    found
}

/// Whether `view` holds a power of a function with an index summed inside.
pub(crate) fn has_a_power_of_a_sum_in_a_function(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Pow(power) = part {
            found |= has_a_sum_in_a_function(power.get_base_exp().0);
        }
        !found && !matches!(part, AtomView::Fun(f) if is_metadata(f))
    });
    found
}

/// Every factor but the one at `at`, in one text in which each of them still stands (a product would put equal ones
/// together, which changes no name).
fn others(factors: &[Atom], at: usize) -> Atom {
    factors
        .iter()
        .enumerate()
        .filter(|(place, _)| *place != at)
        .fold(Atom::one(), |product, (_, factor)| product * factor)
}

/// Whether an index summed inside a sum or a power among `factors` has its label in another factor too.
fn share_a_name(factors: &[Atom]) -> bool {
    let inside: Vec<_> = factors
        .iter()
        .enumerate()
        .filter(|(_, factor)| matches!(factor.as_view(), AtomView::Add(_) | AtomView::Pow(_)))
        .filter(|(_, factor)| !is_denominator(factor.as_view()))
        .map(|(at, factor)| (at, summed(factor.as_view())))
        .filter(|(_, inside)| !inside.is_empty())
        .collect();
    !inside.is_empty()
        && factors.iter().enumerate().any(|(other, factor)| {
            let mut standing = Vec::new();
            if !is_denominator(factor.as_view()) {
                indices(factor.as_view(), &mut standing);
            }
            inside.iter().any(|(at, inside)| {
                *at != other
                    && standing
                        .iter()
                        .any(|here| inside.iter().any(|own| (own.0, own.2) == (here.0, here.2)))
            })
        })
}

/// `value` with a name of its own for every sum over an index, wherever a rule can multiply it out:
/// - in a product, an index summed inside one factor whose label stands in another factor ([`apart`]);
/// - the square of an open sum with an index summed inside, `(s(m) p(x) q(x) + b(m))^2`, becomes the product of its two
///   copies. The parser of the networks writes it as two factors with one name, and the collector then takes
///   `p(x)^2 q(x)^2` for the square of `p.q`. Here the text gets its names before it is parsed.
///
/// Any other power stays one. `None` if nothing had to be renamed.
pub fn separated(value: AtomView<'_>, fresh: &dyn Fn() -> Atom) -> Option<Atom> {
    let mut changed = false;
    let mut part = |part: AtomView<'_>| {
        separated(part, fresh).map_or_else(
            || part.to_owned(),
            |new| {
                changed = true;
                new
            },
        )
    };
    let new = match value {
        AtomView::Add(sum) => Atom::add_many(sum.iter().map(&mut part).collect::<Vec<_>>()),
        AtomView::Mul(product) => {
            let mut factors: Vec<Atom> = Vec::with_capacity(product.get_nargs());
            for factor in product.iter().map(&mut part) {
                match factor.as_view() {
                    // the copies of a square
                    AtomView::Mul(copies) => {
                        factors.extend(copies.iter().map(|one| one.to_owned()))
                    }
                    _ => factors.push(factor),
                }
            }
            if share_a_name(&factors) {
                changed = true;
                for at in 0..factors.len() {
                    if matches!(factors[at].as_view(), AtomView::Add(_) | AtomView::Pow(_))
                        && !is_denominator(factors[at].as_view())
                    {
                        factors[at] = with_own_names(&factors[at], &others(&factors, at), fresh);
                    }
                }
            }
            factors
                .into_iter()
                .fold(Atom::one(), |product, factor| product * factor)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let base = part(base);
            let two_copies = i64::try_from(exponent) == Ok(2)
                && matches!(base.as_view(), AtomView::Add(_))
                && !open(base.as_view()).is_empty()
                && !summed(base.as_view()).is_empty();
            if two_copies {
                changed = true;
                let second = with_own_names(&base, &base, fresh);
                base * second
            } else {
                base.pow(exponent)
            }
        }
        _ => return None,
    };
    changed.then_some(new)
}

/// Refuses a text in which an index stands more than twice in one product ([`crowded`]). The finding also goes to the
/// watch of the graph, if there is one, so that a caller which turns the error into another route cannot lose it.
pub(crate) fn refuse_crowded(
    value: AtomView<'_>,
    step: &'static str,
) -> Result<(), TensorInferenceError> {
    crowded(value).map_or(Ok(()), |(slot, times)| {
        crate::index_watch::report(step, value, Some((slot.clone(), times as u64)));
        Err(TensorInferenceError::OneNameForTwoSums {
            slot: slot.to_canonical_string(),
            times,
            step,
        })
    })
}

/// An index that stands more than twice in one product of `value`, and how often: a sum among the factors counts with its
/// open indices, a power with those of its base, for every copy. Such a text has no meaning: nothing says which two of the
/// places are one sum.
pub fn crowded(value: AtomView<'_>) -> Option<(Atom, usize)> {
    fn inside(view: AtomView<'_>) -> Option<(Atom, usize)> {
        if index(view).is_some() {
            return None;
        }
        match view {
            AtomView::Add(_) => crowded(view),
            AtomView::Pow(power) => crowded(power.get_base_exp().0),
            AtomView::Fun(f) => f.iter().find_map(inside),
            AtomView::Mul(product) => product.iter().find_map(inside),
            _ => None,
        }
    }
    if let AtomView::Add(sum) = value {
        return sum.iter().find_map(crowded);
    }
    let mut times = HashMap::new();
    count(value, &mut times);
    times
        .iter()
        .filter(|(_, times)| **times > 2)
        .min()
        .map(|((representation, dimension, label), times)| {
            let slot = FunctionBuilder::new(*representation)
                .add_arg(*dimension)
                .add_arg(*label)
                .finish();
            (slot, *times)
        })
        .or_else(|| inside(value))
}

#[cfg(test)]
mod tests {
    use std::cell::Cell;

    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::{function, symbol};

    use super::*;

    fn slot(label: &Atom) -> Atom {
        Minkowski {}.new_rep(4).to_symbolic([label.clone()])
    }

    fn name(n: i64) -> Atom {
        function!(symbol!("copies_tests::x"), n)
    }

    fn vector(head: &str, label: &Atom) -> Atom {
        FunctionBuilder::new(symbol!(format!("copies_tests::{head}")))
            .add_arg(slot(label))
            .finish()
    }

    /// `f(b)` becomes `f(new) q(new)`.
    fn opened(power: &Atom) -> Option<Atom> {
        let next = Cell::new(100);
        let fresh = || {
            next.set(next.get() + 1);
            name(next.get())
        };
        let AtomView::Pow(power) = power.as_view() else {
            panic!("a power")
        };
        let f = symbol!("copies_tests::f");
        rewrite_copies(power, &fresh, &mut |base| {
            base.replace_map(|part, _, out| {
                if matches!(part, AtomView::Fun(g) if g.get_symbol() == f) {
                    let own = fresh();
                    **out = vector("p", &own) * vector("q", &own);
                }
            })
        })
    }

    /// Every copy has its own names: those that the rewriting puts in, and those that were summed inside the base. The
    /// open index of the base joins the copies and stays.
    #[test]
    fn every_copy_is_rewritten_with_its_own_names() {
        crate::test_support::test_initialize();
        let closed = function!(symbol!("copies_tests::f"), 1);
        let term = |n: i64| vector("p", &name(n)) * vector("q", &name(n));
        assert_eq!(opened(&closed.pow(2)), Some(term(101) * term(102)));
        assert_eq!(
            opened(&closed.pow(3)),
            Some(term(101) * term(102) * term(103))
        );
        assert_eq!(
            opened(&closed.pow(-2)),
            Some((term(101) * term(102)).pow(-1))
        );
        assert_eq!(opened(&closed.pow(-1)), None);

        let inner = |n: i64| vector("r", &name(n)) * vector("s", &name(n));
        let outer = vector("v", &name(7));
        let base = &closed + inner(1);
        let product = opened(&(base.pow(2))).unwrap();
        // 101 and 102 come from the two copies, 103 is the second copy's name for the index summed in the base
        let expected = (term(101) + inner(1)) * (term(102) + inner(103));
        assert_eq!(product, expected);
        let open = opened(&(&closed + &outer).pow(2)).unwrap();
        assert_eq!(open, (term(101) + &outer) * (term(102) + &outer));
    }

    /// Nothing new in the copies: the power stays one.
    #[test]
    fn equal_copies_stay_a_power() {
        crate::test_support::test_initialize();
        let base = vector("p", &name(1)) + vector("q", &name(1));
        assert_eq!(opened(&base.pow(2)), Some(base.pow(2)));
    }

    /// `f(3) tr(1, 1)` becomes the product `p(1) q(1)`, the same text in both copies: no power of that product.
    #[test]
    fn equal_copies_that_become_a_product_have_their_own_names() {
        crate::test_support::test_initialize();
        let word = function!(symbol!("copies_tests::w"), slot(&name(1)), slot(&name(1)));
        let square = word.pow(2);
        let AtomView::Pow(power) = square.as_view() else {
            panic!("a power")
        };
        let next = Cell::new(100);
        let fresh = || {
            next.set(next.get() + 1);
            name(next.get())
        };
        let term = |n: i64| vector("p", &name(n)) * vector("q", &name(n));
        let copies = rewrite_copies(power, &fresh, &mut |_| term(1));
        assert_eq!(copies, Some(term(1) * term(101)));
        assert_ne!(copies, Some(term(1).pow(2)));
    }

    /// A full index summed inside the base that the rewriting splits: the label stays and
    /// the dimension is another one. Each copy has names of its own all the same. The full index beside it that is open
    /// in the base joins the copies and stays, also with the label of the summed one in another space.
    #[test]
    fn an_index_that_changes_its_space_has_its_own_name_in_every_copy() {
        crate::test_support::test_initialize();
        let full = Atom::var(symbol!("copies_tests::d"));
        let hat = Atom::var(symbol!("copies_tests::dh"));
        let at = |head: &str, dimension: &Atom, n: i64| {
            let slot = Minkowski {}.to_symbolic([dimension.clone(), name(n)]);
            FunctionBuilder::new(symbol!(format!("copies_tests::{head}")))
                .add_arg(slot)
                .finish()
        };
        let four = Atom::num(4);
        let split = |bar: i64, hatted: i64| {
            at("p", &four, bar) * at("q", &four, bar)
                + at("p", &hat, hatted) * at("q", &hat, hatted)
        };
        for open in [at("v", &full, 2), at("v", &full, 1) * at("v", &four, 3)] {
            let base = function!(
                symbol!("copies_tests::w"),
                at("p", &full, 1),
                at("q", &full, 1)
            );
            let square = (&base * &open + at("u", &full, 2)).pow(2);
            let AtomView::Pow(power) = square.as_view() else {
                panic!("a power")
            };
            let next = Cell::new(100);
            let fresh = || {
                next.set(next.get() + 1);
                name(next.get())
            };
            let copies = rewrite_copies(power, &fresh, &mut |text| {
                text.replace_map(|part, _, out| {
                    if part == base.as_view() {
                        **out = split(1, 1);
                    }
                })
            });
            let copy = |inner: Atom| inner * &open + at("u", &full, 2);
            let expected =
                [split(101, 102), split(102, 101)].map(|second| copy(split(1, 1)) * copy(second));
            assert!(expected.contains(copies.as_ref().unwrap()), "{copies:?}");
        }
    }

    /// The third fault: a name bound in a sum stands beside it, in a second sum, or in the copies of a power. What needs
    /// no new name stays as it is.
    #[test]
    fn the_factors_of_a_product_have_their_own_names() {
        crate::test_support::test_initialize();
        let v = |head: &str, n: i64| vector(head, &name(n));
        let sum = |n: i64| v("p", n) * v("q", n) + function!(symbol!("copies_tests::c"));
        let run = |factors: &[Atom]| {
            let next = Cell::new(100);
            let fresh = || {
                next.set(next.get() + 1);
                name(next.get())
            };
            let views: Vec<_> = factors.iter().map(Atom::as_view).collect();
            apart(&views, &fresh)
        };
        let beside = [sum(1), v("r", 1), v("s", 1)];
        assert_eq!(run(&beside), Some(vec![sum(101), v("r", 1), v("s", 1)]));
        assert_eq!(
            run(&[sum(1), sum(1) + v("r", 5) * v("s", 5)]).unwrap()[0],
            sum(101)
        );
        assert_eq!(run(&[sum(1).pow(2)]), Some(vec![sum(101), sum(1)]));
        assert_eq!(run(&[sum(1), v("r", 2), v("s", 2)]), None);
        assert_eq!(run(&[(v("p", 1) + v("q", 1)).pow(2), v("r", 2)]), None);

        let next = Cell::new(100);
        let fresh = || {
            next.set(next.get() + 1);
            name(next.get())
        };
        let text = sum(1) * v("r", 1) * v("s", 1);
        let separate = separated(text.as_view(), &fresh).unwrap();
        assert_eq!(separate, sum(101) * v("r", 1) * v("s", 1));
        assert_eq!(separated(separate.as_view(), &fresh), None);
        // a closed sum keeps its names to itself below its power; an open one does not, the parser writes two factors
        assert_eq!(separated(sum(1).pow(2).as_view(), &fresh), None);
        let open = v("a", 7) * v("p", 1) * v("q", 1) + v("b", 7);
        let copies = separated(open.pow(2).as_view(), &fresh).unwrap();
        let own = |n: i64| v("a", 7) * v("p", n) * v("q", n) + v("b", 7);
        assert_eq!(copies, own(1) * own(102));
        assert_eq!(separated(copies.as_view(), &fresh), None);
        let plain = (v("a", 7) + v("b", 7)).pow(2);
        assert_eq!(separated(plain.as_view(), &fresh), None);
    }

    /// What two sums with one name leave behind is refused; a sum that keeps its names to itself is not.
    #[test]
    fn an_index_that_stands_more_than_twice_is_found() {
        crate::test_support::test_initialize();
        let v = |head: &str, n: i64| vector(head, &name(n));
        let pair = |n: i64| v("p", n) * v("q", n);
        for (text, times) in [
            (pair(1).pow(2), Some(4)),
            (pair(1) * v("r", 1) * v("s", 1), Some(4)),
            (pair(1) * v("r", 1), Some(3)),
            (pair(1) * pair(2), None),
            (v("p", 1).pow(2), None),
            (
                (pair(1) + v("r", 2) * v("s", 2)) * v("r", 1) * v("s", 1),
                None,
            ),
            ((pair(1) + v("r", 2) * v("s", 2)).pow(2), None),
            (
                v("t", 7) * (v("u", 7) + v("w", 7) * pair(1).pow(2)),
                Some(4),
            ),
        ] {
            let found = crowded(text.as_view());
            assert_eq!(found.as_ref().map(|(_, times)| *times), times, "{text}");
            assert!(found.is_none_or(|(index, _)| index == slot(&name(1))));
        }
    }

    /// What multiplying out and a series do with a sum below a power, in a denominator, and beside its own name. The data
    /// of a scalar are no indices.
    #[test]
    fn a_sum_that_an_expansion_opens_is_found() {
        crate::test_support::test_initialize();
        let v = |head: &str, n: i64| vector(head, &name(n));
        let sum = |n: i64| v("p", n) * v("q", n) + function!(symbol!("copies_tests::c"));
        let scalar = |n: i64| {
            FunctionBuilder::new(symbol!("copies_tests::scalar"; Scalar))
                .add_arg(slot(&name(n)))
                .finish()
        };
        for (text, multiplied_out, series) in [
            (sum(1), false, false),
            (sum(1) * sum(2), false, false),
            (sum(1) * sum(1), true, false),
            (sum(1) * v("r", 1) * v("s", 1), true, false),
            (sum(1).pow(2) * v("r", 2), true, false),
            (
                v("a", 7) * (v("b", 7) + v("c", 7) * sum(1).pow(2)),
                true,
                false,
            ),
            (v("p", 1).pow(2), false, false),
            (sum(1).pow(-1), false, true),
            (
                v("r", 2) * v("s", 2) * (sum(1).pow(-1) + sum(3)),
                false,
                true,
            ),
            (scalar(1).pow(4) * scalar(1).pow(-1), false, false),
            ((scalar(1) + 1).pow(-2) * sum(1), false, false),
        ] {
            let found = crowded_when_expanded(text.as_view());
            assert_eq!(found.is_some(), multiplied_out, "{text}");
            assert!(found.is_none_or(|index| index == slot(&name(1))));
            let found = in_a_denominator(text.as_view());
            assert_eq!(found.is_some(), series, "{text}");
            assert!(found.is_none_or(|index| index == slot(&name(1))));
        }
    }

    /// One label in two dimensions of a term is found in a product, in the two copies of a power and in a factor beside
    /// a sum; two terms of a sum, and the data of a scalar, are no term.
    #[test]
    fn a_sum_inside_a_function_is_no_pair_of_factors() {
        crate::test_support::test_initialize();
        let word = symbol!("copies_tests::word");
        let (a, b) = (slot(&name(1)), slot(&name(2)));
        let inside = function!(word, &a, &b, &a);
        let pair = vector("p", &name(1)) * vector("q", &name(1));
        for (value, expected) in [
            (inside.clone(), true),
            (vector("p", &name(2)) * &inside + Atom::num(1), true),
            (pair.clone(), false),
            ((pair + Atom::num(1)).pow(2), false),
            (function!(word, &a, &b) * vector("p", &name(1)), false),
        ] {
            let found = has_a_sum_in_a_function(value.as_view());
            assert_eq!(found, expected, "{value}");
        }
    }

    #[test]
    fn a_label_in_two_dimensions_of_a_term_is_found() {
        crate::test_support::test_initialize();
        let hatted = Atom::var(symbol!("copies_tests::dh"));
        let v = |head: &str, dimension: &Atom, n: i64| {
            let slot = Minkowski {}.to_symbolic([dimension.clone(), name(n)]);
            function!(symbol!(format!("copies_tests::{head}")), slot)
        };
        let four = Atom::num(4);
        let bar = |head: &str, n: i64| v(head, &four, n);
        let hat = |head: &str, n: i64| v(head, &hatted, n);
        let scalar = FunctionBuilder::new(symbol!("copies_tests::scalar"; Scalar))
            .add_arg(slot(&name(1)))
            .finish();
        for (text, wrong) in [
            (bar("p", 1) * bar("q", 1) * hat("p", 2) * hat("q", 2), false),
            (bar("p", 1) + hat("p", 1), false),
            (bar("p", 1) * hat("q", 1), true),
            (bar("p", 1).pow(2) * hat("q", 1).pow(2), true),
            ((bar("p", 1) + hat("p", 1)).pow(2), true),
            ((bar("p", 1) + bar("q", 1)).pow(2), false),
            ((bar("p", 1) + hat("p", 1)) * bar("q", 1), true),
            (bar("r", 3) + bar("p", 1) * hat("q", 1), true),
            (scalar * hat("q", 1), false),
        ] {
            let found = in_two_dimensions(text.as_view());
            assert_eq!(found.len(), usize::from(wrong), "{text}");
        }
    }

    /// A label that is open in `d` and in another dimension is found in one term, in one copy of the base of a power, and
    /// in the product of two copies. A pair in each of two dimensions is right, inside a base too, and so is an open index
    /// beside a pair of the other dimension; two terms of a sum are no product.
    /// The reader alone: the test passes too if nobody calls it.
    #[test]
    fn a_label_open_in_two_dimensions_is_found() {
        crate::test_support::test_initialize();
        let full = Atom::var(symbol!("copies_tests::d"));
        let hatted = Atom::var(symbol!("copies_tests::dh"));
        let four = Atom::num(4);
        let at = |dimension: &Atom| Minkowski {}.to_symbolic([dimension.clone(), name(1)]);
        let v = |head: &str, dimension: &Atom| {
            function!(symbol!(format!("copies_tests::{head}")), at(dimension))
        };
        let d = |head: &str| v(head, &full);
        let bar = |head: &str| v(head, &four);
        let hat = |head: &str| v(head, &hatted);
        let c = Atom::var(symbol!("copies_tests::c"));
        let scalar = FunctionBuilder::new(symbol!("copies_tests::scalar"; Scalar))
            .add_arg(at(&full))
            .finish();
        for (text, part) in [
            (d("p") * d("q") * bar("r") * bar("s"), None),
            ((d("p") * d("q") * bar("r") * bar("s") + &c).pow(2), None),
            (d("p") * bar("r") * bar("s"), None),
            (d("p").pow(2) * bar("q").pow(2), None),
            (&c * (d("p") + bar("p")), None),
            (
                d("p") * (d("q") * bar("r") + d("s") * bar("t")) * bar("u"),
                None,
            ),
            (scalar * bar("q"), None),
            (d("p") * bar("q"), Some(&four)),
            (d("p") * hat("q"), Some(&hatted)),
            (&c + d("p") * bar("q"), Some(&four)),
            ((d("p") * bar("q") + d("r") * bar("s")).pow(2), Some(&four)),
            ((d("p") * hat("q") + &c).pow(2), Some(&hatted)),
            // the product of the first term of one copy with the second term of the other
            ((d("p") + bar("p")).pow(2), Some(&four)),
        ] {
            let found = open_in_two_dimensions(text.as_view(), full.as_view());
            assert_eq!(found, part.map(|part| (at(&full), at(part))), "{text}");
        }
        // the question is for a label in `d`: 4 with `dh` is what `in_two_dimensions` finds
        let text = bar("p") * hat("q");
        assert_eq!(open_in_two_dimensions(text.as_view(), full.as_view()), None);
    }
}
