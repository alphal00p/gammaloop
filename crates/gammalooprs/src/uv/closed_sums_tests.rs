//! A closed sum with a name inside, and the same name in another factor. `infer_indexed` does not count a name that a
//! closed sum, or the base of a power of one, sums by itself, so such a text passes. Seven kinds of texts go through the
//! three ways into the algebra and then through the Taylor step. Each value must be right before the series, after it, and
//! when the test multiplies the result out, or the text is refused by name; kinds 4 and 5 may not be refused. Kinds 2 and 3
//! write the scalar product in the data of `denom` with an index, which the engine does not do: it writes kind 4. The algebra
//! refuses them at its entrance, so what comes after it is tested on them through the other two ways only. The second test
//! asks the judge alone.

use std::{
    collections::BTreeMap,
    panic::{AssertUnwindSafe, catch_unwind},
};

use eyre::{Result, eyre};
use idenso::{
    CookMode, CookSettings,
    dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraSettings, ContractSettings, SymbolicTensor, inference::TensorInferenceError},
};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{BaseRepName, Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    function, symbol,
};

use crate::{
    initialisation::test_initialise,
    utils::GS,
    uv::{approx::local_4d, open_contractions_tests::direct},
};

/// Every sum gets a name of its own, and a text is asked in front of a series. With `false` a row must end as its fields
/// `predicted`, `meets` and `instead` say: a program that does neither.
const REPAIRED: bool = true;

/// `run` under a watch: a refusal that is kept for the end of a graph is seen here.
fn watched(run: impl FnOnce() -> Result<Atom>) -> Result<Atom> {
    let watch = crate::uv::index_guards::Watch::start("closed sums");
    let made = run()?;
    watch.finish()?;
    Ok(made)
}

/// The two spaces of the texts: 4 with the metric + - - -, and dh, for which two components with the metric - - stand in.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Space {
    Four,
    Hat,
}
use Space::{Four, Hat};

/// Four vectors, by the name of a tensor and by the number of a momentum: components in 4 and in dh. In 4: T.U = -3, P.Q = 4,
/// P.P = 7, Q.Q = -1, T.T = -12, U.U = 1, P.U = 4, T.Q = -1. In dh: T.U = -1, P.Q = -5, P.P = -5, Q.Q = -10, T.T = -5, U.U = -2.
const COMPONENTS: [(&str, i64, [i64; 4], [i64; 2]); 4] = [
    ("P", 3, [3, 1, 1, 0], [1, 2]),
    ("Q", 4, [2, 0, 2, 1], [3, 1]),
    ("T", 5, [1, 2, 0, 3], [2, -1]),
    ("U", 6, [2, 1, 1, 1], [1, 1]),
];

const TU: i64 = -3;

fn product(a: &End, b: &End) -> Option<Atom> {
    let of = |name: usize, space: Space| -> Vec<i64> {
        match space {
            Four => COMPONENTS[name].2.to_vec(),
            Hat => COMPONENTS[name].3.to_vec(),
        }
    };
    match (a, b) {
        (End::Vector(a, one), End::Vector(b, other)) if one == other => {
            let (a, b) = (of(*a, *one), of(*b, *one));
            let sign = |i: usize| if *one == Four && i == 0 { 1 } else { -1 };
            Some(n((0..a.len()).map(|i| sign(i) * a[i] * b[i]).sum()))
        }
        (End::Outer(a), End::Outer(b)) if a != b => Some(product_of_momenta()),
        _ => None,
    }
}

fn head(name: &str) -> Symbol {
    SPENSO_TAG.tensor_symbol(&format!("closed_sums_tests::{name}"))
}

fn dimension(space: Space) -> Atom {
    match space {
        Four => Atom::num(4),
        Hat => Atom::var(symbol!("UFO::dh")),
    }
}

fn slot(dimension: Atom, name: i64) -> Atom {
    Minkowski {}.to_symbolic([dimension, function!(GS.hedgeaind, name, 1)])
}

/// A tensor with one index: no momentum, so the engine keeps its name when it contracts.
fn on(name: &str, space: Space, index: i64) -> Atom {
    function!(head(name), slot(dimension(space), index))
}

fn pair(first: &str, second: &str, index: i64) -> Atom {
    on(first, Four, index) * on(second, Four, index)
}

/// The momentum with the components of `name`.
fn inner_momentum(name: &str, space: Space, index: i64) -> Atom {
    let number = COMPONENTS
        .iter()
        .find(|(own, ..)| *own == name)
        .map(|(_, number, ..)| *number);
    function!(
        GS.emr_mom,
        number.unwrap_or_default(),
        slot(dimension(space), index)
    )
}

/// An external momentum, 1 or 2, with the full index 9, the only index that joins the two sums.
fn momentum(number: i64) -> Atom {
    function!(GS.emr_mom, number, slot(Atom::var(GS.dim), 9))
}

/// The scalar product of the two external momenta, as the judge writes it.
fn product_of_momenta() -> Atom {
    var("p")
}

fn var(name: &str) -> Atom {
    Atom::var(match name {
        "s" => symbol!("closed_sums_tests::s"),
        "m" => symbol!("closed_sums_tests::m"),
        "p" => symbol!("closed_sums_tests::p"),
        "v" => symbol!("closed_sums_tests::v"),
        "w" => symbol!("closed_sums_tests::w"),
        _ => symbol!("closed_sums_tests::u"),
    })
}

/// `t` of the outer node comes in through it; 1 at the end.
fn marker() -> Symbol {
    symbol!("closed_sums_tests::r")
}

fn r() -> Atom {
    Atom::var(marker())
}

fn n(number: i64) -> Atom {
    Atom::num(number)
}

/// The denominator of a propagator, as `uv_graph.rs` writes it, with `inner` in the place of the scalar product.
fn denominator(inner: Atom) -> Atom {
    GS.den(
        n(1),
        function!(GS.emr_mom, 1),
        var("m").pow(2),
        var("s") + inner,
    )
    .pow(-1)
}

fn cooking() -> CookSettings {
    CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true)
}

/// The three ways into the planner: the algebra of the direct method, the local algebra of its Taylor step, the
/// contraction.
const ENTRANCES: [&str; 3] = ["the algebra", "the local algebra", "the contraction"];

fn contracted(entrance: &str, local: &AlgebraSettings, text: &Atom) -> Result<Atom> {
    let tensor = SymbolicTensor::infer_indexed(cooking().try_cook(text.as_view())?)?;
    let tensor = match entrance {
        "the algebra" => {
            let spaces =
                BmhvSpaces::new(GS.dim, symbol!("UFO::dh")).map_err(|error| eyre!("{error}"))?;
            tensor.simplify_algebra(&AlgebraSettings {
                gamma: Some(
                    GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces)),
                ),
                epsilon: true,
                ..Default::default()
            })?
        }
        "the local algebra" => tensor.simplify_algebra(local)?,
        _ => tensor.contract(ContractSettings::default())?,
    };
    Ok(cooking().uncook(tensor.expression().as_view()))
}

/// The outer node: the marker gets `t`, the text `1/t^pole`, then the statements of `local_4d::t`.
fn taylor_step(value: &Atom, pole: i64, local: &AlgebraSettings) -> Result<Atom> {
    let t = Atom::var(GS.rescale);
    let rescaled = value.replace(marker()).with(r() * &t) / t.pow(n(pole));
    let value = local_4d::taylor_at_unit_scale(&rescaled, local, 0)?
        .replace(marker())
        .with(Atom::num(1));
    let tensor = SymbolicTensor::infer_indexed(cooking().try_cook(value.as_view())?)?.to_dots()?;
    Ok(cooking().uncook(tensor.expression().as_view()))
}

/// The same series of the value by hand, a function of the marker without any index.
fn opened(value: &Atom, pole: i64) -> Result<Atom> {
    let t = Atom::var(GS.rescale);
    let series = (value.replace(marker()).with(r() * &t) / t.pow(n(pole)))
        .series(GS.rescale, Atom::Zero, 0i64)
        .map_err(|error| eyre!("{error}"))?
        .to_atom();
    Ok(series
        .replace(GS.rescale)
        .with(n(1))
        .replace(marker())
        .with(n(1)))
}

// ------------------------------------------------------------------------------------------------ the judge, without the engine

/// One end of a pair: a vector with components (its place in COMPONENTS) in one space, or an external momentum with its number.
#[derive(Clone, Copy)]
enum End {
    Vector(usize, Space),
    Outer(i64),
}

/// The vector of a function: a tensor of the test, or a momentum with a number.
fn vector_of(value: AtomView<'_>) -> Option<(End, AtomView<'_>)> {
    let AtomView::Fun(f) = value else {
        return None;
    };
    let symbol = f.get_symbol();
    let (place, number, slot) = if f.get_nargs() == 1 {
        (
            COMPONENTS
                .iter()
                .position(|(name, ..)| head(name) == symbol)?,
            0,
            f.get(0),
        )
    } else if symbol == GS.emr_mom && f.get_nargs() == 2 {
        let number = i64::try_from(f.get(0)).ok()?;
        let place = COMPONENTS.iter().position(|(_, own, ..)| *own == number);
        (place.unwrap_or(usize::MAX), number, f.get(1))
    } else {
        return None;
    };
    let AtomView::Fun(inside) = slot else {
        return None;
    };
    // `T(Q(4, mink(4)))` holds a momentum and no slot, though its number 4 reads like the dimension 4
    if inside.get_symbol() != Minkowski::selfless_symbol() {
        return None;
    }
    let space = inside.get(0).to_owned();
    let end = if place == usize::MAX {
        ((number == 1 || number == 2) && space == Atom::var(GS.dim))
            .then_some(End::Outer(number))?
    } else {
        let space = [Four, Hat]
            .into_iter()
            .find(|own| dimension(*own) == space)?;
        End::Vector(place, space)
    };
    Some((end, slot))
}

#[derive(Debug, PartialEq)]
enum Unread {
    MoreThanTwice(String),
    Unknown(String),
}

/// A term: what is read already, and by name the ends that stand open.
#[derive(Clone)]
struct Part {
    value: Atom,
    ends: BTreeMap<String, Vec<End>>,
}

impl Part {
    fn plain(value: Atom) -> Self {
        Part {
            value,
            ends: BTreeMap::new(),
        }
    }

    fn end(slot: AtomView<'_>, end: End) -> Result<Self, Unread> {
        match slot {
            AtomView::Fun(f) if f.get_nargs() == 2 => Ok(Part {
                value: n(1),
                ends: BTreeMap::from([(slot.to_canonical_string(), vec![end])]),
            }),
            _ => Err(Unread::Unknown(format!(
                "a tensor without an index: {slot}"
            ))),
        }
    }

    /// Every name with two ends is summed.
    fn summed(self) -> Result<Self, Unread> {
        let (mut value, mut open) = (self.value, BTreeMap::new());
        for (name, ends) in self.ends {
            match ends.len() {
                1 => {
                    open.insert(name, ends);
                }
                2 => {
                    value *= product(&ends[0], &ends[1])
                        .ok_or_else(|| Unread::Unknown(format!("an unknown pair with {name}")))?;
                }
                _ => return Err(Unread::MoreThanTwice(name)),
            }
        }
        Ok(Part { value, ends: open })
    }
}

fn times(left: &[Part], right: &[Part]) -> Vec<Part> {
    let mut all = Vec::with_capacity(left.len() * right.len());
    for a in left {
        for b in right {
            let mut ends = a.ends.clone();
            for (name, more) in &b.ends {
                ends.entry(name.clone())
                    .or_default()
                    .extend(more.iter().cloned());
            }
            all.push(Part {
                value: &a.value * &b.value,
                ends,
            });
        }
    }
    all
}

/// The terms of `value`, with the engine's own meaning of a name: a sum, the base of a power and an argument sum the names that
/// stand twice in each of their terms by themselves; `T(x)^2` is two ends.
fn read(value: AtomView<'_>) -> Result<Vec<Part>, Unread> {
    match value {
        AtomView::Num(_) | AtomView::Var(_) => Ok(vec![Part::plain(value.to_owned())]),
        AtomView::Add(sum) => {
            let mut parts = Vec::new();
            for term in sum.iter() {
                for part in read(term)? {
                    parts.push(part.summed()?);
                }
            }
            Ok(parts)
        }
        AtomView::Mul(product) => {
            let mut parts = vec![Part::plain(n(1))];
            for factor in product.iter() {
                parts = times(&parts, &read(factor)?);
            }
            parts.into_iter().map(Part::summed).collect()
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let base = read(base)?;
            if base.iter().all(|part| part.ends.is_empty()) {
                let values: Vec<Atom> = base.into_iter().map(|part| part.value).collect();
                return Ok(vec![Part::plain(Atom::add_many(&values).pow(exponent))]);
            }
            match i64::try_from(exponent) {
                Ok(copies @ 1..=4) => {
                    Ok((1..copies).fold(base.clone(), |parts, _| times(&parts, &base)))
                }
                _ => Err(Unread::Unknown(format!("an open base: {value}"))),
            }
        }
        AtomView::Fun(f) => {
            let symbol = f.get_symbol();
            // a compact vector, `Q(3, mink(4))` without an index, stands only in the arguments of a scalar product
            if let Some((end, slot)) = vector_of(value) {
                return Ok(vec![Part::end(slot, end)?]);
            }
            // `T(Q(3, mink(4)))`: the engine writes a momentum into the slot of a tensor
            if f.get_nargs() == 1
                && let Some(place) = COMPONENTS
                    .iter()
                    .position(|(name, ..)| head(name) == symbol)
                && let Some((end @ End::Vector(_, space), AtomView::Fun(slot))) =
                    vector_of(f.get(0))
                && slot.get_nargs() == 1
                && let Some(value) = product(&End::Vector(place, space), &end)
            {
                return Ok(vec![Part::plain(value)]);
            }
            if symbol == SPENSO_TAG.dot || symbol == ETS.metric {
                let ends: Vec<End> = f
                    .iter()
                    .filter_map(vector_of)
                    .filter(|(_, slot)| matches!(slot, AtomView::Fun(inside) if inside.get_nargs() == 1))
                    .map(|(end, _)| end)
                    .collect();
                return match (f.get_nargs(), &ends[..]) {
                    (2, [a, b]) => product(a, b).map(|value| vec![Part::plain(value)]),
                    _ => None,
                }
                .ok_or_else(|| Unread::Unknown(format!("a scalar product: {value}")));
            }
            if symbol == SPENSO_TAG.bracket && f.get_nargs() == 1 {
                return read(f.get(0));
            }
            if symbol == GS.den {
                let mut call = FunctionBuilder::new(symbol);
                for argument in f.iter() {
                    call = call.add_arg(total(argument)?);
                }
                return Ok(vec![Part::plain(call.finish())]);
            }
            // any other function is a number of the text, as a derivative of the denominator, if no vector is in it
            let mut tensor = false;
            value.visitor(&mut |part| {
                tensor |= vector_of(part).is_some();
                !tensor
            });
            if tensor {
                return Err(Unread::Unknown(format!("a tensor in a function: {value}")));
            }
            Ok(vec![Part::plain(value.to_owned())])
        }
    }
}

/// The value of a closed text.
fn total(value: AtomView<'_>) -> Result<Atom, Unread> {
    let mut values = Vec::new();
    for part in read(value)? {
        let part = part.summed()?;
        if let Some(name) = part.ends.keys().next() {
            return Err(Unread::Unknown(format!("one end only of {name}")));
        }
        values.push(part.value);
    }
    Ok(Atom::add_many(&values).expand())
}

/// Does a factor that sums a name by itself stand beside another factor with this name? (A bare square is no such factor.)
fn meets(value: &Atom) -> bool {
    fn names(value: AtomView<'_>) -> BTreeMap<String, usize> {
        let mut all = BTreeMap::new();
        value.visitor(&mut |part| {
            // a compact vector in a scalar product has a slot without an index: no name
            if let AtomView::Pow(power) = part
                && let Some((End::Vector(..), slot)) = vector_of(power.get_base_exp().0)
                && matches!(slot, AtomView::Fun(inside) if inside.get_nargs() == 2)
            {
                *all.entry(slot.to_canonical_string()).or_default() += 2;
                return false;
            }
            if let Some((End::Vector(..), slot)) = vector_of(part)
                && matches!(slot, AtomView::Fun(inside) if inside.get_nargs() == 2)
            {
                *all.entry(slot.to_canonical_string()).or_default() += 1;
                return false;
            }
            true
        });
        all
    }
    let mut found = false;
    value.as_view().visitor(&mut |part| {
        if let AtomView::Mul(product) = part {
            let factors: Vec<_> = product
                .iter()
                .filter(|factor| !matches!(factor, AtomView::Pow(p) if vector_of(p.get_base_exp().0).is_some()))
                .map(names)
                .collect();
            for (i, one) in factors.iter().enumerate() {
                for (name, ends) in one {
                    let beside = |(j, other): (usize, &BTreeMap<String, usize>)| {
                        j != i && other.contains_key(name)
                    };
                    found |= *ends > 1 && factors.iter().enumerate().any(beside);
                }
            }
        }
        true
    });
    found
}

// ------------------------------------------------------------------------------------------------ the texts

/// One text of the test. Its value by hand is what the judge reads in it, with the marker left in: a closed sum owns its names.
struct Row {
    kind: &'static str,
    form: String,
    name: String,
    text: Atom,
    /// the power of `1/t` in front; the series ends at order 0
    pole: i64,
    /// the class in a program that does not give every sum a name of its own
    predicted: &'static str,
    /// does a name stand in a closed factor and beside it there, after the contraction? `None`: either
    meets: Option<bool>,
    /// the value that the contraction gives instead, where a loss is predicted
    instead: Option<Atom>,
}

const BESIDE: &str = "1 a closed sum below a power, t beside the pair";
const DEEPER: &str = "2 a denominator in a sum below a power";
const SECOND: &str = "3 a denominator beside a second weight";
const CONTROL: &str = "4 a denominator with a scalar product";
const RULES: &str = "5 a rule with a closed bracket";
const CANCEL: &str = "6 crowded terms of tensors that cancel when multiplied out";
const WRITTEN: &str = "7 a closed sum that the planner writes out";

/// Kind 1: (s + r + inner)^n T.U, `t` on r. Four texts for each power and pair.
fn beside() -> Vec<Row> {
    let mut rows = Vec::new();
    for power in [-1, 2, 1] {
        for (first, second) in [("P", "Q"), ("T", "U")] {
            let w = |name: i64| (var("s") + r() + pair(first, second, name)).pow(n(power));
            let tu = |name: i64| pair("T", "U", name);
            let texts = [
                ("names apart", "one term", n(3) * w(1) * tu(2)),
                (
                    "names apart",
                    "two terms",
                    n(3) * w(1) * tu(2) + n(5) * w(1) * tu(3),
                ),
                ("one name", "1", n(3) * w(1) * tu(1) + n(5) * w(1) * tu(2)),
                ("one name", "2", n(3) * w(2) * tu(2) + n(5) * w(2) * tu(1)),
            ];
            for (form, name, text) in texts {
                let one_name = form == "one name";
                rows.push(Row {
                    kind: BESIDE,
                    form: format!("{form}, power {power}"),
                    name: format!("{first} {second}, {name}"),
                    text,
                    pole: 1,
                    // Below the power 2, and below the power -2 that the series makes of -1, the square of the pair appears when
                    // the test multiplies out. The power 1 has it only with the one name of T U.
                    predicted: if power != 1 || one_name {
                        CROWDED
                    } else {
                        RIGHT
                    },
                    // Below a power one of the two texts gets other names. Which one hangs on the order of the names' numbers
                    // in Symbolica, byte by byte, so it is not predicted. A plain closed sum keeps the one name in both
                    meets: if one_name && power != 1 {
                        None
                    } else {
                        Some(one_name)
                    },
                    instead: None,
                });
            }
        }
    }
    rows
}

/// The product of two sums, `(a W + 2 b T.U) (3 T.U + 5 [+ 11 w])` times the product of the momenta, in 16 orders: eight
/// with the third term, and the same eight without it.
fn two_sums(weight: &dyn Fn(i64) -> Atom) -> Vec<(String, Atom)> {
    let mut texts = Vec::new();
    for third in [true, false] {
        for (x, y) in [(1, 2), (2, 1)] {
            for (left, right) in [(1, 2), (2, 1)] {
                for scalar in [false, true] {
                    let b = if scalar { n(2) * var("v") } else { n(2) };
                    let d = if third { n(11) * var("w") } else { n(0) };
                    let one = weight(x) * momentum(left) + &b * momentum(left) * pair("T", "U", x);
                    let two = n(3) * momentum(right) * pair("T", "U", y)
                        + n(5) * momentum(right)
                        + &d * momentum(right);
                    let third = if third {
                        "a third term"
                    } else {
                        "no third term"
                    };
                    texts.push((
                        format!("x = {x}, momenta {left} {right}, {b} T U, {third}"),
                        one * two,
                    ));
                }
            }
        }
    }
    texts
}

/// Kinds 2 to 4. The names stay apart in every text: `x` is in one weight, and in the first T U beside it.
fn denominators() -> Vec<Row> {
    let mut rows = Vec::new();
    let mut push = |kind: &'static str, form: String, weight: &dyn Fn(i64) -> Atom| {
        for (name, text) in two_sums(weight) {
            rows.push(Row {
                kind,
                form: form.clone(),
                name,
                text,
                pole: 1,
                predicted: RIGHT,
                meets: Some(false),
                instead: None,
            });
        }
    };
    for power in [-1, 2] {
        for (first, second) in [("P", "Q"), ("T", "U")] {
            push(DEEPER, format!("power {power}, {first} {second}"), &|x| {
                (var("u") + denominator(r() * pair(first, second, x))).pow(n(power))
            });
        }
        let plain = |x: i64| (var("u") + r() * pair("P", "Q", x)).pow(n(power));
        push(
            SECOND,
            format!("the name in the denominator, the other weight to the power {power}"),
            &|x| denominator(r() * pair("P", "Q", x)) * plain(4),
        );
        push(
            SECOND,
            format!("the name in the other weight, to the power {power}"),
            &|x| denominator(r() * pair("P", "Q", 4)) * plain(x),
        );
    }
    push(CONTROL, "no name in the weight".to_owned(), &|_| {
        let compact = |number: i64| {
            function!(
                GS.emr_mom,
                number,
                Minkowski {}.to_symbolic([Atom::var(GS.dim)])
            )
        };
        denominator(r() * function!(SPENSO_TAG.dot, compact(1), compact(2)))
    });
    rows
}

/// Kind 5: the kinetic part of the scalar two-point counterterm, 2 (P^2 + Q^2) + 2 s, in 4, and the rule of the breaking operator
/// 2 (P^2 - Q^2), in dh; squares of momenta with one name, as in the graph files.
fn rules() -> Vec<Row> {
    let mut rows = Vec::new();
    for kinetic in [true, false] {
        let space = if kinetic { Four } else { Hat };
        for place in ["on the squares", "below one square", "beside the bracket"] {
            let rule = |first: &str, second: &str, constant: &str, x: i64| {
                let of = |name: &str| inner_momentum(name, space, x);
                let one = match place {
                    "on the squares" => r() * of(first).pow(2),
                    "below one square" => (r() * of(first) + of(second)).pow(2),
                    _ => of(first).pow(2),
                };
                let two = if place == "on the squares" {
                    r() * of(second).pow(2)
                } else {
                    of(second).pow(2)
                };
                let more = if place == "beside the bracket" {
                    r()
                } else {
                    n(1)
                };
                if kinetic {
                    n(2) * (one + two + more * var(constant))
                } else {
                    n(2) * (one - two)
                }
            };
            // the breaking rule has no constant: there `t` comes in through a scalar beside the whole text
            let outside = if !kinetic && place == "beside the bracket" {
                var("m") + r() * var("v")
            } else {
                n(1)
            };
            let one = |x: i64| rule("P", "Q", "s", x);
            let two = |x: i64| rule("T", "U", "u", x);
            let momenta = |x: i64| inner_momentum("T", space, x) * inner_momentum("U", space, x);
            let tensors = |x: i64| on("T", space, x) * on("U", space, x);
            let texts = [
                ("names apart", one(1) * momenta(2)),
                ("the name once more, on two momenta", one(1) * momenta(1)),
                ("the name once more, on two tensors", one(1) * tensors(1)),
                ("two rules with one name", one(1) * two(1)),
                (
                    "two rules and two momenta with one name",
                    one(1) * two(1) * momenta(1),
                ),
            ];
            for (form, text) in texts {
                let rule = if kinetic {
                    "scalar two-point, 4"
                } else {
                    "breaking, dh"
                };
                rows.push(Row {
                    kind: RULES,
                    form: format!("{rule}, {form}"),
                    name: format!("t {place}"),
                    text: n(3) * text * &outside,
                    // two breaking rules with `t` in both begin at the order 2; with the pole 1 the series would only give 0 = 0
                    pole: if !kinetic
                        && form.starts_with("two rules")
                        && place != "beside the bracket"
                    {
                        2
                    } else {
                        1
                    },
                    predicted: RIGHT,
                    meets: Some(false),
                    instead: None,
                });
            }
        }
    }
    rows
}

/// Kind 6: multiplied out, P(x) Q(x) T(x) U(x) stands in both terms with opposite signs, but the values are P.Q T.U = -12 and
/// P.U T.Q = -4. The planner multiplies out too, but nothing here can be contracted, and then it keeps the text as it was; the
/// test then multiplies out what is left. With momenta in the place of the tensors: kind 7.
fn cancel() -> Vec<Row> {
    let sum = |first: &str, second: &str, x: i64| var("s") + r() + pair(first, second, x);
    let text = |factor: i64, x: i64| {
        n(factor) * sum("P", "Q", x) * pair("T", "U", x)
            - n(factor) * sum("P", "U", x) * pair("T", "Q", x)
    };
    [("3", text(3, 1)), ("5", text(5, 2))]
        .into_iter()
        .map(|(name, text)| Row {
            kind: CANCEL,
            form: "P.Q T.U - P.U T.Q".to_owned(),
            name: name.to_owned(),
            text,
            pole: 1,
            predicted: LOST,
            meets: Some(true),
            instead: None,
        })
        .collect()
}

/// Kind 7: where the sums have no names of their own, the planner writes a closed sum out together with what stands beside
/// it, when both stand under a sum (idenso, slot_contraction/components/factorized.rs; spenso, shadowing/collect/tape.rs).
/// Equal terms add up and a zero drops out before the names are counted, and a vector with the power 2 becomes its own
/// square. `instead`: the value that this gives, by hand.
fn written_out() -> Vec<Row> {
    let of = |name: &str, x: i64| inner_momentum(name, Four, x);
    let momenta = |first: &str, second: &str, x: i64| of(first, x) * of(second, x);
    let sr = || var("s") + r();
    let m = || n(5) * var("m");
    let cancelling = |x: i64, y: i64, second: i64| {
        n(3) * (sr() + momenta("P", "Q", x)) * momenta("T", "U", y)
            - n(second) * (sr() + momenta("P", "U", x)) * momenta("T", "Q", y)
    };
    let same = |x: i64, y: i64| n(3) * (sr() + momenta("P", "Q", x)) * momenta("P", "Q", y);
    let tensors = |x: i64| {
        n(3) * (sr() + pair("P", "Q", x)) * pair("T", "U", x)
            - n(3) * (sr() + pair("P", "U", x)) * pair("T", "Q", x)
    };
    let rows = [
        // lost: the terms with P.Q T.U and P.U T.Q
        (
            "terms that cancel, one name",
            cancelling(1, 1, 3),
            PLANNER,
            false,
            Some(n(-6) * sr()),
        ),
        // P^2 Q^2 = -7 in the place of (P.Q)^2 = 16
        (
            "one pair inside and beside, one name",
            same(1, 1) + m(),
            PLANNER,
            false,
            Some(n(12) * sr() - n(21) + m()),
        ),
        // P^2 T.U = -21 in the place of P.T P.U = 4
        (
            "one vector inside and beside, one name",
            n(3) * (sr() + momenta("P", "T", 1)) * momenta("P", "U", 1) + m(),
            PLANNER,
            false,
            Some(n(12) * sr() - n(63) + m()),
        ),
        (
            "one pair in two closed sums, one name",
            n(3) * (sr() + momenta("P", "Q", 1)) * (var("u") + momenta("P", "Q", 1)) + m(),
            PLANNER,
            false,
            Some(n(3) * sr() * var("u") + n(12) * sr() + n(12) * var("u") - n(21) + m()),
        ),
        // tensors, and one pair of momenta elsewhere in the sum that is contracted: then the text is written new
        (
            "tensors that cancel, a pair of momenta beside them",
            tensors(1) + n(7) * momenta("P", "Q", 5),
            PLANNER,
            false,
            Some(n(-6) * sr() + n(28)),
        ),
        // the neighbours: names apart; no sum around the product; tensors; one crowded term left over
        (
            "terms that cancel, names apart",
            cancelling(1, 2, 3),
            RIGHT,
            false,
            None,
        ),
        (
            "one pair inside and beside, names apart",
            same(1, 2) + m(),
            RIGHT,
            false,
            None,
        ),
        (
            "one pair inside and beside, one name, no sum around it",
            same(1, 1),
            RIGHT,
            false,
            None,
        ),
        (
            "one pair of tensors inside and beside, one name",
            n(3) * (sr() + pair("P", "Q", 1)) * pair("P", "Q", 1) + m(),
            CROWDED,
            true,
            None,
        ),
        (
            "a crowded term is left over, one name",
            cancelling(1, 1, 2) + m(),
            RIGHT,
            false,
            None,
        ),
    ];
    rows.into_iter()
        .map(|(form, text, predicted, meets, instead)| Row {
            kind: WRITTEN,
            form: form.to_owned(),
            name: "-".to_owned(),
            text,
            pole: 1,
            predicted,
            meets: Some(meets),
            instead,
        })
        .collect()
}

fn rows() -> Vec<Row> {
    let mut rows = beside();
    rows.extend(denominators());
    rows.extend(rules());
    rows.extend(cancel());
    rows.extend(written_out());
    rows
}

// ------------------------------------------------------------------------------------------------ the rows

fn caught(run: impl FnOnce() -> Result<Atom>) -> Result<Atom> {
    catch_unwind(AssertUnwindSafe(|| watched(run))).unwrap_or_else(|cause| {
        let text = cause
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| cause.downcast_ref::<&str>().map(|text| (*text).to_owned()));
        Err(eyre!("PANIC: {}", text.unwrap_or_default()))
    })
}

fn short(text: impl std::fmt::Display) -> String {
    let text = text.to_string().replace('\n', " ");
    text.chars().take(900).collect()
}

/// Only a refusal for a name that stands too often is one, and the refusal of an index in the data of a scalar; any other
/// error has a class of its own.
fn refusal(error: &eyre::Report, class: &'static str) -> &'static str {
    let text = format!("{error:#}");
    if text.starts_with("PANIC") {
        "a panic"
    } else if error.chain().any(|cause| {
        matches!(
            cause.downcast_ref::<TensorInferenceError>(),
            Some(TensorInferenceError::IndexInScalarData { .. })
        )
    }) {
        REFUSED_DATA
    } else if [
        "on more than two compatible",
        "index name (",
        "two sums have one name",
    ]
    .iter()
    .any(|words| text.contains(words))
    {
        class
    } else {
        "another error"
    }
}

const REFUSED: &str = "refused by the contraction";
const REFUSED_OPEN: &str = "refused after the series";
const REFUSED_DATA: &str = "refused, an index in the data of a scalar";
const RIGHT: &str = "right";
const CROWDED: &str = "right, but multiplied out: a name more than twice, NOT refused";
const LOST: &str = "right, but multiplied out: WRONG";
const PLANNER: &str = "WRONG, before the series";

fn judged(made: Result<Atom, Unread>, wanted: &Atom) -> (&'static str, String) {
    match made {
        Err(Unread::MoreThanTwice(name)) => ("a name more than twice, NOT refused", name),
        Err(Unread::Unknown(what)) => ("not read by the judge", what),
        Ok(value) if (&value - wanted).expand().is_zero() => (RIGHT, String::new()),
        Ok(value) => (
            "WRONG",
            format!("{} instead of {}", short(&value), short(wanted)),
        ),
    }
}

struct Outcome {
    class: String,
    met: bool,
    seen: String,
}

/// The outcome of one row.
fn outcome(row: &Row, entrance: &str, local: &AlgebraSettings) -> Outcome {
    let end = |class: &str, met: bool, seen: String| Outcome {
        class: class.to_owned(),
        met,
        seen,
    };
    let by_hand = match total(row.text.as_view()) {
        Ok(value) => value,
        Err(unread) => return end("no value by hand", false, format!("{unread:?}")),
    };
    let made = match caught(|| contracted(entrance, local, &row.text)) {
        Ok(made) => made,
        Err(error) => return end(refusal(&error, REFUSED), false, short(format!("{error:#}"))),
    };
    let met = meets(&made);
    let contracted = format!("contracted: {}", short(&made));
    // before the series, the marker still in the text
    let value = total(made.as_view());
    let as_predicted = match (&value, &row.instead) {
        (Ok(value), Some(instead)) if (value - instead).expand().is_zero() => {
            "the value predicted for a loss: "
        }
        _ => "",
    };
    let (class, seen) = judged(value, &by_hand);
    if class != RIGHT {
        return end(
            &format!("{class}, before the series"),
            met,
            format!("{as_predicted}{seen} | {contracted}"),
        );
    }
    let wanted = match opened(&by_hand, row.pole) {
        Ok(wanted) => wanted.expand(),
        Err(error) => return end("no reference", met, short(format!("{error:#}"))),
    };
    let after = match caught(|| taylor_step(&made, row.pole, local)) {
        Ok(after) => after,
        Err(error) => {
            let seen = format!("{} | {contracted}", short(format!("{error:#}")));
            return end(refusal(&error, REFUSED_OPEN), met, seen);
        }
    };
    let (class, seen) = judged(total(after.as_view()), &wanted);
    if class != RIGHT {
        return end(
            class,
            met,
            format!("{seen} | {} | {contracted}", short(&after)),
        );
    }
    // the same text multiplied out by the test, not by the engine: do the closed sums still keep a name apart?
    let (class, seen) = judged(total(after.expand().as_view()), &wanted);
    let shown = format!("{seen} | {} | {contracted}", short(&after));
    match class {
        RIGHT => end(RIGHT, met, if met { shown } else { String::new() }),
        "WRONG" => end(LOST, met, shown),
        "a name more than twice, NOT refused" => end(CROWDED, met, shown),
        _ => end(&format!("right, but multiplied out: {class}"), met, shown),
    }
}

/// What the outcome of a row means.
fn state(row: &Row, entrance: &str, Outcome { class, met, seen }: &Outcome) -> &'static str {
    let refused = class == REFUSED || class == REFUSED_OPEN;
    // a loss that is predicted, with the value that is predicted, is a loss all the same: it has a state of its own
    if !REPAIRED
        && row.predicted == PLANNER
        && class == PLANNER
        && seen.starts_with("the value predicted for a loss")
    {
        return "LOSS AS PREDICTED";
    }
    if class.starts_with("WRONG") || class.starts_with("a name more than twice") {
        return "FINDING";
    }
    if REPAIRED {
        // The data of a declared scalar are a label. The algebra refuses an index in them, whatever the value would be.
        if entrance == ENTRANCES[0] && [DEEPER, SECOND].contains(&row.kind) {
            return if class == REFUSED_DATA {
                "as predicted"
            } else {
                "ANOTHER CLASS"
            };
        }
        // Right, or refused. Before the series only a text with one name for two sums may be refused, in front of the
        // series also a closed sum below a power; a text without a name in a closed factor is right.
        let named = row.kind != CONTROL && row.kind != RULES;
        let may_be = named && (class == REFUSED_OPEN || meets(&row.text));
        return if class == RIGHT || refused && may_be {
            "as predicted"
        } else {
            "ANOTHER CLASS"
        };
    }
    if class == row.predicted && row.meets.is_none_or(|wanted| wanted == *met) {
        "as predicted"
    } else if refused {
        "REFUSED INSTEAD"
    } else {
        "ANOTHER CLASS"
    }
}

const LOSSES: usize = 3 * 5;
const ROWS: usize = 3 * (24 + 128 + 16 + 30 + 2 + 10);
/// How many rows have their value; the others are refused. A row that may be refused and has a value today counts here, so
/// that a value which becomes a refusal is seen. The refusal of an index in the data of a scalar took 32 of 294: kind 2 with
/// the power -1, through the algebra.
const RIGHT_ROWS: usize = 262;

#[test]
fn closed_sums_beside_their_own_names() -> Result<()> {
    test_initialise()?;
    let run = |entrance: &'static str| -> Result<Vec<(String, String, &'static str)>> {
        let local = direct()?.local_algebra();
        let mut lines = Vec::new();
        for row in &rows() {
            let outcome = outcome(row, entrance, &local);
            let state = state(row, entrance, &outcome);
            let Outcome { class, met, seen } = outcome;
            let names = if met { "the names meet" } else { "-" };
            let what = format!("{state} | {} | {} | {names} | {class}", row.kind, row.form);
            lines.push((
                format!(
                    "{state} | {entrance} | {} | {} | {names} | {class} | {} | {seen}",
                    row.kind, row.form, row.name
                ),
                what,
                state,
            ));
        }
        Ok(lines)
    };
    let all = std::thread::scope(|scope| {
        let run = &run;
        let threads = ENTRANCES.map(|entrance| scope.spawn(move || run(entrance)));
        threads.map(|thread| thread.join())
    });
    let mut count: BTreeMap<String, usize> = BTreeMap::new();
    let mut states: BTreeMap<&'static str, usize> = BTreeMap::new();
    let mut right = 0;
    for lines in all {
        for (line, what, state) in lines.map_err(|_| eyre!("a thread broke off"))?? {
            println!("ROW | {line}");
            right += usize::from(what.ends_with(&format!("| {RIGHT}")));
            *count.entry(what).or_default() += 1;
            *states.entry(state).or_default() += 1;
        }
    }
    for (what, number) in &count {
        println!("COUNT | {number} | {what}");
    }
    let asked: usize = states.values().sum();
    println!("ROWS | {asked} rows, {states:?}");
    assert_eq!(asked, ROWS);
    let losses = if REPAIRED { 0 } else { LOSSES };
    assert_eq!(
        states.get("LOSS AS PREDICTED").copied().unwrap_or_default(),
        losses,
        "losses not as written down before the run"
    );
    assert_eq!(
        states.get("as predicted"),
        Some(&(ROWS - losses)),
        "rows not as written down before the run"
    );
    if REPAIRED {
        assert_eq!(
            right,
            RIGHT_ROWS,
            "rows with a value; {} are refused",
            asked - right
        );
    }
    Ok(())
}

/// The judge itself, before any step of the engine.
#[test]
fn the_values_of_the_closed_sums_by_hand() -> Result<()> {
    test_initialise()?;
    // every deviation is printed, and the test fails at the end, so that one run shows them all
    let mut wrong = 0;
    macro_rules! holds {
        ($what:expr $(,)?) => { holds!($what, "not as written") };
        ($what:expr, $($more:tt)+) => {
            if !$what {
                wrong += 1;
                println!("BY HAND | line {} | {}", line!(), format!($($more)+));
            }
        };
    }
    macro_rules! same {
        ($left:expr, $right:expr $(,)?) => { same!($left, $right, "-") };
        ($left:expr, $right:expr, $($more:tt)+) => {
            match (&$left, &$right) {
                (left, right) => {
                    holds!(*left == *right, "{} | {left:?} instead of {right:?}", format!($($more)+))
                }
            }
        };
    }
    let value = |text: Atom| total(text.as_view());
    let s = var("s");
    // the scalar products in both spaces, on tensors, on momenta and written as scalar products
    let in_four = [
        ("T", "U", -3),
        ("P", "Q", 4),
        ("P", "P", 7),
        ("Q", "Q", -1),
        ("T", "T", -12),
        ("U", "U", 1),
        ("P", "U", 4),
        ("T", "Q", -1),
    ];
    let in_hat = [
        ("T", "U", -1),
        ("P", "Q", -5),
        ("P", "P", -5),
        ("Q", "Q", -10),
        ("T", "T", -5),
        ("U", "U", -2),
    ];
    for (space, products) in [(Four, &in_four[..]), (Hat, &in_hat[..])] {
        for (first, second, wanted) in products {
            same!(
                value(on(first, space, 1) * on(second, space, 1)),
                Ok(n(*wanted))
            );
            same!(
                value(inner_momentum(first, space, 1) * inner_momentum(second, space, 1)),
                Ok(n(*wanted))
            );
            let compact = |name: &str| {
                let number = COMPONENTS
                    .iter()
                    .find(|(own, ..)| *own == name)
                    .map(|(_, number, ..)| *number);
                function!(
                    GS.emr_mom,
                    number.unwrap_or_default(),
                    Minkowski {}.to_symbolic([dimension(space)])
                )
            };
            same!(
                value(function!(SPENSO_TAG.dot, compact(first), compact(second))),
                Ok(n(*wanted))
            );
            same!(
                value(function!(ETS.metric, compact(first), compact(second))),
                Ok(n(*wanted))
            );
            same!(
                value(function!(head(first), compact(second))),
                Ok(n(*wanted))
            );
            // two scalar products of compact vectors have no name that could meet
            holds!(!meets(
                &(function!(SPENSO_TAG.dot, compact(first), compact(second))
                    * function!(SPENSO_TAG.dot, compact("P"), compact("U")))
            ));
        }
    }
    // a name in two spaces, three and four ends, an external momentum with itself: no value
    holds!(matches!(
        value(on("T", Four, 1) * on("U", Hat, 1)),
        Err(Unread::Unknown(_))
    ));
    holds!(matches!(
        value(pair("T", "U", 1) * pair("P", "Q", 1)),
        Err(Unread::MoreThanTwice(_))
    ));
    holds!(matches!(value(momentum(1).pow(2)), Err(Unread::Unknown(_))));
    same!(value(momentum(1) * momentum(2)), Ok(product_of_momenta()));
    // a closed sum owns its names, also below a power; multiplied out it loses them
    let owned = |power: i64| (&s + pair("P", "Q", 1)).pow(n(power)) * pair("T", "U", 1);
    same!(value(owned(1)), Ok((n(-3) * (&s + n(4))).expand()));
    same!(value(owned(-1)), Ok(n(-3) * (&s + n(4)).pow(-1)));
    holds!(matches!(
        value(owned(1).expand()),
        Err(Unread::MoreThanTwice(_))
    ));
    holds!(matches!(
        value(owned(2).expand()),
        Err(Unread::MoreThanTwice(_))
    ));
    // by hand: b^-1 - b^-2, b^2 + 2 b and b + 1 with b = s + P.Q, each times T.U
    let b = &s + n(4);
    for (power, wanted) in [
        (-1, b.pow(-1) - b.pow(-2)),
        (2, b.pow(2) + n(2) * &b),
        (1, &b + n(1)),
    ] {
        let text = (&s + r() + pair("P", "Q", 1)).pow(n(power)) * pair("T", "U", 1);
        let by_hand = value(text).map_err(|unread| eyre!("{unread:?}"))?;
        holds!(
            (opened(&by_hand, 1)? - n(TU) * wanted).expand().is_zero(),
            "power {power}"
        );
    }
    // the rules by hand: 3 (2 (7 - 1) + 2 s) (-3) and 3 (2 (-5 + 10)) (-1), and with `t` below one square, at t = 1
    let by_hand: Vec<Row> = rules()
        .into_iter()
        .filter(|row| row.form.ends_with("names apart"))
        .collect();
    same!(by_hand.len(), 6);
    let at_one = |row: &Row| value(row.text.replace(marker()).with(n(1)));
    let six = [
        n(-9) * (n(12) + n(2) * &s),
        n(-9) * (n(2) * (n(7) + n(8) - n(1) - n(1)) + n(2) * &s),
        n(-9) * (n(12) + n(2) * &s),
        n(-30),
        n(-3) * n(2) * (n(-5) + n(-10) + n(-10) + n(10)),
        n(-30) * (var("m") + var("v")),
    ];
    for (row, wanted) in by_hand.iter().zip(six) {
        same!(
            at_one(row),
            Ok(wanted.expand()),
            "{}, {}",
            row.form,
            row.name
        );
    }
    // what is lost when kind 6 is multiplied out: 3 (P.Q T.U - P.U T.Q) = -24
    let text = cancel().swap_remove(0).text;
    let closed = value(text.clone()).map_err(|unread| eyre!("{unread:?}"))?;
    let open = value(text.expand()).map_err(|unread| eyre!("{unread:?}"))?;
    same!((closed - open).expand(), n(-24));
    // kind 7 by hand, at r = 0: right, and what the planner gives instead
    let (s, u, m) = (var("s"), var("u"), n(5) * var("m"));
    let right = [
        n(-6) * &s - n(24),
        n(12) * &s + n(48) + &m,
        n(12) * &s + n(12) + &m,
        n(3) * &s * &u + n(12) * &s + n(12) * &u + n(48) + &m,
        n(-6) * &s - n(24) + n(28),
        n(-6) * &s - n(24),
        n(12) * &s + n(48) + &m,
        n(12) * &s + n(48),
        n(12) * &s + n(48) + &m,
        n(-7) * &s - n(28) + &m,
    ];
    let lost = [-24, 69, 75, 69, -24];
    let seventh = written_out();
    same!(
        (
            seventh.len(),
            3 * seventh.iter().filter(|row| row.instead.is_some()).count()
        ),
        (right.len(), LOSSES)
    );
    for (i, (row, wanted)) in seventh.iter().zip(right).enumerate() {
        same!(
            value(row.text.replace(marker()).with(n(0))),
            Ok(wanted.expand()),
            "{}",
            row.form
        );
        if let Some(instead) = &row.instead {
            let by_hand = value(row.text.clone()).map_err(|unread| eyre!("{unread:?}"))?;
            same!((by_hand - instead).expand(), n(lost[i]), "{}", row.form);
        }
        same!(
            row.instead.is_some(),
            row.predicted == PLANNER,
            "{}",
            row.form
        );
    }
    // every text has a value and the marker in it, and the names meet where they are written so
    let all = rows();
    same!(3 * all.len(), ROWS);
    for row in &all {
        let by_hand = value(row.text.clone())
            .map_err(|unread| eyre!("{unread:?}: {}, {}", row.form, row.name))?;
        holds!(
            by_hand.contains_symbol(marker()),
            "{}, {}, {}",
            row.kind,
            row.form,
            row.name
        );
        let one_name = row.form.starts_with("one name")
            || row.kind == CANCEL
            || row.kind == WRITTEN && !row.form.ends_with("names apart")
            || row.kind == RULES && !row.form.ends_with("names apart");
        same!(
            meets(&row.text),
            one_name,
            "{}, {}, {}",
            row.kind,
            row.form,
            row.name
        );
    }
    assert_eq!(wrong, 0, "values by hand that are not as written");
    Ok(())
}
