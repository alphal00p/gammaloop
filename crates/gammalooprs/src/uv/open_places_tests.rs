//! One name for two sums at the steps that multiply texts out, move closed factors or put them back. Each text is handed
//! to the step itself. Either the step refuses it, or the algebra that reads the result does, or the value is that of the
//! same text with a name for each sum.

use std::{
    collections::{BTreeMap, HashMap},
    panic::{AssertUnwindSafe, catch_unwind},
    sync::Arc,
};

use eyre::{Result, eyre};
use idenso::{CookMode, CookSettings, color::CS, tensor::SymbolicTensor};
use spenso::{
    bracket,
    network::tags::SPENSO_TAG,
    structure::{
        abstract_index::{AIND_SYMBOLS, AbstractIndex},
        representation::{Minkowski, RepName},
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    function, symbol,
};
use vakint::{VakintExpression, VakintTerm};

use crate::{
    initialisation::test_initialise,
    utils::GS,
    uv::{
        approx::{
            coefficient_alias::loop_scalar_exponents,
            integrated::Integrated,
            local_4d,
            open_slots::{self, RTerm, TableTerm},
            prefactor::{self, Coefficient, PipelineSizes},
            streamed,
        },
        blocks::{ColourGroup, colour_in_basis},
        evaluation::RootChannels,
        index_guards::{Silent, Watch, counts},
        lorentz::{self, LorentzCtx, SpectatorAliases},
        open_contractions_tests::direct,
    },
};

/// The charts of the labels of a prefactor's slots, of a table and of a normal form.
const SLOT_CHART: i64 = 65_535;
const TABLE_CHART: i64 = 65_534;
const NORMAL_CHART: i64 = 65_533;

/// What a step makes of its text; `true` for the text with one name, `false` for the one with a name for each sum.
type Step<'a> = Box<dyn Fn(bool) -> Result<Atom> + 'a>;
type Read<'a> = &'a dyn Fn(&Atom) -> Result<Atom>;

/// A step with its text.
pub(in crate::uv) struct Case<'a> {
    what: &'a str,
    /// Who refuses the text, a part of the refusal.
    by: &'a str,
    step: Step<'a>,
    /// Whether the text has a value: with a name three times it has none.
    has_value: bool,
    read: Read<'a>,
}

impl<'a> Case<'a> {
    pub(in crate::uv) fn new(
        what: &'a str,
        by: &'a str,
        read: Read<'a>,
        step: impl Fn(bool) -> Result<Atom> + 'a,
    ) -> Self {
        let step = Box::new(step);
        Self {
            what,
            by,
            step,
            has_value: true,
            read,
        }
    }

    pub(in crate::uv) fn without_a_value(mut self) -> Self {
        self.has_value = false;
        self
    }

    /// Who refuses the text, or the value it gets.
    fn outcome(&self) -> Result<String> {
        let first = |error: eyre::Report| {
            let text = format!("{error:#}").replace('\n', " ");
            text.chars().take(260).collect::<String>()
        };
        let watch = Watch::start("G");
        let made = catch_unwind(AssertUnwindSafe(|| (self.step)(true)));
        let made = match made {
            Err(_) => return Ok("the program stops at the step".into()),
            Ok(Err(error)) => return Ok(format!("refused by the step: {}", first(error))),
            Ok(Ok(made)) => made,
        };
        if let Err(error) = watch.finish() {
            return Ok(format!("refused at the end of the graph: {}", first(error)));
        }
        let _watch = Watch::start("G");
        let value = match catch_unwind(AssertUnwindSafe(|| (self.read)(&made))) {
            Err(_) => return Ok("the program stops behind the step".into()),
            Ok(Err(error)) => return Ok(format!("refused behind the step: {}", first(error))),
            Ok(Ok(value)) => value,
        };
        if !self.has_value {
            return Ok(format!("WRONG, a value for a broken text: {value}"));
        }
        let right = (self.read)(&(self.step)(false)?)?;
        Ok(if (&value - &right).expand().is_zero() {
            format!("right: {right}")
        } else {
            format!("WRONG: {value} for {right}")
        })
    }
}

/// Each text is refused by the one named, or has its right value; no text gets another one without a word.
pub(in crate::uv) fn check(cases: &[Case<'_>]) -> Result<()> {
    let mut others = Vec::new();
    for case in cases {
        let outcome = case
            .outcome()
            .unwrap_or_else(|error| format!("NO RIGHT VALUE: {error:#}"));
        println!("OPEN | {} | {outcome}", case.what);
        if case.has_value
            && let Err(error) = (case.step)(false).and_then(|made| (case.read)(&made))
        {
            others.push(format!("{}: the right text: {error:#}", case.what));
        }
        if !outcome.contains(case.by) {
            others.push(format!("{}: {outcome}", case.what));
        }
    }
    assert!(others.is_empty(), "{}", others.join("\n"));
    Ok(())
}

pub(in crate::uv) fn name(n: i64) -> Atom {
    function!(GS.hedgeaind, n, 1)
}

pub(in crate::uv) fn bar(label: &Atom) -> Atom {
    Minkowski {}.new_rep(4).to_symbolic([label.clone()])
}

pub(in crate::uv) fn full(label: &Atom) -> Atom {
    Minkowski {}.new_rep(GS.dim).to_symbolic([label.clone()])
}

pub(in crate::uv) fn q(n: i64, slot: Atom) -> Atom {
    function!(GS.emr_mom, n, slot)
}

fn compact(n: i64) -> Atom {
    q(n, Minkowski {}.new_rep(4).to_symbolic([]))
}

pub(in crate::uv) fn x() -> Atom {
    Atom::var(symbol!("open_places_tests::x"))
}

/// `Q_i(name) Q_{i+1}(name)`.
pub(in crate::uv) fn pair(i: i64, name: &Atom, slot: fn(&Atom) -> Atom) -> Atom {
    q(i, slot(name)) * q(i + 1, slot(name))
}

/// `(Q1.Q2 + x)^2`, as a power or as a product.
pub(in crate::uv) fn square(one_name: bool, slot: fn(&Atom) -> Atom) -> Atom {
    let sum = |n: i64| pair(1, &name(n), slot) + x();
    sum(1) * sum(if one_name { 1 } else { 2 })
}

/// `(Q1.Q2 + x) (Q1.Q2 + 2 x)`, which is no power.
fn two_sums(one_name: bool) -> Atom {
    let other = name(if one_name { 1 } else { 2 });
    (pair(1, &name(1), full) + x()) * (pair(1, &other, full) + x() * 2)
}

/// `(Q1.Q2 + x) Q3.Q4`.
fn beside(one_name: bool, slot: fn(&Atom) -> Atom) -> Atom {
    let other = name(if one_name { 1 } else { 2 });
    (pair(1, &name(1), slot) + x()) * pair(3, &other, slot)
}

/// Vakint's momenta as momenta of edges: `p(n, slot)` as `Q(n, slot)`, `k(n, slot)` as `Q(70 + n, slot)`.
fn as_edges(value: &Atom) -> Atom {
    let s = &vakint::symbols::S;
    value.replace_map(|part, _, out| {
        if let AtomView::Fun(f) = part
            && f.get_nargs() == 2
            && let Ok(n) = i64::try_from(f.get(0))
        {
            if f.get_symbol() == s.p {
                **out = q(n, f.get(1).to_owned());
            } else if f.get_symbol() == s.k {
                **out = q(70 + n, f.get(1).to_owned());
            }
        }
    })
}

fn vakint_term(numerator: Atom) -> VakintExpression {
    VakintExpression(vec![VakintTerm {
        integral: x(),
        numerator,
        vectors: Vec::new(),
    }])
}

/// The text as Idenso reads it, and in the notation of the scalar products if `dots`.
fn inferred(text: &Atom, dots: bool) -> Result<Atom> {
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let mut tensor = SymbolicTensor::infer_indexed(cooking.try_cook(text.as_view())?)?;
    if dots {
        tensor = tensor.to_dots()?;
    }
    Ok(cooking.uncook(tensor.expression().as_view()))
}

fn pairs(terms: &[(Atom, Atom)]) -> Atom {
    terms
        .iter()
        .fold(Atom::Zero, |sum, (one, other)| sum + one * other)
}

/// The algebra after the integration, which reads the value of a node.
pub(in crate::uv) fn algebra(lorentz: &LorentzCtx) -> impl Fn(&Atom) -> Result<Atom> + '_ {
    |value| Ok(lorentz.after_integration(value.clone())?.expand())
}

/// The local step, the notation of the scalar products and the inference.
#[test]
fn one_name_for_two_sums_in_the_local_step_and_in_the_notation() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let read = algebra(&lorentz);
    let local = lorentz.local_algebra();
    let t = Atom::var(GS.rescale);
    let second = |one_name: bool| name(if one_name { 1 } else { 2 });
    check(&[
        Case::new(
            "a factor whose orders cancel",
            "order of a factor",
            &read,
            |one| {
                let squares = q(1, full(&name(1))).pow(2) * q(2, full(&second(one))).pow(2);
                let pair = pair(1, &name(1), full);
                let text =
                    square(one, full) / &t - squares / &t - x() * 2 * pair / &t - x().pow(2) / &t;
                local_4d::taylor_at_unit_scale(&text, &local, 0)
            },
        ),
        // with one name only the lowest order cancels, and what is left starts one order too high
        Case::new(
            "a factor whose lowest order cancels",
            "order of a factor",
            &read,
            |one| {
                let squares = q(1, full(&name(1))).pow(2) * q(2, full(&second(one))).pow(2);
                let pair = pair(1, &name(1), full);
                let text =
                    square(one, full) / &t - squares / &t - x() * 2 * pair / &t - x().pow(2) / &t
                        + x();
                local_4d::taylor_at_unit_scale(&text, &local, 0)
            },
        ),
        Case::new(
            "a series of closed factors",
            "split_product",
            &read,
            |one| local_4d::taylor_at_unit_scale(&(square(one, full) / &t), &local, 0),
        ),
        Case::new(
            "to_dots below a power",
            "in front of a scalar product",
            &read,
            |one| {
                let dot = |name: &Atom| {
                    function!(SPENSO_TAG.dot, pair(3, name, bar) * compact(1), compact(2))
                };
                inferred(&(dot(&name(1)) * dot(&second(one))), true)
            },
        ),
        Case::new(
            "brackets, a closed pair in each",
            "more than two",
            &read,
            |one| {
                let text = bracket!(pair(1, &name(1), bar)) * bracket!(pair(3, &second(one), bar));
                inferred(&text, false)
            },
        ),
        Case::new(
            "a bracket with a closed sum beside a pair",
            "refused behind the step",
            &read,
            |one| {
                let text = bracket!(pair(1, &name(1), bar) + x()) * pair(3, &second(one), bar);
                inferred(&text, false)
            },
        ),
        Case::new(
            "a power of a vector with a closed pair",
            "right",
            &read,
            |one| {
                let vector = |name: &Atom| pair(1, name, bar) * compact(3) + compact(4);
                let text = if one {
                    vector(&name(1)).pow(2)
                } else {
                    function!(SPENSO_TAG.dot, compact(3), compact(3))
                        * pair(1, &name(1), bar)
                        * pair(1, &name(2), bar)
                        + pair(1, &name(1), bar)
                            * 2
                            * function!(SPENSO_TAG.dot, compact(3), compact(4))
                        + function!(SPENSO_TAG.dot, compact(4), compact(4))
                };
                inferred(&text, false)
            },
        ),
    ])
}

/// The numerator on its way to the integration and back.
#[test]
fn one_name_for_two_sums_around_the_integration() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let read = algebra(&lorentz);
    let s = &vakint::symbols::S;
    let expanded = |text: &Atom, limit: usize| {
        let mut sum = Atom::Zero;
        streamed::expand_in_pieces_by(text.as_view(), limit, false, &mut |piece| {
            sum += piece;
            Ok(())
        })?;
        Ok(sum)
    };
    let collected = |numerator: Atom| -> Result<Atom> {
        let terms = prefactor::collect(&vakint_term(numerator))?;
        Ok(terms
            .iter()
            .flat_map(|term| &term.groups)
            .fold(Atom::Zero, |sum, (_, _, prefactor)| sum + prefactor))
    };
    check(&[
        Case::new(
            "the expansion of the integrand",
            "integrand",
            &read,
            |one| expanded(&square(one, bar), usize::MAX),
        ),
        Case::new(
            "the expansion of the integrand in pieces",
            "integrand",
            &read,
            |one| expanded(&beside(one, bar), 1),
        ),
        Case::new(
            "a loop momentum in a power in an argument",
            "right",
            &read,
            |one| {
                let dot = |a: &Atom, b: &Atom| function!(SPENSO_TAG.dot, a, b);
                let k = function!(s.k, 1, Minkowski {}.new_rep(4).to_symbolic([]));
                if !one {
                    let k = compact(71);
                    return Ok(dot(&k, &compact(1)).pow(2) * dot(&compact(2), &compact(3)));
                }
                let text = dot(&(dot(&k, &compact(1)).pow(2) * compact(2)), &compact(3));
                let mut aliases = SpectatorAliases::default();
                let embedded = lorentz.before_canonicalize(text, &mut aliases)?;
                Ok(as_edges(&lorentz.restore_spectators(embedded, &aliases)))
            },
        ),
        Case::new(
            "external momenta put back",
            "refused behind the step",
            &read,
            |one| {
                let p = |i: i64, n: i64| function!(s.p, i, bar(&name(n)));
                let sum = |n: i64| p(1, n) * p(2, n) + x();
                let mut aliases = SpectatorAliases::default();
                let text = sum(1) * sum(if one { 1 } else { 2 });
                let hidden = lorentz.before_canonicalize(text, &mut aliases)?;
                Ok(as_edges(
                    &lorentz.restore_spectators(collected(hidden)?, &aliases),
                ))
            },
        ),
        Case::new("two sums in the numerator", "numerator", &read, |one| {
            collected(square(one, full))
        }),
        Case::new(
            "a name three times in the numerator",
            "numerator",
            &read,
            |_| collected(q(1, full(&name(1))).pow(2) * q(2, full(&name(1)))),
        )
        .without_a_value(),
        // the reduction, by Vakint or by the table of the vacuum integrals, gets no loop momentum with such a name in a slot
        Case::new(
            "a fourth power of a loop momentum",
            "numerator",
            &read,
            |one| {
                let k = |n: i64| function!(s.k, 1, full(&name(n))).pow(2);
                collected(k(1) * k(if one { 1 } else { 2 }))
            },
        ),
        Case::new(
            "a square of a loop momentum with the label of a vector",
            "numerator",
            &read,
            |_| collected(function!(s.k, 1, full(&name(1))).pow(2) * q(1, full(&name(1)))),
        )
        .without_a_value(),
        Case::new(
            "an inverse scalar product",
            "power of a scalar product",
            &read,
            |_| {
                let dot = function!(s.dot, function!(s.p, 1), function!(s.p, 2));
                Ok(as_edges(&prefactor::external_dots_in_components(
                    &dot.pow(-1),
                    62_000,
                )))
            },
        )
        .without_a_value(),
        Case::new(
            "an inverse square of a scalar product",
            "power of a scalar product",
            &read,
            |_| {
                let dot = function!(s.dot, function!(s.p, 1), function!(s.p, 2));
                Ok(as_edges(&prefactor::external_dots_in_components(
                    &dot.pow(-2),
                    62_000,
                )))
            },
        )
        .without_a_value(),
    ])
}

/// The prefactor with its table, and the coefficients behind their aliases.
#[test]
fn one_name_for_two_sums_in_a_prefactor_and_its_table() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let read = algebra(&lorentz);
    let label = |chart: i64, n: i64| full(&function!(GS.uvaind, chart, n));
    let integral = function!(symbol!("open_places_tests::integral"), 1);
    let powers = |view: AtomView<'_>| -> Result<Atom> {
        let powers = loop_scalar_exponents(view, 2).ok_or_else(|| eyre!("no loop scalars"))?;
        let head = symbol!("open_places_tests::kk");
        Ok(powers.into_iter().fold(Atom::num(1), |all, ((i, j), n)| {
            all * function!(head, i, j).pow(n)
        }))
    };
    let same = |value: &Atom| Ok(value.clone());
    check(&[
        Case::new(
            "a prefactor times a term of the table",
            "prefactor and table",
            &read,
            |one| {
                let term = RTerm {
                    coefficient: Atom::num(1),
                    factors: Vec::new(),
                    written_coefficient: Atom::num(1),
                    written: pair(1, &name(1), full),
                    slots_ok: true,
                };
                let table = TableTerm {
                    exponents: Vec::new(),
                    args: Vec::new(),
                    metrics: Vec::new(),
                    coefficient: Atom::num(1),
                    clean: true,
                    rest: Atom::num(1),
                    pairing: 0,
                    objects: pair(3, &name(if one { 1 } else { 2 }), full),
                };
                let terms =
                    open_slots::reduced_fallback(&lorentz, &Arc::new(vec![term]), 0, &table)?;
                Ok(pairs(&terms))
            },
        ),
        // the table's own label stands in the prefactor
        Case::new(
            "a prefactor contracted with a table",
            "refused behind the step",
            &read,
            |one| {
                let bound = label(TABLE_CHART, 0);
                let (a, b) = (label(SLOT_CHART, 0), label(SLOT_CHART, 1));
                let own = if one { bound.clone() } else { full(&name(1)) };
                let prefactor = q(1, a) * q(2, b) * q(3, own.clone()) * q(4, own);
                let slots = spenso::tensor_symbol!("gammalooprs::prefactor_slots");
                let table = function!(slots, &bound, &bound);
                Ok(pairs(&prefactor::contract(
                    &table,
                    2,
                    &prefactor,
                    &|value| value,
                )?))
            },
        ),
        Case::new(
            "a coefficient with the label of a normal form",
            "coefficient",
            &read,
            |one| {
                let own = label(NORMAL_CHART, 0);
                let own = if one { own } else { full(&name(2)) };
                let coefficient = Coefficient {
                    done: HashMap::from([(
                        pair(3, &name(1), full),
                        vec![q(1, own.clone()) * q(2, own)],
                    )]),
                    fallback: Vec::new(),
                    old: Vec::new(),
                };
                let terms = vec![(
                    integral.clone(),
                    Vec::new(),
                    BTreeMap::from([(Vec::new(), coefficient)]),
                )];
                let (sizes, channels) =
                    (&mut PipelineSizes::default(), &mut RootChannels::default());
                let (value, aliases) =
                    prefactor::aliased_expression(terms, &lorentz, sizes, 2, channels)?;
                let value = Atom::from(value)
                    .replace(integral.clone())
                    .with(Atom::num(1));
                Ok(Integrated::restore_numerator(
                    aliases.restore(&value, 2)?,
                    0,
                ))
            },
        ),
        Case::new(
            "two squares of loop momenta",
            "no loop scalars",
            &same,
            |one| {
                let s = &vakint::symbols::S;
                let dot = |n: i64| {
                    let label = function!(s.dot_dummy_ind, n);
                    function!(s.k, 1, &label) * function!(s.k, 2, &label)
                };
                powers((dot(7) * dot(if one { 7 } else { 8 })).as_view())
            },
        ),
    ])
}

/// The algebra behind the integration, the projection and the colour basis.
#[test]
fn one_name_for_two_sums_behind_the_integration() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let read = algebra(&lorentz);
    let group = ColourGroup::su(3).map_err(|error| eyre!("{error:?}"))?;
    let fundamental = |label: &Atom| function!(symbol!("spenso::cof"), 3, label);
    let dual = |label: &Atom| function!(AIND_SYMBOLS.dind, fundamental(label));
    let adjoint = |n: i64| function!(symbol!("spenso::coad"), 8, name(n));
    let dummy = |n: usize| Atom::from(AbstractIndex::Dummy(n));
    let same = |value: &Atom| Ok(value.clone());
    check(&[
        Case::new("a sum of poles", "counterterm", &read, |one| {
            crate::uv::literal_zero_if_vanishing(square(one, full))
        }),
        Case::new(
            "a product of sums, monomial by monomial",
            "refused behind the step",
            &read,
            |one| {
                let mut out = Vec::new();
                lorentz::tensor_monomials(two_sums(one).as_view(), &mut out);
                Ok(pairs(&out))
            },
        ),
        Case::new(
            "a product of sums in the algebra",
            "refused by the step",
            &read,
            |one| lorentz.after_integration(two_sums(one)),
        ),
        Case::new(
            "a power of a sum in the projection",
            "projected constant",
            &read,
            |one| lorentz.projected_constant(&square(one, bar)),
        ),
        Case::new(
            "a colour factor with the names of the basis",
            "colour projection",
            &same,
            |one| {
                let [a, b, c] = [1, 2, 3].map(|n| dummy(if one { 9500 + n } else { 500 + n }));
                let t = |n: i64, i: &Atom, j: &Atom| {
                    function!(CS.t, adjoint(n), fundamental(i), dual(j))
                };
                Ok(colour_in_basis(&(t(1, &a, &b) * t(2, &b, &c) * t(3, &c, &a)), group)?.0)
            },
        ),
        // how often the inner name of the basis stands in a term
        Case::new(
            "an open colour label with a name of the basis",
            "colour basis",
            &same,
            |one| {
                let word = |open: &Atom, inner: &Atom| {
                    function!(CS.t, adjoint(1), fundamental(open), dual(inner))
                        * function!(CS.t, adjoint(2), fundamental(inner), dual(&name(9)))
                };
                colour_in_basis(&word(&name(8), &name(7)), group)?;
                let open = if one { dummy(9001) } else { name(8) };
                let value = colour_in_basis(&word(&open, &name(7)), group)?.0;
                let terms: Vec<_> = match value.as_view() {
                    AtomView::Add(sum) => sum.iter().collect(),
                    term => vec![term],
                };
                let most = terms.iter().map(|term| {
                    let mut times = 0;
                    term.visitor(&mut |part| {
                        times += i64::from(part == dummy(9001).as_view());
                        true
                    });
                    times
                });
                Ok(Atom::num(most.max().unwrap_or(0)))
            },
        ),
    ])
}

/// The steps that would change a text without a word: each counts its texts, those with a summed name, and refuses one
/// name for two sums under its own name.
#[test]
fn the_silent_steps_count_their_texts() -> Result<()> {
    test_initialise()?;
    let local = direct()?.local_algebra();
    let group = ColourGroup::su(3).map_err(|error| eyre!("{error:?}"))?;
    let s = &vakint::symbols::S;
    let k = |i: i64, n: i64| function!(s.k, i, function!(s.dot_dummy_ind, n));
    // a sum is one factor for the step
    let taylor = |sum: Atom| {
        local_4d::taylor_at_unit_scale(&(sum / Atom::var(GS.rescale) + x()), &local, 0).map(drop)
    };
    let loops = |numerator: Atom| {
        loop_scalar_exponents(numerator.as_view(), 2);
        Ok(())
    };
    let colour = |open: Atom| {
        let slot = |label: &Atom| function!(symbol!("spenso::cof"), 3, label);
        let t = |n: i64, i: &Atom, j: &Atom| {
            let adjoint = function!(symbol!("spenso::coad"), 8, name(n));
            function!(
                CS.t,
                adjoint,
                slot(i),
                function!(AIND_SYMBOLS.dind, slot(j))
            )
        };
        colour_in_basis(&(t(1, &open, &name(7)) * t(2, &name(7), &name(9))), group).map(drop)
    };
    let dot = |n: i64| k(1, n) * k(2, n);
    type Text<'a> = (&'static str, Box<dyn Fn() -> Result<()> + 'a>, [u64; 4]);
    let texts: [Text<'_>; 10] = [
        ("order of a factor", Box::new(|| taylor(x())), [1, 0, 0, 0]),
        (
            "order of a factor",
            Box::new(|| taylor(pair(1, &name(1), full))),
            [1, 1, 0, 0],
        ),
        (
            "order of a factor",
            Box::new(|| taylor(square(false, full))),
            [1, 1, 1, 0],
        ),
        (
            "order of a factor",
            Box::new(|| taylor(square(true, full))),
            [1, 1, 1, 1],
        ),
        (
            "loop scalar products",
            Box::new(|| loops(Atom::num(1))),
            [1, 0, 0, 0],
        ),
        (
            "loop scalar products",
            Box::new(|| loops(dot(7) * dot(8))),
            [1, 1, 0, 0],
        ),
        (
            "loop scalar products",
            Box::new(|| loops((dot(7) + 1).pow(2))),
            [1, 1, 1, 0],
        ),
        (
            "loop scalar products",
            Box::new(|| loops(dot(7).pow(2))),
            [1, 1, 0, 1],
        ),
        ("colour basis", Box::new(|| colour(name(8))), [1, 1, 0, 0]),
        (
            "colour basis",
            Box::new(|| colour(Atom::from(AbstractIndex::Dummy(9001)))),
            [1, 1, 0, 1],
        ),
    ];
    for (at, (place, step, expected)) in texts.iter().enumerate() {
        let watch = Watch::start("G");
        let made = step();
        let [asked, with_summed, summed_in_a_bracket, refused] = *expected;
        assert_eq!(
            counts().silent,
            BTreeMap::from([(
                *place,
                Silent {
                    asked,
                    with_summed,
                    summed_in_a_bracket,
                    refused
                }
            )]),
            "text {at}"
        );
        let end = made.and(watch.finish());
        match end {
            Ok(()) => assert_eq!(refused, 0, "text {at}"),
            Err(error) => assert!(
                refused == 1 && format!("{error:#}").contains(place),
                "text {at}: {error:#}"
            ),
        }
    }
    Ok(())
}
