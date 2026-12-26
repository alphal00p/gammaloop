//! Comparison of BMHV keys BY VALUE through the engine's own functions, for
//! the integration tests (shared with `#[path = "helpers/by_value.rs"] mod by_value;`).
//!
//! An expected value written in an older form (couplings as `UFO::GC_*` symbols, full external
//! objects `dot(P(mink(d)), P(mink(d)))`, Idenso's Levi-Civita tensor, ...) is brought into the
//! engine's key form by the engine itself:
//! [`gammalooprs::uv::blocks::couplings_written_in_parameters`] (the forest's map of the couplings
//! into the model's input parameters) and [`gammalooprs::uv::blocks::keys_in_building_blocks`] (the
//! scheme's canonical form, the building blocks, the Levi-Civita tensor with `epsilon^{0123} = +1`,
//! the colour basis). Two values are equal when their difference expands to zero, or when the
//! difference is zero in the engine's canonical form (the rule of the record comparison tool,
//! `compare_records.rs` `values_equal`). Nothing here reads or pins the written text, so a test
//! that uses it survives the next change of the written form; a VALUE difference fails it.
#![allow(dead_code)]

use std::collections::{BTreeMap, BTreeSet};

use gammalooprs::{model::Model, utils::GS, uv::UVgenerationSettings};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

/// Keys `(r, k)`: the coefficient of `eta^r eps^-k`.
pub type Keys = BTreeMap<(u32, u32), Atom>;

/// How two values were found equal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// The expanded difference is zero.
    ExpandedDifferenceZero,
    /// The difference is zero in the engine's canonical form.
    CanonicalDifferenceZero,
    /// Different.
    Different,
}

/// `value` (any written form) in the engine's form: couplings in the model's
/// input parameters, then the key writer's canonical form.
pub fn in_engine_form(settings: &UVgenerationSettings, model: &Model, value: &Atom) -> Atom {
    let in_parameters = gammalooprs::uv::blocks::couplings_written_in_parameters(model, value)
        .unwrap_or_else(|error| panic!("couplings in parameters of {value}: {error:?}"));
    gammalooprs::uv::blocks::keys_in_building_blocks(
        settings,
        model,
        &Keys::from([((0, 0), in_parameters)]),
    )
    .unwrap_or_else(|error| panic!("the engine's key form of {value}: {error:?}"))
    .remove(&(0, 0))
    .unwrap_or(Atom::Zero)
}

/// Whether `actual` (the engine's form) equals `expected` (any written form)
/// as a value; see the module.
pub fn verdict(
    settings: &UVgenerationSettings,
    model: &Model,
    actual: &Atom,
    expected: &Atom,
) -> Verdict {
    let expected = gammalooprs::uv::blocks::couplings_written_in_parameters(model, expected)
        .unwrap_or_else(|error| panic!("couplings in parameters of {expected}: {error:?}"));
    let difference = (actual - &expected).expand();
    if difference.is_zero() {
        return Verdict::ExpandedDifferenceZero;
    }
    if in_engine_form(settings, model, &difference).is_zero() {
        Verdict::CanonicalDifferenceZero
    } else {
        Verdict::Different
    }
}

/// Panics with both values unless `actual` equals `expected` by value.
pub fn assert_value(
    settings: &UVgenerationSettings,
    model: &Model,
    actual: &Atom,
    expected: &Atom,
    what: &str,
) {
    let found = verdict(settings, model, actual, expected);
    assert!(
        found != Verdict::Different,
        "{what}: different values\n  actual   {actual}\n  expected {expected}\n  expected in the engine's form {}\n  difference in the engine's form {}",
        in_engine_form(settings, model, expected),
        in_engine_form(settings, model, &(actual - expected).expand()),
    );
}

/// Panics unless every key of `actual` equals the same key of `expected` by
/// value (a key missing on one side counts as zero there).
pub fn assert_keys(
    settings: &UVgenerationSettings,
    model: &Model,
    actual: &Keys,
    expected: &Keys,
    what: &str,
) {
    let all: BTreeSet<(u32, u32)> = actual.keys().chain(expected.keys()).copied().collect();
    for key in all {
        let zero = Atom::Zero;
        assert_value(
            settings,
            model,
            actual.get(&key).unwrap_or(&zero),
            expected.get(&key).unwrap_or(&zero),
            &format!("{what}, key (r {}, k {})", key.0, key.1),
        );
    }
}

/// The value `sum_{(r,k)} eta^r eps^-k c[r,k]` of `keys`.
pub fn value_of(keys: &Keys, eta: Symbol) -> Atom {
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in keys {
        value +=
            coefficient * Atom::var(eta).pow(*r as i64) / Atom::var(GS.dim_epsilon).pow(*k as i64);
    }
    value.expand()
}

/// The keys of `value`, a polynomial in `eta` and `1/eps` (every term
/// `c eta^r eps^-k`, `r, k >= 0`); zero keys dropped. Panics on a positive
/// power of `eps` or a negative power of `eta`.
pub fn keys_of(value: &Atom, eta: Symbol) -> Keys {
    let expanded = value.expand();
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        view if expanded.is_zero() => {
            let _ = view;
            Vec::new()
        }
        view => vec![view],
    };
    let power = |term: AtomView<'_>, symbol: Symbol| -> i64 {
        let factor_power = |factor: AtomView<'_>| -> i64 {
            match factor {
                AtomView::Var(v) if v.get_symbol() == symbol => 1,
                AtomView::Pow(p) => {
                    let (base, exponent) = p.get_base_exp();
                    match base {
                        AtomView::Var(v) if v.get_symbol() == symbol => i64::try_from(exponent)
                            .unwrap_or_else(|_| panic!("a power of {symbol:?} in {term}")),
                        _ => 0,
                    }
                }
                _ => 0,
            }
        };
        match term {
            AtomView::Mul(product) => product.iter().map(factor_power).sum(),
            other => factor_power(other),
        }
    };
    let mut keys = Keys::new();
    for term in terms {
        let r = power(term, eta);
        let k = -power(term, GS.dim_epsilon);
        assert!(r >= 0 && k >= 0, "a term eta^{r} eps^{} in {value}", -k);
        let coefficient =
            (term.to_owned() / Atom::var(eta).pow(r) * Atom::var(GS.dim_epsilon).pow(k)).expand();
        let entry = keys.entry((r as u32, k as u32)).or_insert(Atom::Zero);
        *entry = (&*entry + coefficient).expand();
    }
    keys.retain(|_, value| !value.is_zero());
    keys
}

/// The four-dimensional (physical) projection of `value` BY VALUE: the value
/// in the engine's key form ([`in_engine_form`]), every term that holds a
/// hatted object dropped. The hatted objects are named by the engine
/// (`blocks::phat_symbol`, `blocks::ghat_symbol`, the embedding `PiHat`) and
/// by the hatted dimension `hat` of the scheme. Equal values have equal
/// projections; compare projections with [`verdict`] or [`assert_value`].
pub fn four_dimensional(
    settings: &UVgenerationSettings,
    model: &Model,
    value: &Atom,
    hat: Symbol,
) -> Atom {
    let engine = in_engine_form(settings, model, value).expand();
    let hatted = [
        hat,
        gammalooprs::uv::blocks::phat_symbol(),
        gammalooprs::uv::blocks::ghat_symbol(),
        idenso::dirac::BMHV.hat,
    ];
    let terms: Vec<AtomView<'_>> = match engine.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        _ if engine.is_zero() => Vec::new(),
        view => vec![view],
    };
    let mut kept = Atom::Zero;
    for term in terms {
        if !hatted.iter().any(|symbol| term.contains_symbol(*symbol)) {
            kept += term.to_owned();
        }
    }
    kept.expand()
}

/// `value` with each coupling `(name, target)` set to `target` BY VALUE: a
/// value written by the engine holds the coupling as the engine writes it
/// ([`gammalooprs::uv::blocks::couplings_written_in_parameters`]); that
/// expression must be linear in one input parameter `x` that no other listed
/// coupling holds (asserted), and `x` is replaced by `x target / w` (`w` the
/// written coupling), so the coupling becomes `target` whatever its written
/// form. A value that still holds the symbol `UFO::<name>` has it replaced
/// as well.
pub fn set_couplings(model: &Model, value: &Atom, couplings: &[(&str, Atom)]) -> Atom {
    let written: Vec<(Atom, Atom)> = couplings
        .iter()
        .map(|(name, _)| {
            let symbol = Atom::var(symbolica::symbol!(format!("UFO::{name}")));
            let w = gammalooprs::uv::blocks::couplings_written_in_parameters(model, &symbol)
                .unwrap_or_else(|error| panic!("{name} in parameters: {error:?}"));
            (symbol, w)
        })
        .collect();
    let parameters_of = |w: &Atom| -> Vec<Symbol> {
        let mut out: Vec<Symbol> = w
            .get_all_symbols(false)
            .into_iter()
            .filter(|symbol| symbol.get_name().starts_with("UFO::"))
            .collect();
        out.sort_by_key(|symbol| symbol.get_name().to_owned());
        out
    };
    let mut out = value.clone();
    for (index, ((name, target), (symbol, w))) in couplings.iter().zip(&written).enumerate() {
        out = out.replace(symbol.clone()).with(target.clone());
        if w == symbol {
            continue;
        }
        let parameters = parameters_of(w);
        assert_eq!(parameters.len(), 1, "{name} = {w}: one input parameter");
        let x = parameters[0];
        assert!(
            ((w.derivative(x) * Atom::var(x)) - w).expand().is_zero(),
            "{name} = {w} is linear in its parameter"
        );
        for (other, (_, v)) in written.iter().enumerate() {
            assert!(
                other == index || !v.contains_symbol(x),
                "{name}: its parameter is in another coupling set here ({v})"
            );
        }
        out = out.replace(Atom::var(x)).with(Atom::var(x) * target / w);
    }
    out.expand()
}

/// The engine's written building blocks (`blocks::written_blocks`, key forms
/// `bmhv_blocks/*`) decoded back into the embeddings by their definitions
/// (`blocks::pbar_symbol` ...): `pbar(i, mu) = PiBar(mu, mink(4, x)) P(i,
/// mink(4, x))`, `phat(i, mu) = PiHat(mu, mink(hat, y)) P(i, mink(hat, y))`,
/// `gbar(mu, nu) = PiBar(mu, mink(4, x)) PiBar(nu, mink(4, x))`, `ghat`
/// likewise, `levi_civita = i epsilon` (`blocks::convert_idenso_levi_civita`:
/// `epsilon_idenso = -i levi_civita`); every summed label fresh. For a test
/// whose own reduction reads embeddings (the same value; only the naming is
/// undone, through the engine's symbols).
pub fn decoded(value: &Atom, hat: Symbol) -> Atom {
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::function;
    let blocks = (
        gammalooprs::uv::blocks::pbar_symbol(),
        gammalooprs::uv::blocks::phat_symbol(),
        gammalooprs::uv::blocks::gbar_symbol(),
        gammalooprs::uv::blocks::ghat_symbol(),
        gammalooprs::uv::blocks::levi_civita_symbol(),
    );
    let next = std::cell::Cell::new(0usize);
    let fresh = || {
        let n = next.get();
        next.set(n + 1);
        Atom::var(symbolica::symbol!(format!("by_value::x{n}")))
    };
    let slot = |dimension: Atom, label: &Atom| Minkowski {}.to_symbolic([dimension, label.clone()]);
    let (bar, hat_embedding) = (idenso::dirac::BMHV.bar, idenso::dirac::BMHV.hat);
    value.expand().replace_map(|view, _, out| {
        let AtomView::Fun(f) = view else {
            return;
        };
        let head = f.get_symbol();
        let args: Vec<Atom> = f.iter().map(|a| a.to_owned()).collect();
        let space = |barred: bool| if barred { Atom::num(4) } else { Atom::var(hat) };
        if (head == blocks.0 || head == blocks.1) && args.len() == 2 {
            let barred = head == blocks.0;
            let x = fresh();
            **out = function!(
                if barred { bar } else { hat_embedding },
                &args[1],
                slot(space(barred), &x)
            ) * function!(GS.external_mom, &args[0], slot(space(barred), &x));
        } else if (head == blocks.2 || head == blocks.3) && args.len() == 2 {
            let barred = head == blocks.2;
            let embedding = if barred { bar } else { hat_embedding };
            let x = fresh();
            **out = function!(embedding, &args[0], slot(space(barred), &x))
                * function!(embedding, &args[1], slot(space(barred), &x));
        } else if head == blocks.4 {
            let builder = args.iter().fold(
                symbolica::atom::FunctionBuilder::new(*idenso::epsilon::EPSILON_SYMBOL),
                |b, a| b.add_arg(a),
            );
            **out = Atom::i() * builder.finish();
        }
    })
}
