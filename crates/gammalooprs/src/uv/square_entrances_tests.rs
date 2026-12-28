//! The square of a Dirac word at the five entrances of the algebra behind the integration, three that hand their value on
//! as it is and two that ask for its canonical form first. Two kinds of word: a name summed inside the base (barred
//! letters), and a full letter that joins the copies beside a projector. The reference reduces each copy alone, with
//! names of its own, and contracts the product; three of its values are also known by hand. The canonical form is no
//! protection: a power with a name summed inside is refused there, and the entrance goes on with the power as it stands.

use std::panic::{AssertUnwindSafe, catch_unwind};

use eyre::{Result, eyre};
use idenso::{
    CookMode, CookSettings,
    dirac::{AGS, BmhvSpaces, GammaScheme, GammaSimplifySettings},
    representations::Bispinor,
    tensor::{AlgebraSettings, SymbolicTensor},
};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{Minkowski, RepName},
    trace,
};
use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    function, symbol,
};

use crate::{
    initialisation::test_initialise,
    utils::GS,
    uv::{approx::integrated::simplify, blocks, open_contractions_tests::direct},
};

fn hat() -> Symbol {
    symbol!("UFO::dh")
}

/// The letters of a word: a barred or a full gamma on the slot with this name, or the projectors.
#[derive(Clone, Copy)]
enum Letter {
    Barred(i64),
    Full(i64),
    Minus,
    Plus,
}
use Letter::{Barred, Full, Minus, Plus};

fn slot(full: bool, name: i64) -> Atom {
    let dimension = if full {
        Atom::var(GS.dim)
    } else {
        Atom::num(4)
    };
    Minkowski {}.to_symbolic([dimension, function!(GS.hedgeaind, name, 1)])
}

/// The trace of `letters`, every name shifted by `shift`.
fn word(letters: &[Letter], shift: i64) -> Atom {
    let gamma = |full, name: i64| {
        function!(
            AGS.gamma,
            SPENSO_TAG.chain_in,
            SPENSO_TAG.chain_out,
            slot(full, name + shift)
        )
    };
    let bare = |head| function!(head, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
    let letters: Vec<Atom> = letters
        .iter()
        .map(|letter| match *letter {
            Barred(name) => gamma(false, name),
            Full(name) => gamma(true, name),
            Minus => bare(AGS.projm),
            Plus => bare(AGS.projp),
        })
        .collect();
    trace!(Bispinor {}.to_symbolic([Atom::num(4)]); letters)
}

/// The slots that stand once in the word: they join the copies.
fn joined(letters: &[Letter]) -> Vec<(bool, i64)> {
    let slots: Vec<(bool, i64)> = letters
        .iter()
        .filter_map(|letter| match *letter {
            Barred(name) => Some((false, name)),
            Full(name) => Some((true, name)),
            Minus | Plus => None,
        })
        .collect();
    let once = |slot: &(bool, i64)| slots.iter().filter(|other| *other == slot).count() == 1;
    slots.iter().copied().filter(once).collect()
}

fn cooking() -> CookSettings {
    CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true)
}

/// The algebra after the vacuum integration (`BmhvKind::integrated_algebra`).
fn algebra() -> Result<AlgebraSettings> {
    let spaces = BmhvSpaces::new(GS.dim, hat()).map_err(|error| eyre!("{error}"))?;
    Ok(AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    })
}

/// `value` contracted to a number, `d` as `4 + dh` and `dh` as `-2 eps`.
fn number(value: &Atom) -> Result<Atom> {
    let mut value = value.expand();
    for _ in 0..3 {
        let tensor = SymbolicTensor::infer_indexed(cooking().try_cook(value.as_view())?)?
            .simplify_algebra(&algebra()?)?
            .to_dots()?;
        value = cooking().uncook(tensor.expression().as_view()).expand();
    }
    Ok(blocks::split_full(&value, GS.dim, hat())
        .replace(GS.dim)
        .with(Atom::num(4) + Atom::var(hat()))
        .replace(hat())
        .with(Atom::num(-2) * Atom::var(GS.dim_epsilon))
        .expand())
}

fn guarded<T>(run: impl FnOnce() -> Result<T>) -> Result<T> {
    catch_unwind(AssertUnwindSafe(run)).unwrap_or_else(|_| Err(eyre!("the program stops")))
}

fn short(text: impl std::fmt::Display) -> String {
    text.to_string()
        .replace('\n', " ")
        .chars()
        .take(260)
        .collect()
}

/// Whether the canonical form of `value` can be built, as `canonical_key_full` asks for it.
fn canonical(value: &Atom) -> Result<Atom> {
    let cooked = cooking().try_cook(value.as_view())?;
    let form = SymbolicTensor::infer_indexed(cooked)?.canonize()?;
    Ok(cooking().uncook(form.expression().as_view()))
}

#[test]
fn the_square_of_a_word_at_every_entrance() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let algebra = algebra()?;
    // name, letters, the value by hand if it is a number
    let cases: [(&str, Vec<Letter>, Option<i64>); 8] = [
        ("tr(gb^1 gb^2)^2", vec![Barred(1), Barred(2)], Some(64)),
        (
            "tr(gb^m gb^n gb^1 gb_m gb_n gb^2)^2",
            vec![
                Barred(11),
                Barred(12),
                Barred(1),
                Barred(11),
                Barred(12),
                Barred(2),
            ],
            Some(1024),
        ),
        (
            "tr(gb^m gb^n gb^1 gb_m gb_n gb^2 P-)^2",
            vec![
                Barred(11),
                Barred(12),
                Barred(1),
                Barred(11),
                Barred(12),
                Barred(2),
                Minus,
            ],
            Some(256),
        ),
        (
            "tr(gb^m gb^n gb^1 gb_m gb^2 gb^3 gb_n gb^4)^2",
            [11, 12, 1, 11, 2, 3, 12, 4].map(Barred).to_vec(),
            Some(10240),
        ),
        (
            "tr(gb^1 P- g^2 gb^3 P- g^4)^2",
            vec![Barred(1), Minus, Full(2), Barred(3), Minus, Full(4)],
            Some(256),
        ),
        ("tr(g^1 g^2 P+)^2", vec![Full(1), Full(2), Plus], None),
        (
            "tr(gb^m g^1 gb_m gb^2)^2",
            vec![Barred(11), Full(1), Barred(11), Barred(2)],
            None,
        ),
        (
            "tr(gb^m gb^n g^1 gb_m gb_n g^2 P-)^2",
            vec![
                Barred(11),
                Barred(12),
                Full(1),
                Barred(11),
                Barred(12),
                Full(2),
                Minus,
            ],
            None,
        ),
    ];
    type Entrance<'a> = Box<dyn Fn(&Atom) -> Result<Atom> + 'a>;
    let sum = |terms: &[(Atom, Atom)]| {
        terms.iter().fold(Atom::Zero, |sum, (number, structure)| {
            sum + number * structure
        })
    };
    let entrances: [(&str, Entrance<'_>); 5] = [
        (
            "as it is: open_slot_algebra",
            Box::new(|value| lorentz.open_slot_algebra(value)),
        ),
        (
            "as it is: reduce_prefactor",
            Box::new(|value| lorentz.reduce_prefactor(value)),
        ),
        (
            "as it is: after_integration",
            Box::new(|value| lorentz.after_integration(value.clone())),
        ),
        (
            "canonical first: reduce_lorentz_monomial_cached",
            Box::new(|value| {
                let (factor, terms) = lorentz.reduce_lorentz_monomial_cached(value)?;
                Ok(factor * sum(&terms))
            }),
        ),
        (
            "canonical first: reduce_prefactor_unregulated",
            Box::new(|value| Ok(sum(&lorentz.reduce_prefactor_unregulated(value)?))),
        ),
    ];
    let (mut bad, mut lines, mut other_form) = (0, 0, 0);
    for (name, letters, by_hand) in &cases {
        let joined = joined(letters);
        // each copy alone, the second with names of its own; the product is contracted last
        let alone = |shift| simplify(&word(letters, shift), &algebra);
        let metrics = joined.iter().fold(Atom::num(1), |product, (full, name)| {
            product * function!(ETS.metric, slot(*full, *name), slot(*full, name + 50))
        });
        let reference = number(&(alone(0)? * alone(50)? * metrics))?;
        if let Some(by_hand) = by_hand {
            assert_eq!(reference, Atom::num(*by_hand), "{name}: the reference");
        }
        let square = word(letters, 0).pow(2);
        let summed_inside = letters
            .iter()
            .filter(|letter| matches!(letter, Barred(_) | Full(_)))
            .count()
            > joined.len();
        let form = guarded(|| canonical(&square));
        let form_text = match &form {
            Ok(form) => format!("built: {}", short(form)),
            Err(why) => format!("refused: {}", short(format!("{why:#}"))),
        };
        println!("FORM | {name} | a name summed inside {summed_inside} | {form_text}");
        other_form += usize::from(form.is_err() != summed_inside);
        for (entrance, run) in &entrances {
            let verdict = match guarded(|| number(&run(&square)?)) {
                Ok(value) if (&value - &reference).expand().is_zero() => format!("RIGHT {value}"),
                Ok(value) => format!("WRONG {value} instead of {reference}"),
                Err(why) => format!("REFUSED {}", short(format!("{why:#}"))),
            };
            println!("ENTRANCE | {name} | {entrance} | {verdict}");
            lines += 1;
            bad += usize::from(!verdict.starts_with("RIGHT"));
        }
    }
    println!(
        "COUNT | lines {lines} | not right {bad} | the canonical form not as expected {other_form}"
    );
    assert_eq!(bad, 0, "{bad} of {lines} lines are not right");
    assert_eq!(
        other_form, 0,
        "the canonical form is refused for other words than those with a name summed inside"
    );
    Ok(())
}
