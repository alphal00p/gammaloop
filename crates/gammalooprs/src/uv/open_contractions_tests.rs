//! Repeated Lorentz indices that the algebra leaves in a node's value before its poles are cut: a contraction that
//! hides `d = 4 - 2 eps` or `dh = -2 eps` is finished or refused by name, never cut silently. Every expected value is
//! worked out by hand. The cases run through the real reducer ([`LorentzCtx::after_integration`]) and the real key
//! writer ([`LorentzCtx::canonical_keys`]) of the direct method; the cycles also through the settlement alone
//! ([`LorentzCtx::settled`]), since the algebra before it finishes most of them.

use std::collections::BTreeMap;

use eyre::{Result, ensure, eyre};
use idenso::{
    dirac::{AGS, BMHV},
    epsilon::EPSILON_SYMBOL,
    representations::Bispinor,
};
use spenso::{
    chain,
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    shadowing::trace_sym,
    structure::{
        representation::{Lorentz, Minkowski, RepName},
        slot::ParseableAind,
    },
    trace,
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::rational::Rational,
    function, symbol,
};

use crate::{
    initialisation::test_initialise,
    numerator::aind::Aind,
    utils::GS,
    uv::{
        BmhvSchemeSettings, LorentzError, UVgenerationSettings, UvLorentzScheme,
        approx::integrated::DimensionAtTruncation,
        blocks,
        lorentz::{BmhvDirectSettings, DirectOption, LorentzCtx},
        open_contractions::{
            Counting, OpenContractions, Verdict, hides_dimension, readable, refuse_closed_sums,
            refuse_open, verdict,
        },
        settings::VakintSettings,
    },
};

/// The direct method, option A, on the built-in `scalars` model with a regularization block.
pub(super) fn direct() -> Result<LorentzCtx> {
    direct_with(BmhvSchemeSettings::default())
}

/// [`direct`] with settings of its own for the scheme.
pub(super) fn direct_with(bmhv: BmhvSchemeSettings) -> Result<LorentzCtx> {
    direct_for(bmhv, serde_json::json!([]))
}

/// [`direct`] with SU(3) as the group of the colour slots.
pub(super) fn direct_with_colour() -> Result<LorentzCtx> {
    let group = serde_json::json!([{"name": "SU3C", "kind": "SU", "n": 3, "native": "color"}]);
    direct_for(BmhvSchemeSettings::default(), group)
}

fn direct_for(bmhv: BmhvSchemeSettings, gauge_groups: serde_json::Value) -> Result<LorentzCtx> {
    let direct = BmhvDirectSettings {
        direct_option: DirectOption::A,
        bmhv,
        publication_manifest_sha256: None,
    };
    context(UvLorentzScheme::BmhvDirect(direct), gauge_groups)
}

/// The tagged method on the same model.
fn tagged_with(bmhv: BmhvSchemeSettings) -> Result<LorentzCtx> {
    context(UvLorentzScheme::Bmhv(bmhv), serde_json::json!([]))
}

fn context(lorentz_scheme: UvLorentzScheme, gauge_groups: serde_json::Value) -> Result<LorentzCtx> {
    let mut model: serde_json::Value = serde_json::from_str(include_str!(
        "../../../../assets/models/json/scalars/scalars.json"
    ))?;
    model["schema_version"] = serde_json::json!(2);
    model["regularization"] = serde_json::json!({
        "scheme": "BMHV", "epsilon": "eps", "evanescent_tag": "eta", "dimension": "d", "hat_dimension": "dh"
    });
    model["gauge_groups"] = gauge_groups;
    let model =
        crate::model::Model::from_json(&model.to_string()).map_err(|error| eyre!("{error:?}"))?;
    let settings = UVgenerationSettings {
        lorentz_scheme,
        vakint: VakintSettings {
            evaluation_methods: vec!["rustred".into()],
            ..Default::default()
        },
        ..Default::default()
    };
    Ok(LorentzCtx::new(&settings, &model)?)
}

/// A name in `insertion_roles` that no vertex role has is refused in both methods. With a misspelled `breaking` the
/// insertions would be taken for ordinary vertices.
#[test]
fn an_unknown_insertion_role_is_refused() -> Result<()> {
    test_initialise()?;
    let bmhv = |names: &[&str]| BmhvSchemeSettings {
        insertion_roles: names.iter().map(|name| name.to_string()).collect(),
        symbols: None,
        ..Default::default()
    };
    let every = ["tree", "ct_singular", "ct_finite", "breaking", "source"];
    for method in [direct_with, tagged_with] {
        for (names, unknown) in [
            (&["braking"][..], "braking"),
            (&["breaking", "Breaking"], "Breaking"),
            (&[""], ""),
        ] {
            let error = method(bmhv(names))
                .expect_err("an unknown role")
                .to_string();
            assert!(
                error.starts_with(&format!("insertion_roles: unknown vertex role '{unknown}'")),
                "{error}"
            );
        }
        method(bmhv(&every))?;
        method(bmhv(&[]))?;
    }
    Ok(())
}

fn hat() -> Symbol {
    symbol!("UFO::dh")
}

fn slot(dimension: Atom, index: &str) -> Atom {
    Minkowski {}.to_symbolic([
        dimension,
        Atom::var(symbol!(format!("open_contractions_test::{index}"))),
    ])
}

/// A full, a barred and a hatted slot.
fn f(index: &str) -> Atom {
    slot(Atom::var(GS.dim), index)
}

fn b(index: &str) -> Atom {
    slot(Atom::num(4), index)
}

fn h(index: &str) -> Atom {
    slot(Atom::var(hat()), index)
}

/// The spinor slot number `n`.
fn s(n: u16) -> Atom {
    Bispinor {}
        .new_rep(4)
        .to_symbolic([Aind::Hedge(n, 1).to_atom()])
}

fn g(a: &Atom, b: &Atom) -> Atom {
    function!(ETS.metric, a, b)
}

fn gamma(row: u16, column: u16, index: &Atom) -> Atom {
    function!(AGS.gamma, s(row), s(column), index)
}

fn bar(full: &Atom, sub: &Atom) -> Atom {
    function!(BMHV.bar, full, sub)
}

fn hatted(full: &Atom, sub: &Atom) -> Atom {
    function!(BMHV.hat, full, sub)
}

/// The open line `gamma^a gamma^b` from spinor slot `3 n` to `3 n + 2`.
fn line(n: u16, a: &Atom, b: &Atom) -> Atom {
    gamma(3 * n, 3 * n + 1, a) * gamma(3 * n + 1, 3 * n + 2, b)
}

/// `Tr(gamma^a gamma^b)` on the spinor slots `3 n` and `3 n + 1`, as a product of matrices.
fn loop_of(n: u16, a: &Atom, b: &Atom) -> Atom {
    gamma(3 * n, 3 * n + 1, a) * gamma(3 * n + 1, 3 * n, b)
}

/// A gamma matrix inside a chain or a trace.
fn letter(index: &Atom) -> Atom {
    function!(AGS.gamma, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out, index)
}

/// The space of a Dirac trace.
fn spin() -> Atom {
    Bispinor {}.to_symbolic([Atom::num(4)])
}

/// The external vector `P(0)` with the index `slot`.
fn p(slot: &Atom) -> Atom {
    function!(GS.external_mom, 0, slot)
}

/// Three gammas on the open line 0 with a chiral projector: made up, as an open line that a chiral loop's Levi-Civita
/// tensor is contracted with.
fn chiral_line(a: &Atom, b: &Atom, c: &Atom) -> Atom {
    gamma(0, 1, a) * gamma(1, 2, b) * gamma(2, 3, c) * function!(AGS.projm, s(3), s(4))
}

/// `head` as a letter of a word over the Lorentz space.
fn port(head: Symbol) -> Atom {
    function!(head, SPENSO_TAG.chain_in, SPENSO_TAG.chain_out)
}

/// `trace(mink(d), first(in, out), second(in, out))`: what the contraction without a scheme writes for a closed sum of two
/// embeddings with full slots.
fn closed_word(first: Symbol, second: Symbol) -> Atom {
    trace!(
        Minkowski {}.to_symbolic([Atom::var(GS.dim)]),
        port(first),
        port(second)
    )
}

/// The unit matrix on the line `n`.
fn unit(n: u16) -> Atom {
    g(&s(3 * n), &s(3 * n + 2))
}

/// The barred metric between the open indices `mu` and `nu`, summed over `x`.
fn barred_metric(x: &str) -> Atom {
    bar(&f("mu"), &b(x)) * bar(&f("nu"), &b(x))
}

fn coefficient() -> Atom {
    Atom::num((3, 7)) * Atom::var(symbol!("UFO::open_contractions_c"))
}

fn pole(order: i64) -> Atom {
    coefficient() / Atom::var(GS.dim_epsilon).pow(order)
}

/// Whether the engine refused by the name `OpenContraction`.
fn refused(report: &eyre::Report) -> bool {
    report.chain().any(|cause| {
        cause
            .downcast_ref::<LorentzError>()
            .is_some_and(|error| format!("{error:?}").starts_with("OpenContraction"))
    })
}

fn laurent(lorentz: &LorentzCtx, value: &Atom, power: i64) -> Result<Atom> {
    if value.is_zero() {
        return Ok(Atom::Zero);
    }
    let power = Rational::from(power);
    Ok(lorentz
        .epsilon_series(value, 4)?
        .terms()
        .find(|(exponent, _)| *exponent == power)
        .map(|(_, coefficient)| coefficient.clone())
        .unwrap_or_default()
        .expand())
}

/// The coefficients of `eps^-k`, `k = 0 ..= order`, of the reduced `structure * c / eps^order` are `c` times the ones
/// given (every other one zero).
fn closes_to(
    lorentz: &LorentzCtx,
    structure: &Atom,
    order: i64,
    expected: &[(i64, Atom)],
) -> Result<()> {
    let reduced = lorentz.after_integration(structure * pole(order))?;
    has_poles(lorentz, &reduced, order, expected)
}

/// The same for the settlement alone, which has to finish a contraction and to leave none that hides a dimension; the
/// reducer then only turns the barred sums it keeps into their numbers.
fn settles_to(
    lorentz: &LorentzCtx,
    structure: &Atom,
    order: i64,
    expected: &[(i64, Atom)],
) -> Result<()> {
    let counting = Counting::start();
    let settled = lorentz.settled(structure * pole(order))?;
    let counts = counting.finish();
    ensure!(
        counts.finished > 0,
        "the settlement finished nothing: {counts:?}"
    );
    ensure!(
        !hides_dimension(&settled, hat()),
        "a hidden dimension is left: {settled}"
    );
    let reduced = lorentz.after_integration(settled)?;
    has_poles(lorentz, &reduced, order, expected)
}

/// By both ways, for a structure that hides a dimension.
fn both(
    lorentz: &LorentzCtx,
    structure: &Atom,
    order: i64,
    expected: &[(i64, Atom)],
) -> Result<()> {
    closes_to(lorentz, structure, order, expected)?;
    settles_to(lorentz, structure, order, expected)
        .map_err(|error| error.wrap_err("the settlement alone"))
}

fn has_poles(
    lorentz: &LorentzCtx,
    reduced: &Atom,
    order: i64,
    expected: &[(i64, Atom)],
) -> Result<()> {
    for k in 0..=order {
        let hand = expected
            .iter()
            .find(|(power, _)| *power == k)
            .map_or(Atom::Zero, |(_, value)| value.clone());
        let found = laurent(lorentz, reduced, -k)?;
        let difference = (&found - coefficient() * &hand).expand();
        let written = lorentz.canonical_keys(&BTreeMap::from([((0, k as u32), difference)]))?;
        ensure!(
            written.is_empty(),
            "eps^-{k}: found {found}, by hand c * ({hand})"
        );
    }
    Ok(())
}

fn all(results: Vec<(&str, Result<()>)>) {
    let failed: Vec<String> = results
        .into_iter()
        .filter_map(|(name, result)| {
            println!(
                "{name}: {}",
                if result.is_ok() {
                    "as by hand"
                } else {
                    "DIFFERS"
                }
            );
            result.err().map(|error| format!("{name}: {error:?}"))
        })
        .collect();
    assert!(
        failed.is_empty(),
        "{} failed:\n{}",
        failed.len(),
        failed.join("\n")
    );
}

/// Structures in which every single line is reduced and yet a sum over a dimension is left, since the contractions
/// close a cycle over several lines. With `Y` the product of the antisymmetric parts,
/// `gammahat^a gammahat^b (x) gammahat_a gammahat_b = Y + dh 1 (x) 1`: at `c / eps` the pole kept with the open form
/// holds the constant `-2 c 1 (x) 1`.
fn cycles_over_lines() -> Vec<(&'static str, Atom)> {
    vec![
        (
            "two hatted pairs",
            line(0, &h("a"), &h("b")) * line(1, &h("a"), &h("b")),
        ),
        (
            "two hatted pairs, crossed",
            line(0, &h("a"), &h("b")) * line(1, &h("b"), &h("a")),
        ),
        (
            "two full pairs",
            line(0, &f("a"), &f("b")) * line(1, &f("a"), &f("b")),
        ),
        (
            "a full and a hatted pair",
            line(0, &f("a"), &h("b")) * line(1, &f("a"), &h("b")),
        ),
        (
            "three lines in a triangle",
            line(0, &h("a"), &h("b")) * line(1, &h("b"), &h("c")) * line(2, &h("c"), &h("a")),
        ),
    ]
}

#[test]
fn open_contraction_cycles_over_lines_are_refused_before_the_cut() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let mut results = Vec::new();
    for (name, structure) in cycles_over_lines() {
        for order in [1, 2] {
            results.push((
                name,
                match lorentz.after_integration(&structure * pole(order)) {
                    Err(report) if refused(&report) => Ok(()),
                    Err(report) => Err(report.wrap_err("another error")),
                    Ok(value) => Err(eyre!("eps^-{order}: cut silently: {value}")),
                },
            ));
        }
    }
    all(results);
    Ok(())
}

/// No cycle over lines is written. The writer's own algebra orders the gammas of two of them, which sets the hidden `dh`
/// free: there the older guard on a dimension symbol refuses, which stands before the check of the contractions.
#[test]
fn open_contraction_cycles_over_lines_are_refused_by_the_writer() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let guarded = |report: &eyre::Report| {
        report
            .chain()
            .any(|cause| cause.downcast_ref::<DimensionAtTruncation>().is_some())
    };
    let mut results = Vec::new();
    for (name, structure) in cycles_over_lines() {
        let ordered = ["two hatted pairs, crossed", "three lines in a triangle"].contains(&name);
        results.push((
            name,
            match lorentz.canonical_keys(&BTreeMap::from([((0, 1), &structure * coefficient())])) {
                Err(report) if ordered && guarded(&report) => Ok(()),
                Err(report) if !ordered && refused(&report) => Ok(()),
                Err(report) => Err(report.wrap_err("another error")),
                Ok(keys) => Err(eyre!("written silently: {keys:?}")),
            },
        ));
    }
    all(results);
    Ok(())
}

#[test]
fn open_contraction_full_and_hatted_cycles_are_finished_before_the_cut() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let one = || Atom::num(1);
    let split = |x: &str, y: &str| {
        hatted(&f("a"), &h(x)) * hatted(&f("b"), &h(x)) + bar(&f("a"), &b(y)) * bar(&f("b"), &b(y))
    };
    let scalar = Atom::var(symbol!("UFO::open_contractions_x"));
    let cases: Vec<(&str, Atom, i64, Vec<(i64, Atom)>)> = vec![
        (
            "full cycle of 2",
            g(&f("a"), &f("b")).pow(2),
            1,
            vec![(1, Atom::num(4)), (0, Atom::num(-2))],
        ),
        (
            "full cycle of 2 at 1/eps^2",
            g(&f("a"), &f("b")).pow(2),
            2,
            vec![(2, Atom::num(4)), (1, Atom::num(-2))],
        ),
        (
            "hatted cycle of 2",
            g(&h("a"), &h("b")).pow(2),
            1,
            vec![(0, Atom::num(-2))],
        ),
        (
            "hatted cycle of 3",
            g(&h("a"), &h("b")) * g(&h("b"), &h("c")) * g(&h("c"), &h("a")),
            1,
            vec![(0, Atom::num(-2))],
        ),
        (
            "a full cycle with one hatted step",
            hatted(&f("a"), &h("x"))
                * hatted(&f("b"), &h("x"))
                * g(&f("b"), &f("c"))
                * g(&f("c"), &f("a")),
            1,
            vec![(0, Atom::num(-2))],
        ),
        (
            "a product of sums over one pair",
            split("x", "y") * split("z", "w"),
            1,
            vec![(1, Atom::num(4)), (0, Atom::num(-2))],
        ),
        (
            "a cycle inside a power",
            (g(&h("a"), &h("b")) * &scalar).pow(2),
            1,
            vec![(0, Atom::num(-2) * scalar.clone().pow(2))],
        ),
        (
            "a square of a sum",
            (g(&h("a"), &h("b")) + g(&h("a"), &h("b")) * &scalar).pow(2),
            1,
            vec![(0, Atom::num(-2) * (one() + &scalar).pow(2))],
        ),
        // the engine's dummies use one label in two spaces for two indices
        (
            "a hatted cycle beside a barred pair of the same labels",
            barred_metric("a") * g(&h("a"), &h("b")).pow(2),
            1,
            vec![(0, Atom::num(-2) * barred_metric("a"))],
        ),
        (
            "a pair on one line",
            line(0, &h("a"), &h("a")),
            1,
            vec![(0, Atom::num(-2) * unit(0))],
        ),
        (
            "a pair on one line through two metrics",
            line(0, &f("a"), &f("c")) * g(&f("a"), &f("b")) * g(&f("b"), &f("c")),
            1,
            vec![(1, Atom::num(4) * unit(0)), (0, Atom::num(-2) * unit(0))],
        ),
    ];
    all(cases
        .iter()
        .map(|(name, structure, order, hand)| (*name, both(&lorentz, structure, *order, hand)))
        .collect());
    Ok(())
}

/// Embeddings with two full slots. Their closed sums are numbers, `PiHat(a, b)^2 = dh`, `PiBar(a, b)^2 = 4`, `PiBar(a, b)
/// PiHat(a, b) = 0`, also written as a word over the Lorentz space. The reducer gives the number. The settlement cannot
/// read a word and refuses it.
#[test]
fn open_contraction_closed_embeddings_are_numbers_before_the_cut() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let (hat, bar) = (BMHV.hat, BMHV.bar);
    let pair = |first: Symbol, second: Symbol| {
        function!(first, f("a"), f("b")) * function!(second, f("a"), f("b"))
    };
    let cycle = |head: Symbol| {
        function!(head, f("a"), f("b"))
            * function!(head, f("b"), f("c"))
            * function!(head, f("c"), f("a"))
    };
    let dh = || vec![(0, Atom::num(-2))];
    let four = || vec![(1, Atom::num(4))];
    let cases: Vec<(&str, Atom, Vec<(i64, Atom)>)> = vec![
        ("hatted pair", pair(hat, hat), dh()),
        ("barred pair", pair(bar, bar), four()),
        ("one of each", pair(bar, hat), vec![]),
        ("hatted cycle of 3", cycle(hat), dh()),
        ("barred cycle of 3", cycle(bar), four()),
        ("hatted word", closed_word(hat, hat), dh()),
        ("barred word", closed_word(bar, bar), four()),
        ("word with one of each", closed_word(bar, hat), vec![]),
    ];
    let mut results: Vec<(&str, Result<()>)> = cases
        .iter()
        .map(|(name, structure, hand)| (*name, closes_to(&lorentz, structure, 1, hand)))
        .collect();
    results.push((
        "hatted pair, the settlement alone",
        settles_to(&lorentz, &pair(hat, hat), 1, &dh()),
    ));
    for (name, word) in [
        ("hatted word, the settlement alone", closed_word(hat, hat)),
        ("barred word, the settlement alone", closed_word(bar, bar)),
    ] {
        results.push((
            name,
            match lorentz.settled(word * pole(1)) {
                Err(report) if refused(&report) => Ok(()),
                Err(report) => Err(report.wrap_err("another error")),
                Ok(value) => Err(eyre!("not refused: {value}")),
            },
        ));
    }
    all(results);
    Ok(())
}

/// The last look at a written key, in either BMHV scheme: a closed sum of metrics and embeddings in any space and a word
/// over the Lorentz space are refused by name. What a key may hold passes: an open embedding, two that share one barred
/// index, a written metric between the gammas of a line, a barred line, a Levi-Civita tensor.
/// The look itself is called, so the test passes too if the writing of a key does not call it.
#[test]
fn open_contraction_closed_sums_in_a_written_key_are_refused() -> Result<()> {
    test_initialise()?;
    let (hat_head, bar_head) = (BMHV.hat, BMHV.bar);
    let written = |head: Symbol| function!(head, f("mu"), f("nu"));
    for value in [
        written(hat_head).pow(2),
        written(bar_head).pow(2),
        written(bar_head) * written(hat_head),
        written(blocks::gbar_symbol()).pow(2),
        written(blocks::gbar_symbol()) * written(blocks::ghat_symbol()),
        g(&b("a"), &b("b")).pow(2),
        bar(&f("a"), &b("x")) * bar(&f("a"), &b("x")),
        closed_word(hat_head, hat_head),
        closed_word(bar_head, bar_head),
        chain!(f("a"), f("b"), port(bar_head), port(bar_head)),
        // beside an open line, and behind another term
        g(&b("a"), &b("b")).pow(2) * gamma(0, 1, &f("rho")),
    ] {
        for text in [value.clone(), barred_metric("x") + &value * coefficient()] {
            let refusal = refuse_closed_sums(&text, hat(), "test")
                .err()
                .ok_or_else(|| eyre!("not refused: {text}"))?;
            ensure!(refused(&refusal), "{text}: another error: {refusal:?}");
        }
    }
    for value in [
        written(bar_head),
        written(hat_head) * coefficient(),
        barred_metric("x"),
        written(blocks::gbar_symbol()) * line(0, &f("mu"), &f("nu")),
        line(0, &b("a"), &b("b")) * line(1, &b("a"), &b("b")),
        trace!(spin(), letter(&b("a")), letter(&b("b"))) * line(1, &b("a"), &b("b")),
        function!(
            blocks::levi_civita_symbol(),
            f("mu"),
            b("x"),
            b("y"),
            b("z")
        ) * chiral_line(&b("x"), &b("y"), &b("z")),
        p(&b("a")) * gamma(0, 1, &b("a")),
    ] {
        refuse_closed_sums(&value, hat(), "test")
            .map_err(|error| error.wrap_err(format!("{value}")))?;
    }
    Ok(())
}

/// Traces that share both indices with another trace or an open line, in one node and across the cut of a child.
#[test]
fn open_contraction_traces_across_two_subgraphs_are_finished_before_the_cut() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let mut results = vec![
        // Tr(gamma_a gamma_b) Tr(gamma^a gamma^b) = 16 d, hatted 16 dh, barred 64
        (
            "two full traces",
            both(
                &lorentz,
                &(loop_of(0, &f("a"), &f("b")) * loop_of(1, &f("a"), &f("b"))),
                2,
                &[(2, Atom::num(64)), (1, Atom::num(-32))],
            ),
        ),
        (
            "two hatted traces",
            both(
                &lorentz,
                &(loop_of(0, &h("a"), &h("b")) * loop_of(1, &h("a"), &h("b"))),
                2,
                &[(1, Atom::num(-32))],
            ),
        ),
        (
            "two barred traces",
            closes_to(
                &lorentz,
                &(loop_of(0, &b("a"), &b("b")) * loop_of(1, &b("a"), &b("b"))),
                2,
                &[(2, Atom::num(64))],
            ),
        ),
        (
            "an open line and a hatted trace",
            both(
                &lorentz,
                &(line(0, &h("a"), &h("b")) * loop_of(1, &h("a"), &h("b"))),
                2,
                &[(1, Atom::num(-8) * unit(0))],
            ),
        ),
    ];
    // the same with a trace and a chain as Idenso writes them
    let word = trace!(spin(), letter(&h("a")), letter(&h("b")));
    results.push((
        "an open line and a hatted trace atom",
        both(
            &lorentz,
            &(line(0, &h("a"), &h("b")) * &word),
            2,
            &[(1, Atom::num(-8) * unit(0))],
        ),
    ));
    let chain = chain!(s(0), s(2), letter(&h("a")), letter(&h("b")));
    results.push((
        "a chain atom and a hatted trace atom",
        both(
            &lorentz,
            &(chain * word),
            2,
            &[(1, Atom::num(-8) * unit(0))],
        ),
    ));
    // the child's open line is cut at 1/eps with a and b free; its parent closes them with a trace:
    // 4 gamma^a gamma_a = 4 d
    let across = || -> Result<()> {
        let child =
            lorentz.after_integration(line(0, &f("a"), &f("b")) / Atom::var(GS.dim_epsilon))?;
        let cut = laurent(&lorentz, &child, -1)?;
        both(
            &lorentz,
            &(cut * loop_of(1, &f("a"), &f("b"))),
            2,
            &[(2, Atom::num(16) * unit(0)), (1, Atom::num(-8) * unit(0))],
        )
    };
    results.push(("a child's open line closed by its parent's trace", across()));
    all(results);
    Ok(())
}

/// Repeated indices that hide no dimension: barred cycles are plain numbers, and open pairs, single links between two
/// lines and barred cycles over lines stay as they are. Their poles are the ones by hand, and nothing is refused.
#[test]
fn open_contraction_harmless_pairs_keep_their_value() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let same = |structure: Atom| (structure.clone(), vec![(1, structure)]);
    let cases: Vec<(&str, (Atom, Vec<(i64, Atom)>))> = vec![
        (
            "barred cycle of 4",
            (
                g(&b("a"), &b("b"))
                    * g(&b("b"), &b("c"))
                    * g(&b("c"), &b("d"))
                    * g(&b("d"), &b("a")),
                vec![(1, Atom::num(4))],
            ),
        ),
        (
            "barred times hatted",
            (
                bar(&f("a"), &b("x"))
                    * bar(&f("b"), &b("x"))
                    * hatted(&f("a"), &h("y"))
                    * hatted(&f("b"), &h("y")),
                vec![],
            ),
        ),
        ("an open barred metric", same(barred_metric("x"))),
        (
            "an open hatted metric",
            same(hatted(&f("mu"), &h("x")) * hatted(&f("nu"), &h("x"))),
        ),
        (
            "a barred and a hatted metric with one label",
            same(barred_metric("x") * hatted(&f("rho"), &h("x")) * hatted(&f("sigma"), &h("x"))),
        ),
        (
            "one hatted link",
            same(gamma(0, 1, &h("a")) * gamma(3, 4, &h("a"))),
        ),
        (
            "one full link",
            same(gamma(0, 1, &f("a")) * gamma(3, 4, &f("a"))),
        ),
        (
            "two barred pairs",
            same(line(0, &b("a"), &b("b")) * line(1, &b("a"), &b("b"))),
        ),
        (
            "a barred and a hatted pair",
            same(line(0, &b("a"), &h("b")) * line(1, &b("a"), &h("b"))),
        ),
    ];
    all(cases
        .iter()
        .map(|(name, (structure, hand))| (*name, closes_to(&lorentz, structure, 1, hand)))
        .collect());
    Ok(())
}

/// The rule on single monomials.
#[test]
fn open_contraction_rule_on_monomials() -> Result<()> {
    test_initialise()?;
    let single = gamma(0, 1, &h("a")) * gamma(3, 4, &h("a"));
    let (two_barred, two_hatted) = (line(1, &b("a"), &b("b")), line(1, &h("a"), &h("b")));
    let word = |x: &Atom, y: &Atom| trace!(spin(), letter(x), letter(y));
    let levi = |head: Symbol, first: &Atom| function!(head, first, b("x"), b("y"), b("z"));
    let written = blocks::levi_civita_symbol();
    let barred_line = chiral_line(&b("x"), &b("y"), &b("z"));
    let compact = Minkowski {}.to_symbolic([Atom::num(4)]);
    let harmless = [
        barred_metric("x"),
        single.clone(),
        // three words in a row, joined by two edges
        line(0, &h("a"), &h("b")) * gamma(3, 4, &h("a")) * gamma(6, 7, &h("b")),
        // one label in two spaces is two indices when each is used twice
        barred_metric("x") * hatted(&f("rho"), &h("x")) * hatted(&f("sigma"), &h("x")),
        line(0, &b("a"), &h("b")) * line(1, &b("a"), &h("b")),
        // the atoms of words
        word(&b("a"), &b("b")) * &two_barred,
        word(&h("a"), &h("b")) * gamma(3, 4, &h("a")),
        trace_sym(spin(), [letter(&b("a")), letter(&b("b"))]) * &two_barred,
        chain!(s(0), s(2), letter(&h("a"))) * gamma(3, 4, &h("a")),
        // Idenso's tensor on barred slots, the written one also with an open full slot (its barred part), and with a
        // full slot on a gamma of either of two lines: every path is barred
        levi(*EPSILON_SYMBOL, &b("w")) * &barred_line,
        levi(written, &b("w")) * &barred_line,
        levi(written, &f("mu")) * &barred_line,
        levi(written, &f("mu")) * &barred_line * gamma(6, 7, &f("mu")),
        // vectors, written vectors and a slot beside a vector without an index end a path
        p(&h("a")) * gamma(0, 1, &h("a")),
        function!(blocks::phat_symbol(), 0, f("mu")) * gamma(0, 1, &f("mu")),
        function!(BMHV.bar, f("mu"), p(&compact)) * gamma(0, 1, &f("mu")),
        // the written metrics between a gamma each of two lines
        function!(blocks::ghat_symbol(), f("mu"), f("nu"))
            * gamma(0, 1, &f("mu"))
            * gamma(3, 4, &f("nu")),
        function!(blocks::gbar_symbol(), f("mu"), f("nu")) * line(0, &f("mu"), &f("nu")),
    ];
    for value in &harmless {
        assert_eq!(
            verdict(value.as_view(), hat()),
            Verdict::Harmless,
            "{value}"
        );
        assert!(!hides_dimension(value, hat()), "{value}");
        refuse_open(value, hat(), "test")?;
    }
    let lor = |index: &str| {
        Lorentz {}.to_symbolic([
            Atom::num(4),
            Atom::var(symbol!(format!("open_contractions_test::{index}"))),
        ])
    };
    let wide = |n: u16| Bispinor {}.to_symbolic([Atom::num(8), Aind::Hedge(n, 1).to_atom()]);
    let unknown = spenso::tensor_symbol!("open_contractions_test::unknown");
    let open = [
        g(&h("a"), &h("b")).pow(2),
        barred_metric("a") * g(&h("a"), &h("b")).pow(2),
        line(0, &h("a"), &h("a")),
        loop_of(0, &f("a"), &f("b")) * loop_of(1, &f("a"), &f("b")),
        // the same two words joined by a metric step and by one index
        line(0, &f("a"), &f("b")) * line(1, &f("c"), &f("b")) * g(&f("a"), &f("c")),
        // two gammas of one line, joined through a projector and through a unit matrix
        gamma(0, 1, &h("a")) * function!(AGS.projm, s(1), s(2)) * gamma(2, 3, &h("a")),
        gamma(0, 1, &h("a")) * g(&s(1), &s(2)) * gamma(2, 3, &h("a")),
        function!(blocks::ghat_symbol(), f("mu"), f("nu")) * line(0, &f("mu"), &f("nu")),
        // the atoms of words
        word(&h("a"), &h("b")) * &two_hatted,
        trace_sym(spin(), [letter(&h("a")), letter(&h("b"))]) * &two_hatted,
        chain!(s(0), s(2), letter(&h("a")), letter(&h("a"))),
        // a trace over another space
        trace!(
            Bispinor {}.to_symbolic([Atom::num(8)]),
            letter(&b("a")),
            letter(&b("b"))
        ) * &two_barred,
        // a hatted slot in a Levi-Civita tensor, a full one in Idenso's
        levi(written, &h("w")) * &barred_line,
        levi(*EPSILON_SYMBOL, &h("w")) * &barred_line,
        levi(*EPSILON_SYMBOL, &f("w")) * &barred_line,
        // what the rule does not know
        g(&lor("a"), &lor("b")).pow(2),
        function!(AGS.gamma, wide(0), wide(1), b("a")) * gamma(3, 4, &b("a")),
        function!(unknown, b("a")) * gamma(0, 1, &b("a")),
        function!(ETS.metric, b("a")) * gamma(0, 1, &b("a")),
        // words over the Lorentz space, whose summed indices have no label
        closed_word(BMHV.hat, BMHV.hat),
        closed_word(BMHV.bar, BMHV.bar),
        chain!(f("a"), f("b"), port(BMHV.hat), port(BMHV.hat)) * p(&f("a")),
        // used once in each of two spaces, and used three times
        gamma(0, 1, &h("a")) * gamma(3, 4, &f("a")),
        hatted(&f("a"), &h("a")),
        single * gamma(6, 7, &h("a")),
    ]
    .into_iter()
    .chain(cycles_over_lines().into_iter().map(|(_, value)| value));
    for value in open {
        assert!(
            matches!(verdict(value.as_view(), hat()), Verdict::Open(_)),
            "{value}"
        );
        assert!(hides_dimension(&value, hat()), "{value}");
        // hidden behind a harmless term of a sum, with a coefficient
        let sum = barred_metric("x") + &value * pole(1);
        assert!(hides_dimension(&sum, hat()), "{value}");
        let refusal = refuse_open(&sum, hat(), "test").expect_err("a refusal");
        assert!(refused(&refusal), "{refusal:?}");
    }
    Ok(())
}

/// A label that stands once in each of two spaces is refused by the settlement and by the writer's check themselves,
/// though no index of one space repeats there.
#[test]
fn open_contraction_one_label_across_two_spaces_is_refused() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let mut results = Vec::new();
    for (name, value) in [
        ("two lines", gamma(0, 1, &h("a")) * gamma(3, 4, &f("a"))),
        ("an embedding", hatted(&f("a"), &h("a"))),
        ("a gamma and a vector", gamma(0, 1, &b("a")) * p(&f("a"))),
    ] {
        for (site, result) in [
            ("settled", lorentz.settled(value.clone()).map(|_| ())),
            (
                "settled in a sum",
                lorentz
                    .settled(barred_metric("x") + &value * pole(1))
                    .map(|_| ()),
            ),
            ("refuse_open", refuse_open(&value, hat(), "test")),
        ] {
            results.push((
                name,
                match result {
                    Err(report) if refused(&report) => Ok(()),
                    Err(report) => Err(report.wrap_err(format!("{site}: another error"))),
                    Ok(()) => Err(eyre!("{site}: not seen")),
                },
            ));
        }
    }
    all(results);
    Ok(())
}

/// One label for an index in each of two spaces: the settlement gives the summed ones names of their own before the
/// algebra, which stops the program on such a pair otherwise. A free index keeps its label.
#[test]
fn open_contraction_labels_shared_by_two_spaces_get_their_own_names() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    // Tr(gamma_a gammahat_b) Tr(gamma^a gammahat^b) = 16 dh, both indices with the label a
    settles_to(
        &lorentz,
        &(loop_of(0, &f("a"), &h("a")) * loop_of(1, &f("a"), &h("a"))),
        2,
        &[(1, Atom::num(-32))],
    )?;
    let holds = |value: &Atom, slot: &Atom| {
        let mut found = false;
        value.as_view().visitor(&mut |part| {
            found |= part == slot.as_view();
            !found
        });
        found
    };
    let read = |term: &Atom| readable(term.clone(), hat()).map_err(|why| eyre!(why));
    let free = gamma(0, 1, &h("a"));
    let term = &free * barred_metric("a");
    let ready = read(&term)?;
    ensure!(holds(&ready, &h("a")) && !holds(&ready, &b("a")), "{ready}");
    let alone = &free * barred_metric("b");
    ensure!(read(&alone)? == alone, "renamed without need");
    Ok(())
}

/// A made-up key of the form that a chiral loop on an open line gives: the writer contracts the embedding of the open
/// index `mu` into the Levi-Civita tensor, which then has a full slot beside three repeated barred indices. The key is
/// written, not refused.
#[test]
fn open_contraction_written_levi_civita_with_a_full_slot_is_kept() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let tensor = function!(*EPSILON_SYMBOL, b("w"), b("x"), b("y"), b("z"));
    let value =
        bar(&f("mu"), &b("w")) * tensor * chiral_line(&b("x"), &b("y"), &b("z")) * coefficient();
    let written = lorentz.canonical_keys(&BTreeMap::from([((0, 1), value)]))?;
    let key = written
        .get(&(0, 1))
        .ok_or_else(|| eyre!("no key was written"))?;
    let mut full = false;
    key.as_view().visitor(&mut |part| {
        if let AtomView::Fun(tensor) = part
            && tensor.get_symbol() == blocks::levi_civita_symbol()
        {
            full |= tensor.iter().any(|slot| slot == f("mu").as_view());
        }
        true
    });
    ensure!(full, "no full slot in the written tensor: {key}");
    ensure!(
        !lorentz.canonical_keys(&written)?.is_empty(),
        "the written key is not read again"
    );
    Ok(())
}

/// What the settlement does with a sum: harmless monomials come back as they were given, a closed sum over a dimension
/// is contracted, and each is counted; an evaluation inside another one leaves the outer counts alone.
#[test]
fn open_contraction_settlement_counts() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let harmless = barred_metric("x")
        + gamma(0, 1, &h("a")) * gamma(3, 4, &h("a"))
        + line(0, &b("a"), &h("b")) * line(1, &b("a"), &h("b"));
    let counts = |harmless: u64, finished: u64| OpenContractions { harmless, finished };
    let outer = Counting::start();
    assert_eq!(lorentz.settled(harmless.clone())?, harmless);
    {
        let inner = Counting::start();
        let squares = g(&h("a"), &h("b")).pow(2) + barred_metric("x");
        assert_eq!(
            lorentz.settled(squares)?,
            Atom::num(-2) * Atom::var(GS.dim_epsilon) + barred_metric("x")
        );
        assert_eq!(inner.finish(), counts(1, 1));
        // one that returns early
        let _dropped = Counting::start();
        lorentz.settled(barred_metric("x"))?;
    }
    // nothing repeated: nothing counted
    lorentz.settled(gamma(0, 1, &h("a")))?;
    assert_eq!(outer.finish(), counts(3, 0));
    let fresh = Counting::start();
    assert!(fresh.finish().is_empty());
    Ok(())
}
