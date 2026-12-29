//! The BMHV scheme at the Vakint boundary (no graph): split-space numerators
//! through the production steps of the vacuum integration
//! ([`Integrated::evaluate_terms`]: [`LorentzCtx::before_canonicalize`] with
//! the loop-momentum embedding and the alias shield, Vakint's
//! canonicalization, tensor reduction and RustRed with symbolic masters,
//! [`LorentzCtx::restore_spectators`], `restore_numerator` and
//! [`LorentzCtx::after_integration`]).
//!
//! Expected values are read from
//! `tests/resources/uv_bmhv/slice_cases/vakint_boundary.json`, whose
//! `provenance` key names who computed and who verified them.

use std::path::PathBuf;

use eyre::{Result, eyre};
use idenso::tensor::inference::TensorInferenceError;
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{BaseRepName, Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::rational::Rational,
    function, symbol,
};
use vakint::VakintExpression;

use crate::uv::approx::coefficient_alias::vakint_outcomes;
use crate::{
    initialisation::test_initialise,
    utils::{GS, load_generic_model},
    uv::{
        BmhvSchemeSettings, BmhvSymbols, LorentzError, UVgenerationSettings, UvLorentzScheme,
        approx::integrated::{Integrated, vakint_rename},
        lorentz::{LorentzCtx, SpectatorAliases, alias_spectators},
        settings::VakintSettings,
    },
};

/// The scheme's symbols for these tests (no format-2 model is needed: the
/// settings name them).
fn bmhv_settings() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            symbols: Some(BmhvSymbols {
                epsilon: "eps".into(),
                dimension: "d".into(),
                hat_dimension: "dh".into(),
                evanescent_tag: "eta".into(),
            }),
            ..Default::default()
        }),
        vakint: rustred(),
        ..Default::default()
    }
}

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

fn ufo(name: &str) -> Symbol {
    symbol!(format!("UFO::{name}"))
}

fn hat() -> Symbol {
    ufo("dh")
}

fn tag() -> Symbol {
    ufo("eta")
}

fn mass() -> Atom {
    Atom::var(symbol!("uv_bmhv_test::M2"))
}

fn slot(dimension: Atom, index: &str) -> Atom {
    Minkowski {}.to_symbolic([
        dimension,
        Atom::var(symbol!(format!("uv_bmhv_test::{index}"))),
    ])
}

fn compact(dimension: Atom) -> Atom {
    Minkowski {}.to_symbolic([dimension])
}

fn full() -> Atom {
    Atom::var(GS.dim)
}

fn hatted() -> Atom {
    Atom::var(hat())
}

fn barred() -> Atom {
    Atom::num(4)
}

/// The loop momentum `K(n, slot)`.
fn k(n: i64, slot: Atom) -> Atom {
    function!(GS.loop_mom, n, slot)
}

/// The external (boundary) momentum `Q(2, slot)`.
fn q(slot: Atom) -> Atom {
    function!(GS.emr_mom, 2, slot)
}

fn dot(a: Atom, b: Atom) -> Atom {
    function!(SPENSO_TAG.dot, a, b)
}

fn metric(a: Atom, b: Atom) -> Atom {
    function!(ETS.metric, a, b)
}

/// A one-loop tadpole with mass `M2` and propagator power `power`.
fn tadpole(power: i64) -> Atom {
    let s = &vakint::symbols::S;
    function!(
        s.topo,
        function!(
            s.prop,
            1,
            function!(s.edge, 1, 1),
            function!(s.k, 1),
            mass(),
            power
        )
    )
}

/// The equal-mass two-loop sunset with masses `M2`.
fn sunset() -> Atom {
    let s = &vakint::symbols::S;
    let k1 = function!(s.k, 1);
    let k2 = function!(s.k, 2);
    function!(
        s.topo,
        function!(s.prop, 1, function!(s.edge, 1, 2), &k1, mass(), 1)
            * function!(s.prop, 2, function!(s.edge, 2, 1), &k2, mass(), 1)
            * function!(s.prop, 3, function!(s.edge, 1, 2), &k2 - &k1, mass(), 1)
    )
}

/// The production vacuum integration of `numerator` (GammaLoop names) over
/// `topology`.
fn integrate(lorentz: &LorentzCtx, numerator: &Atom, topology: Atom) -> Result<Atom> {
    let settings = rustred().true_settings();
    let integrated = Integrated::new(crate::utils::vakint()?, &settings);
    let expression = VakintExpression::try_from(vakint_rename(numerator.as_view()) * topology)
        .map_err(|error| eyre!("vakint expression: {error}"))?;
    integrated.evaluate_terms(expression, 0, lorentz)
}

/// The coefficient of `epsilon^power` of an integrated value.
fn laurent(lorentz: &LorentzCtx, value: &Atom, power: i64) -> Result<Atom> {
    let series = lorentz.epsilon_series(value, 4)?;
    let power = Rational::from(power);
    Ok(series
        .terms()
        .find(|(exponent, _)| *exponent == power)
        .map(|(_, coefficient)| coefficient.clone())
        .unwrap_or_default()
        .expand())
}

fn bmhv_ctx() -> Result<LorentzCtx> {
    Ok(LorentzCtx::new(
        &bmhv_settings(),
        &load_generic_model("scalars"),
    )?)
}

fn fixture() -> Result<serde_json::Value> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/resources/uv_bmhv/slice_cases/vakint_boundary.json");
    Ok(serde_json::from_str(&std::fs::read_to_string(path)?)?)
}

/// A fixture expression with its symbols bound: `eta` the tag, `M2` the
/// mass, `k2`, `kh2` the Euclidean squares, `h` and `d` as given.
fn fixture_expression(text: &str, bindings: &[(&str, Atom)]) -> Result<Atom> {
    let mut value = Atom::parse(text, "uv_bmhv_fixture", Default::default())
        .map_err(|error| eyre!("fixture expression '{text}': {error}"))?;
    for (name, atom) in bindings {
        value = value
            .replace(Atom::var(symbol!(format!("uv_bmhv_fixture::{name}"))))
            .with(atom.clone());
    }
    Ok(value.expand())
}

/// The scalar products of the boundary momentum, in GammaLoop's form after
/// the algebra, replaced by Euclidean squares: `Q.Q -> -k2`,
/// `Qhat.Qhat -> -kh2`.
fn euclidean(value: &Atom) -> Atom {
    let squares = [
        (full(), Atom::var(symbol!("uv_bmhv_test::k2"))),
        (hatted(), Atom::var(symbol!("uv_bmhv_test::kh2"))),
    ];
    let mut value = value.clone();
    for (dimension, square) in squares {
        value = value
            .replace(dot(q(compact(dimension.clone())), q(compact(dimension))))
            .with(-square);
    }
    value.expand()
}

fn assert_zero(difference: Atom, what: &str, actual: &Atom) {
    assert!(
        difference.expand().is_zero(),
        "{what}: got {actual}, difference {difference}"
    );
}

/// (o1) The seven pieces of the toy's one-loop child (a massive tadpole
/// expanded to degree 2 in the boundary momentum) and their assembly
/// `(khat^2/3 + eta k^2/6 + eta M^2)/eps`; with the calibration of the
/// conventions (`l.l = P + M2`).
#[test]
fn bmhv_boundary_toy_child_pieces_assemble_to_the_exact_pole() -> Result<()> {
    test_initialise()?;
    let lorentz = bmhv_ctx()?;
    let ld = || k(1, compact(full()));
    let qd = || q(compact(full()));
    let lk = || dot(ld(), qd());
    let kk = || dot(qd(), qd());
    let ll = || dot(ld(), ld());
    let lhat2 = || dot(k(1, compact(hatted())), k(1, compact(hatted())));
    let lhatkhat = || dot(k(1, compact(hatted())), q(compact(hatted())));
    let khat2 = || dot(q(compact(hatted())), q(compact(hatted())));

    // Calibration and the integrand-level convention l.l = P + M2, exact.
    let one = integrate(&lorentz, &Atom::one(), tadpole(2))?;
    let with_mass = integrate(&lorentz, &mass(), tadpole(3))?;
    let with_ll = integrate(&lorentz, &ll(), tadpole(3))?;
    assert_zero(
        &with_ll - &one - &with_mass,
        "l.l = P + M2 at the integrand level",
        &with_ll,
    );
    let calibration = laurent(&lorentz, &one, -1)?;
    assert!(!calibration.is_zero());

    let pieces: [(&str, Atom, i64); 7] = [
        ("T1", lhat2(), 2),
        ("T2", lhat2() * lk(), 3),
        ("T3", lhat2() * kk(), 3),
        ("T4", lhat2() * lk().pow(2), 4),
        ("T5", lhatkhat(), 2),
        ("T6", lhatkhat() * lk(), 3),
        ("T7", khat2(), 2),
    ];
    let fixture = fixture()?;
    let bindings = [
        ("eta", Atom::var(tag())),
        ("M2", mass()),
        ("k2", Atom::var(symbol!("uv_bmhv_test::k2"))),
        ("kh2", Atom::var(symbol!("uv_bmhv_test::kh2"))),
    ];
    let mut assembled = Atom::Zero;
    for (name, numerator, power) in pieces {
        let value = integrate(&lorentz, &numerator, tadpole(power))?;
        let ratio = (laurent(&lorentz, &value, -1)? / &calibration).expand();
        let euclidean_pole = -euclidean(&ratio);
        let expected = fixture_expression(
            fixture["toy_child_pieces"][name]
                .as_str()
                .ok_or_else(|| eyre!("fixture piece {name}"))?,
            &bindings,
        )?;
        assert_zero(&euclidean_pole - &expected, name, &euclidean_pole);
        let weight = fixture["toy_child_assembly"]["coefficients"][name]
            .as_i64()
            .ok_or_else(|| eyre!("fixture coefficient {name}"))?;
        assembled += Atom::num(weight) * &euclidean_pole;
    }
    let expected = fixture_expression(
        fixture["toy_child_assembly"]["pole"]
            .as_str()
            .ok_or_else(|| eyre!("fixture pole"))?,
        &bindings,
    )?;
    assert_zero(&assembled - &expected, "toy child", &assembled);
    Ok(())
}

/// (o2) Free boundary vectors in a split space come back with their slots;
/// (o3) open barred and hatted metrics come back.
#[test]
fn bmhv_boundary_keeps_free_split_vectors_and_open_split_metrics() -> Result<()> {
    test_initialise()?;
    let lorentz = bmhv_ctx()?;
    let ll = dot(k(1, compact(full())), k(1, compact(full())));
    let calibration = laurent(
        &lorentz,
        &integrate(&lorentz, &Atom::one(), tadpole(2))?,
        -1,
    )?;
    let spectators = [
        q(slot(hatted(), "nu")),
        q(slot(barred(), "nu")),
        metric(slot(hatted(), "nu"), slot(hatted(), "rho")),
        metric(slot(barred(), "nu"), slot(barred(), "rho")),
    ];
    for spectator in spectators {
        // With and without a loop-momentum factor (`l.l / P^3` has the
        // calibration's pole).
        // The last one is not multiplied out, and its `M2 / P^3` is finite.
        let bracket = &spectator * (mass() + &ll);
        assert!(has_sum_as_factor(&bracket), "{bracket}");
        for (numerator, power) in [(spectator.clone(), 2), (&spectator * &ll, 3), (bracket, 3)] {
            let value = integrate(&lorentz, &numerator, tadpole(power))?;
            let ratio = (laurent(&lorentz, &value, -1)? / &calibration).expand();
            assert_zero(&ratio - &spectator, "split spectator", &ratio);
        }
    }
    Ok(())
}

/// (o4) A loop momentum outside `d` is refused by name by the shield; through
/// the whole preparation it is embedded first, so its square gives the
/// hatted average `dh/d` of the full square instead of the full square.
#[test]
fn bmhv_boundary_refuses_an_unembedded_hatted_loop_momentum() -> Result<()> {
    test_initialise()?;
    let unembedded = vakint_rename(dot(k(1, compact(hatted())), k(1, compact(hatted()))).as_view());
    let refusal = alias_spectators(&unembedded, &mut SpectatorAliases::default()).unwrap_err();
    assert!(
        matches!(refusal, LorentzError::ForeignLoopMomentum { .. }),
        "{refusal}"
    );
    // Through the production preparation: a scalar product written with
    // Vakint's own head (which the embedding passes as an alias) and a
    // hatted loop momentum inside comes back from the embedding unchanged and
    // is refused by the shield after it. (Written with spenso's head, the
    // same product is embedded, `khat.khat = k PiHat PiHat k`: case (o6).)
    let symbols = &vakint::symbols::S;
    let hatted_loop = || function!(symbols.k, 1, compact(hatted()));
    let vakint_dot = function!(symbols.dot, hatted_loop(), hatted_loop());
    let refusal = bmhv_ctx()?
        .before_canonicalize(vakint_dot, &mut SpectatorAliases::default())
        .unwrap_err();
    assert!(
        matches!(
            refusal.downcast_ref::<LorentzError>(),
            Some(LorentzError::ForeignLoopMomentum { .. })
        ),
        "{refusal:?}"
    );
    Ok(())
}

/// (o5) The conventional arm is unchanged by the scheme: an `eta`-free
/// tadpole gives the same value with and without it.
#[test]
fn bmhv_boundary_leaves_eta_free_tadpoles_unchanged() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let conventional = LorentzCtx::new(
        &UVgenerationSettings {
            vakint: rustred(),
            ..Default::default()
        },
        &model,
    )?;
    let bmhv = bmhv_ctx()?;
    let ld = || k(1, compact(full()));
    let qd = || q(compact(full()));
    for (numerator, power) in [
        (Atom::one(), 2),
        (dot(ld(), ld()), 3),
        (dot(ld(), qd()).pow(2), 4),
        (dot(qd(), qd()) * mass(), 3),
    ] {
        let expected = integrate(&conventional, &numerator, tadpole(power))?;
        let actual = integrate(&bmhv, &numerator, tadpole(power))?;
        assert_zero(&actual - &expected, "eta-free tadpole", &actual);
    }
    Ok(())
}

/// (o6) After the preparation every loop momentum is full, also one
/// contracted with a barred or hatted boundary vector, and every alias holds
/// no loop momentum.
#[test]
fn bmhv_boundary_embeds_every_loop_vector() -> Result<()> {
    test_initialise()?;
    let lorentz = bmhv_ctx()?;
    let numerators = [
        dot(k(1, compact(hatted())), q(compact(hatted()))),
        dot(k(1, compact(barred())), q(compact(barred()))),
        k(1, slot(hatted(), "a"))
            * q(slot(hatted(), "a"))
            * dot(k(1, compact(full())), q(compact(full()))),
        k(1, slot(barred(), "a"))
            * k(2, slot(hatted(), "b"))
            * metric(slot(hatted(), "b"), slot(hatted(), "c")),
    ];
    let minkowski = Minkowski::selfless_symbol();
    for numerator in numerators {
        let mut aliases = SpectatorAliases::default();
        let prepared =
            lorentz.before_canonicalize(vakint_rename(numerator.as_view()), &mut aliases)?;
        prepared.as_view().visitor(&mut |part| {
            if let AtomView::Fun(function) = part
                && function.get_symbol() == vakint::symbols::S.k
            {
                part.visitor(&mut |inner| {
                    if let AtomView::Fun(slot) = inner
                        && slot.get_symbol() == minkowski
                    {
                        assert_eq!(
                            slot.iter().next(),
                            Some(full().as_view()),
                            "a loop momentum outside d in {prepared}"
                        );
                    }
                    true
                });
                return false;
            }
            true
        });
    }
    Ok(())
}

/// (o7) Correlated rank-four averages over the two-loop sunset with
/// `v = k + z l`: `<(vhat^2)^2> = h(h+2)/(d(d+2)) <(v^2)^2>` and
/// `<vbar^2 vhat^2> = 4h/(d(d+2)) <(v^2)^2>`, coefficient by coefficient in
/// `z` and in `epsilon` (poles and finite part), with `h = -2 eta` and
/// `d = 4 - 2 epsilon` independent.
#[test]
fn bmhv_boundary_correlated_rank_four_averages() -> Result<()> {
    test_initialise()?;
    let lorentz = bmhv_ctx()?;
    let z = Atom::var(symbol!("uv_bmhv_test::z"));
    let v = |dimension: Atom, index: &str| {
        k(1, slot(dimension.clone(), index)) + &z * k(2, slot(dimension, index))
    };
    let square =
        |dimension: Atom, index: &str| (v(dimension.clone(), index) * v(dimension, index)).expand();
    let reference = integrate(
        &lorentz,
        &(square(full(), "a") * square(full(), "b")).expand(),
        sunset(),
    )?;
    let fixture = fixture()?;
    let bindings = [
        ("h", Atom::num(-2) * Atom::var(tag())),
        ("d", Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon)),
    ];
    for (name, numerator) in [
        ("hat_hat", square(hatted(), "a") * square(hatted(), "b")),
        ("bar_hat", square(barred(), "a") * square(hatted(), "b")),
    ] {
        let factor = fixture_expression(
            fixture["rank_four_averages"][name]
                .as_str()
                .ok_or_else(|| eyre!("fixture {name}"))?,
            &bindings,
        )?;
        let value = integrate(&lorentz, &numerator.expand(), sunset())?;
        let expected = &factor * &reference;
        for power in [-2, -1, 0] {
            let actual = laurent(&lorentz, &value, power)?;
            let wanted = laurent(&lorentz, &expected, power)?;
            assert_zero(&actual - &wanted, name, &actual);
        }
    }
    Ok(())
}

/// A scalar hatted dimension that reaches the expansion in `epsilon` is
/// refused by the existing truncation guard, extended to the scheme's
/// dimensions (`DimensionAtTruncation`). In the forest every scalar `dh` is
/// replaced by `-2 eta` in [`LorentzCtx::after_integration`] before the
/// series, so the guard is the backstop: this calls the scheme's series on
/// an integrated value that still holds one.
#[test]
fn bmhv_truncation_guard_refuses_a_scalar_hatted_dimension() -> Result<()> {
    test_initialise()?;
    let lorentz = bmhv_ctx()?;
    assert!(lorentz.scalar_dimensions().contains(&hat()));
    let value = hatted() / Atom::var(GS.dim_epsilon) + Atom::one();
    // The guard returns the typed error; builds with debug assertions stop
    // at its assertion with the same message first.
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        lorentz.epsilon_series(&value, 2)
    })) {
        Ok(result) => {
            let error = result.unwrap_err();
            assert!(
                error
                    .downcast_ref::<crate::uv::approx::integrated::DimensionAtTruncation>()
                    .is_some(),
                "{error:?}"
            );
        }
        Err(panic) => {
            let message = panic
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| panic.downcast_ref::<&str>().map(|text| text.to_string()))
                .unwrap_or_default();
            assert!(
                cfg!(debug_assertions)
                    && message.contains("dimension symbol present at truncation"),
                "{message}"
            );
        }
    }
    // After the scheme's integration step the hatted dimension is the tag.
    let tagged = lorentz.after_integration(value)?;
    assert!(!tagged.contains_symbol(hat()));
    assert!(tagged.contains_symbol(tag()));
    lorentz.epsilon_series(&tagged, 2)?;
    Ok(())
}

/// The split guard of the BMHV algebra after the integration
/// (`BmhvSchemeSettings::max_split_gammas`): a closed trace of `gamma5` and
/// four full gammas (four splits) is refused by name below the limit and
/// evaluated at it (`Tr(gamma5 g_a g_b g_c g_d)` is a barred Levi-Civita
/// tensor, not zero); a contracted pair counts once; a closed word of full
/// gammas alone is not split under rule alpha and is never refused.
#[test]
fn bmhv_split_limit_refuses_a_long_chiral_word() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let ctx = |limit: usize| -> Result<LorentzCtx> {
        let mut settings = bmhv_settings();
        if let UvLorentzScheme::Bmhv(bmhv) = &mut settings.lorentz_scheme {
            bmhv.max_split_gammas = limit;
        }
        Ok(LorentzCtx::new(&settings, &model)?)
    };
    let gamma = |i: usize, j: usize, index: &str| {
        format!(
            "spenso::gamma(spenso::bis(4,uv_bmhv_test::i{i}),spenso::bis(4,uv_bmhv_test::i{j}),spenso::mink(gammalooprs::dim,uv_bmhv_test::{index}))"
        )
    };
    let parse = |text: String| {
        Atom::parse(&text, "uv_bmhv_test", Default::default())
            .map_err(|error| eyre!("'{text}': {error}"))
    };
    let gamma5 = "spenso::gamma5(spenso::bis(4,uv_bmhv_test::i0),spenso::bis(4,uv_bmhv_test::i1))";
    let refused = |result: Result<Atom>, units: usize, limit: usize| match result {
        Err(error) => assert!(
            matches!(
                error.downcast_ref::<LorentzError>(),
                Some(LorentzError::SplitLimit { units: u, limit: l, .. }) if *u == units && *l == limit
            ),
            "{error:?}"
        ),
        Ok(value) => panic!("not refused at limit {limit}: {value}"),
    };
    // Four distinct full indices next to gamma5.
    let chiral = parse(format!(
        "{gamma5}*{}*{}*{}*{}",
        gamma(1, 2, "a1"),
        gamma(2, 3, "a2"),
        gamma(3, 4, "a3"),
        gamma(4, 0, "a4")
    ))?;
    refused(ctx(3)?.after_integration(chiral.clone()), 4, 3);
    let traced = ctx(4)?.after_integration(chiral)?;
    assert!(!traced.expand().is_zero(), "Tr(gamma5 g_a g_b g_c g_d) = 0");
    // A contracted pair counts once: two units.
    let pairs = parse(format!(
        "{gamma5}*{}*{}*{}*{}",
        gamma(1, 2, "a1"),
        gamma(2, 3, "a2"),
        gamma(3, 4, "a1"),
        gamma(4, 0, "a2")
    ))?;
    refused(ctx(1)?.after_integration(pairs.clone()), 2, 1);
    let _evaluated = ctx(2)?.after_integration(pairs)?;
    // A closed word of full gammas alone: no split, no refusal at limit 1.
    let pure = parse(format!(
        "{}*{}*{}*{}",
        gamma(0, 2, "a1"),
        gamma(2, 3, "a2"),
        gamma(3, 4, "a3"),
        gamma(4, 0, "a4")
    ))?;
    let _evaluated = ctx(1)?.after_integration(pure)?;
    Ok(())
}

/// The BMHV algebra on a closed value in one call, with dot products and
/// canonical dummy labels, the hatted dimension tagged: the form in which
/// two integrated values are compared by value.
fn canonical_bmhv(value: &Atom) -> Result<Atom> {
    use idenso::{
        CookMode, CookSettings,
        dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
        tensor::{AlgebraSettings, SymbolicTensor},
    };
    let spaces = BmhvSpaces::new(GS.dim, hat()).map_err(|error| eyre!("{error}"))?;
    let algebra = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let reduced = SymbolicTensor::infer_indexed(cooking.try_cook(value.expand().as_view())?)?
        .simplify_algebra(&algebra)?
        .to_dots()?
        .canonize()?;
    let reduced = Integrated::dimensionally_regularized(
        &cooking.uncook(reduced.expression().as_view()).expand(),
    );
    Ok(reduced
        .replace(Atom::var(hat()))
        .with(Atom::num(-2) * Atom::var(tag()))
        .expand())
}

/// The split guard counts the full gamma matrices of each distinct Dirac
/// structure, the monomials of tensor objects that the algebra receives one at
/// a time, not the dummy labels of a whole unexpanded product. The value below
/// is one product of nested sums (as Vakint's tensor reduction returns it):
/// `(a + b)` times a trace of `gamma5`, three barred slashed momenta `Q_3, Q_4,
/// Q_5` and a sum of sixteen slashed full momenta `c_j Q^{u_j} gamma_{u_j}`,
/// each with its own dummy label `u_j`, plus a closed word of full gammas with
/// two contracted pairs (every term a scalar: one tensor interface). As one
/// summand it holds sixteen distinct full indices next to `gamma5` (the old
/// count, above the default limit 12); each of its structures holds one. It
/// passes at the default with the value of the algebra applied to the whole
/// expression in one call; the sixteen terms are one structure up to the
/// renaming of `u_j` and are reduced once. The guard still refuses, at the
/// default, one structure of thirteen distinct full indices next to `gamma5`.
#[test]
fn bmhv_split_guard_counts_each_distinct_structure() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let lorentz = LorentzCtx::new(&bmhv_settings(), &model)?;
    assert_eq!(BmhvSchemeSettings::default().max_split_gammas, 12);
    let parse = |text: &str| {
        Atom::parse(text, "uv_bmhv_test", Default::default())
            .map_err(|error| eyre!("'{text}': {error}"))
    };
    let gamma = |i: usize, j: usize, slot: &Atom| -> Result<Atom> {
        parse(&format!(
            "spenso::gamma(spenso::bis(4,uv_bmhv_test::i{i}),spenso::bis(4,uv_bmhv_test::i{j}),{})",
            slot.to_canonical_string()
        ))
    };
    let gamma5 =
        parse("spenso::gamma5(spenso::bis(4,uv_bmhv_test::i0),spenso::bis(4,uv_bmhv_test::i1))")?;
    let scalar = |name: &str| Atom::var(symbol!(format!("uv_bmhv_test::{name}")));
    let mut slashes = Atom::Zero;
    for j in 0..16 {
        let label = format!("u{j}");
        slashes += scalar(&format!("c{j}"))
            * q(slot(full(), &label))
            * gamma(4, 0, &slot(full(), &label))?;
    }
    let chiral = (scalar("a") + scalar("b"))
        * &gamma5
        * gamma(1, 2, &slot(barred(), "v1"))?
        * function!(GS.emr_mom, 3, slot(barred(), "v1"))
        * gamma(2, 3, &slot(barred(), "v2"))?
        * function!(GS.emr_mom, 4, slot(barred(), "v2"))
        * gamma(3, 4, &slot(barred(), "v3"))?
        * function!(GS.emr_mom, 5, slot(barred(), "v3"))
        * slashes;
    let pairs = scalar("e")
        * gamma(5, 6, &slot(full(), "w1"))?
        * gamma(6, 7, &slot(full(), "w2"))?
        * gamma(7, 8, &slot(full(), "w1"))?
        * gamma(8, 5, &slot(full(), "w2"))?;
    let value = chiral + pairs;
    let structures = crate::uv::lorentz::collect_structures(&value);
    assert_eq!(structures.len(), 2, "{structures:?}");
    let collected = lorentz.after_integration(value.clone())?;
    let difference = canonical_bmhv(&(collected.clone() - &value))?;
    assert!(
        difference.is_zero(),
        "per structure: {collected}; difference from the one-call algebra: {difference}"
    );
    assert!(
        !canonical_bmhv(&collected)?.is_zero(),
        "Tr(gamma5 Q3bar Q4bar Q5bar Qslash) and the full word must not vanish"
    );
    // Thirteen distinct full indices in one structure: refused at the default.
    let mut long = gamma5;
    for j in 1..=13 {
        let next = if j == 13 { 0 } else { j + 1 };
        long *= gamma(j, next, &slot(full(), &format!("a{j}")))?;
    }
    match lorentz.after_integration(long) {
        Err(error) => assert!(
            matches!(
                error.downcast_ref::<LorentzError>(),
                Some(LorentzError::SplitLimit {
                    units: 13,
                    limit: 12,
                    ..
                })
            ),
            "{error:?}"
        ),
        Ok(value) => panic!("thirteen full gammas beside gamma5 not refused: {value}"),
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// (x) The classifier counts the degree with barred and hatted slots kept.
// ---------------------------------------------------------------------------

fn toy_model() -> Result<crate::model::Model> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/resources/uv_bmhv/toy_two_loop/toy_model.json");
    Ok(crate::model::Model::from_json(&std::fs::read_to_string(
        path,
    )?)?)
}

/// One loop, three lines of mass `MM`, the numerator on the loop edge.
fn massive_triangle(numerator: &str, model: &crate::model::Model) -> Result<crate::graph::Graph> {
    use crate::graph::parse::IntoFinalizedRuntimeGraph;
    let dot = format!(
        r#"digraph classifier {{
  num = "1";
  overall_factor = "1";
  overall_factor_evaluated = "1";
  projector = "1";
  vA [int_id="V_MMM" dod="0" num="1"];
  vB [int_id="V_MMM" dod="0" num="1"];
  vC [int_id="V_MMM" dod="0" num="1"];
  ext0 [style=invis];
  ext1 [style=invis];
  ext2 [style=invis];
  ext0 -> vA [id=0 dir=none sink="{{ufo_order:0}}" dod="-2" num="1" particle="M"];
  ext1 -> vB [id=1 dir=none sink="{{ufo_order:0}}" dod="-2" num="1" particle="M"];
  vC -> ext2 [id=2 dir=none source="{{ufo_order:0}}" dod="-2" num="1" particle="M"];
  vA -> vB [id=3 dir=none source="{{ufo_order:1}}" sink="{{ufo_order:1}}" dod="0" lmb_id="0" num="{numerator}" particle="M"];
  vB -> vC [id=4 dir=none source="{{ufo_order:2}}" sink="{{ufo_order:1}}" dod="-2" num="1" particle="M"];
  vC -> vA [id=5 dir=none source="{{ufo_order:2}}" sink="{{ufo_order:2}}" dod="-2" num="1" particle="M"];
}}"#
    );
    let mut graphs: Vec<crate::graph::Graph> = dot.as_str().into_finalized_runtime_graph(model)?;
    let mut graph = graphs.remove(0);
    // GammaLoop's DOT reader drops `int_id` when a vertex has `num`; restore
    // the rule as `Graph::from_feynkit` sets it.
    let rule = model.vertex_rule_id("V_MMM")?;
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        vertex.vertex_rule = Some(rule);
    }
    Ok(graph)
}

/// The settings of the classifier case: BMHV with the toy model's symbols,
/// the pole part everywhere, RustRed only.
fn toy_bmhv_settings() -> UVgenerationSettings {
    use crate::uv::{ApproximationType, RenormalizationPrescriptionSettings};
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: rustred(),
        ..Default::default()
    }
}

/// `kbar^2 - khat^2 + m^2` over three massive lines (written with Minkowski
/// squares as `-kbar^2 + khat^2 + m^2`, the Euclidean `kbar^2 - khat^2 + m^2`):
/// with one dummy label for both squares and as compact dot products the
/// degree with every slot cast to `d` is `-2` (the squares cancel) and the
/// conventional classifier drops the support; the BMHV classifier keeps the
/// slots, counts `0`, and the support enters the wood with the pole
/// `(1 + eta/2)/eps` (times the units, `+c` here: three propagators and
/// two Minkowski squares, no external momentum). Controls: different labels
/// and the `PiBar`/`PiHat` embedding form give the same, also with a full
/// second slot in each embedding (`PiHat(a, x) PiHat(b, x) = PiHat(a, b)`).
/// With the second slot of `PiHat` in four dimensions the graph is refused by
/// name.
#[test]
fn bmhv_classifier_keeps_split_slots() -> Result<()> {
    use crate::uv::{
        UltravioletGraph,
        evaluation::{ForestRequest, evaluate_forest},
    };
    use linnet::half_edge::subgraph::SubSetLike;
    test_initialise()?;
    let model = toy_model()?;
    let fixture: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/resources/uv_bmhv/slice_cases/classifier.json"),
    )?)?;
    let square = |dimension: &str, label: &str| {
        format!(
            "Q(3,spenso::mink({dimension},edge(3,{label})))*Q(3,spenso::mink({dimension},edge(3,{label})))"
        )
    };
    let dot = |dimension: &str| {
        format!("spenso::dot(Q(3,spenso::mink({dimension})),Q(3,spenso::mink({dimension})))")
    };
    let embedded = |head: &str, dimension: &str| {
        format!(
            "spenso::{head}(spenso::mink(UFO::d,edge(3,4)),spenso::mink({dimension},edge(3,6)))*Q(3,spenso::mink(UFO::d,edge(3,4)))*spenso::{head}(spenso::mink(UFO::d,edge(3,5)),spenso::mink({dimension},edge(3,6)))*Q(3,spenso::mink(UFO::d,edge(3,5)))"
        )
    };
    let cases = [
        (
            "same label",
            format!("-{}+{}+UFO::MM^2", square("4", "1"), square("UFO::dh", "1")),
            true,
        ),
        (
            "compact dots",
            format!("-{}+{}+UFO::MM^2", dot("4"), dot("UFO::dh")),
            true,
        ),
        (
            "different labels",
            format!("-{}+{}+UFO::MM^2", square("4", "1"), square("UFO::dh", "2")),
            false,
        ),
        (
            "embeddings",
            format!(
                "-{}+{}+UFO::MM^2",
                embedded("PiBar", "4"),
                embedded("PiHat", "UFO::dh")
            ),
            false,
        ),
        (
            "embeddings with full second slots",
            format!(
                "-{}+{}+UFO::MM^2",
                embedded("PiBar", "UFO::d"),
                embedded("PiHat", "UFO::d")
            ),
            false,
        ),
    ];
    let mut settings = toy_bmhv_settings();
    let lorentz = LorentzCtx::new(&settings, &model)?;
    let c = rustred_per_loop_factor();
    let expected_pole = fixture_expression(
        fixture["pole"].as_str().unwrap(),
        &[
            ("eta", Atom::var(tag())),
            ("eps", Atom::var(GS.dim_epsilon)),
        ],
    )?;
    for (name, numerator, cancels_under_the_cast) in cases {
        // The labelled square in dimension 4 is a barred line; the compact
        // dots and the embeddings are admitted without the switch.
        settings
            .lorentz_scheme
            .bmhv_settings_mut()
            .expect("the BMHV scheme")
            .barred_line_indices = numerator.contains(&square("4", "1"));
        let mut graph = massive_triangle(&numerator, &model)?;
        let root = graph.full_filter();
        let support = graph
            .spinneys(&root)
            .into_iter()
            .find(|spinney| !spinney.filter.is_empty())
            .ok_or_else(|| eyre!("{name}: no spinney"))?;
        let cast = graph.compute_dod(&support.filter);
        let kept = graph.compute_dod_with(&support.filter, &|numerator| {
            lorentz.numerator_dimensions(numerator)
        });
        assert_eq!(
            kept,
            fixture["degree"].as_i64().unwrap() as i32,
            "{name}: BMHV degree"
        );
        if cancels_under_the_cast {
            assert_eq!(
                cast,
                fixture["degree_with_every_slot_cast_to_d"]
                    .as_i64()
                    .unwrap() as i32,
                "{name}: degree with the cast"
            );
        }
        let conventional = UVgenerationSettings {
            lorentz_scheme: UvLorentzScheme::default(),
            ..toy_bmhv_settings()
        };
        let conventional_spinneys =
            graph.classified_spinneys(&root, &model, &conventional, &graph.loop_momentum_basis)?;
        assert_eq!(
            conventional_spinneys.iter().any(|s| !s.filter().is_empty()),
            !cancels_under_the_cast,
            "{name}: the conventional classifier"
        );
        let spinneys =
            graph.classified_spinneys(&root, &model, &settings, &graph.loop_momentum_basis)?;
        let entered = spinneys
            .iter()
            .find(|s| !s.filter().is_empty())
            .ok_or_else(|| eyre!("{name}: the support does not enter the wood"))?;
        assert_eq!(entered.dod, 0, "{name}");
        let evaluation = evaluate_forest(&mut graph, &model, &settings, &ForestRequest::default())?;
        let mut value = Atom::Zero;
        for ((r, k), coefficient) in &evaluation.keys {
            value += coefficient * Atom::var(tag()).pow(*r as i64)
                / Atom::var(GS.dim_epsilon).pow(*k as i64);
        }
        assert_zero(
            (&value - &c * &expected_pole).expand(),
            &format!("{name}: pole"),
            &value,
        );
    }
    let opposite = format!(
        "-{}+{}+UFO::MM^2",
        embedded("PiBar", "4"),
        embedded("PiHat", "4")
    );
    let mut graph = massive_triangle(&opposite, &model)?;
    let error = evaluate_forest(&mut graph, &model, &settings, &ForestRequest::default())
        .err()
        .ok_or_else(|| eyre!("an embedding into the opposite space has a value"))?;
    let named = error.chain().any(|cause| {
        matches!(
            cause.downcast_ref::<TensorInferenceError>(),
            Some(TensorInferenceError::OppositeEmbedding { .. })
        ) || matches!(
            cause.downcast_ref::<LorentzError>(),
            Some(LorentzError::IndexName { guard, .. }) if guard.starts_with("opposite embedding")
        )
    });
    assert!(named, "{error:#}");
    Ok(())
}

/// The per-loop factor of GammaLoop's vacuum integrals relative to the
/// oracle's measure `exp(gamma_E eps) d^dk/pi^(d/2)`: Vakint's `MSbar`
/// normalisation over its `FMFTandMATAD` normalisation at one loop and
/// `mu = 1` (its `epsilon^0` coefficient: the ratio is `i/(16 pi^2)` exactly, the series only drops the exponentials written to the power `epsilon`), times the
/// additional normalisation of the settings.
fn rustred_per_loop_factor() -> Atom {
    let parse = |text: &str| Atom::parse(text, "vakint", Default::default()).unwrap();
    let bind = |atom: Atom| {
        atom.replace(parse("n_loops"))
            .with(Atom::num(1))
            .replace(parse("log_mu_sq"))
            .with(Atom::Zero)
    };
    let msbar = bind(parse(
        &vakint::LoopNormalizationFactor::MSbar.to_expression(),
    ));
    let reference = bind(parse(
        &vakint::LoopNormalizationFactor::FMFTandMATAD.to_expression(),
    ));
    let epsilon = parse("eps");
    let AtomView::Var(epsilon) = epsilon.as_view() else {
        unreachable!("eps is a symbol")
    };
    let series = (msbar / reference)
        .series(epsilon.get_symbol(), Atom::Zero, 2)
        .expect("the normalisation ratio has a series");
    let mut leading = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power == 0 {
            leading = coefficient.clone();
        }
    }
    (leading * parse(&rustred().additional_normalization)).expand()
}

/// R*'s plain forest (`RStarPlan::uv_forest`) is classified under the
/// conventional scheme; integrating it under the BMHV scheme would bypass the
/// scheme's classifier and admission, so `Forests::integrate` refuses it.
#[test]
fn bmhv_refuses_to_integrate_a_conventionally_classified_forest() -> Result<()> {
    use crate::{
        finalized_runtime_dot,
        graph::{Graph, parse::IntoFinalizedRuntimeGraph},
        uv::rstar::RStarPlan,
    };
    test_initialise()?;
    let model = load_generic_model("scalars");
    let graph: Graph = finalized_runtime_dot!(
        digraph sunrise {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> A:0 [id=3 sink="{ufo_order:0}"];
            B:1 -> e [id=4 source="{ufo_order:0}"];
            A -> B [id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:2}" sink="{ufo_order:2}"];
            A -> B [id=2 lmb_id=1 source="{ufo_order:3}" sink="{ufo_order:3}"];
        }, &model
    )?;
    let conventional = UVgenerationSettings {
        vakint: rustred(),
        ..Default::default()
    };
    let plan = RStarPlan::with_automatic_edge(&graph, &model, &conventional)?;
    let mut forest = plan.uv_forest(&graph, &bmhv_settings());
    let error = forest
        .integrate(&graph, &model, crate::utils::vakint()?, &bmhv_settings())
        .unwrap_err();
    assert!(
        matches!(
            error.downcast_ref::<LorentzError>(),
            Some(LorentzError::UnsupportedOrchestrator(_))
        ),
        "{error:?}"
    );
    Ok(())
}

/// (viii) A closed full metric `g_d(a, a)` on the loop edge of the massive
/// triangle times `khat^2` is the one-loop `int d khat^2/(k^2+m^2)^3`: under
/// rule alpha the closed full metric is the scalar `d` (`4 - 2 eps` at the
/// series), so the pole is `-2 eta/eps`, not the `(eta^2 - 2 eta)/eps` of
/// `4 + dh`. Written with a Minkowski square as `-g_d(a,a) khat^2` (the
/// Euclidean `d khat^2`); three propagators: `+c` times the oracle.
#[test]
fn bmhv_closed_metric_trace_one_loop() -> Result<()> {
    use crate::uv::evaluation::{ForestRequest, evaluate_forest};
    test_initialise()?;
    let model = toy_model()?;
    let fixture: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/resources/uv_bmhv/slice_cases/metric_trace.json"),
    )?)?;
    let numerator = "-spenso::g(spenso::mink(UFO::d,uv_toy::a),spenso::mink(UFO::d,uv_toy::a))*Q(3,spenso::mink(UFO::dh,edge(3,1)))*Q(3,spenso::mink(UFO::dh,edge(3,1)))";
    let mut graph = massive_triangle(numerator, &model)?;
    let settings = toy_bmhv_settings();
    let evaluation = evaluate_forest(&mut graph, &model, &settings, &ForestRequest::default())?;
    let mut value = Atom::Zero;
    for ((r, k), coefficient) in &evaluation.keys {
        value += coefficient * Atom::var(tag()).pow(*r as i64)
            / Atom::var(GS.dim_epsilon).pow(*k as i64);
    }
    let bindings = [
        ("eta", Atom::var(tag())),
        ("eps", Atom::var(GS.dim_epsilon)),
    ];
    let expected = fixture_expression(fixture["pole"].as_str().unwrap(), &bindings)?;
    let c = rustred_per_loop_factor();
    assert_zero(
        (&value - &c * &expected).expand(),
        "g_d(a,a) times int khat^2/(k^2+m^2)^3",
        &value,
    );
    let wrong = fixture_expression(
        fixture["pole_with_four_plus_dh"].as_str().unwrap(),
        &bindings,
    )?;
    assert!(
        !(&value - &c * &wrong).expand().is_zero(),
        "the closed full metric was read as 4 + dh"
    );
    Ok(())
}

/// (vi) No Levi-Civita contraction before the integration: the local
/// counterterm of both UV limits (growth, the Taylor step `t` with both of its
/// algebra passes; `plain_forest_uv_limit`, which the plain forest calls, first
/// moves the rescaling out of multilinear heads, `uv_limit` is the one R*'s
/// counterterm cache calls) of the massive triangle whose loop edge carries
/// `eps(a,b,c,e) eps(a,b,c,f) kbar_e kbar_f` (four `mink(4)` slots each) still
/// holds the pair of epsilons (every term quadratic in them, as
/// `eps(a,b,c,kbar)^2`) under the BMHV scheme. The conventional scheme
/// writes every index in the full dimension and would multiply the two tensors
/// there, which is no identity of the BMHV scheme: in a process of its own it
/// is stopped by name.
#[test]
fn bmhv_taylor_step_keeps_a_pair_of_four_dimensional_epsilons() -> Result<()> {
    use crate::uv::{
        Spinney, UltravioletGraph,
        approx::{
            UVCtx,
            local_4d::{self, Full4dCts},
        },
        hedge_poset::ForestNode,
    };
    use idenso::epsilon::EPSILON_SYMBOL;
    use linnet::half_edge::subgraph::SubSetLike;
    test_initialise()?;
    let model = toy_model()?;
    let numerator = "spenso::epsilon(spenso::mink(4,uv_toy::a),spenso::mink(4,uv_toy::b),spenso::mink(4,uv_toy::c),spenso::mink(4,uv_toy::e))*spenso::epsilon(spenso::mink(4,uv_toy::a),spenso::mink(4,uv_toy::b),spenso::mink(4,uv_toy::c),spenso::mink(4,uv_toy::f))*Q(3,spenso::mink(4,uv_toy::e))*Q(3,spenso::mink(4,uv_toy::f))";
    // The power of the Levi-Civita tensors in a term: every epsilon replaced
    // by one marker symbol.
    let marker = symbol!("uv_bmhv_test::levi_civita");
    let power = |value: &Atom| -> Option<i64> {
        let marked = value
            .replace(function!(
                *EPSILON_SYMBOL,
                Atom::var(symbol!("uv_bmhv_test::x__"))
            ))
            .with(Atom::var(marker))
            .expand();
        if !marked.contains_symbol(marker) {
            return Some(0);
        }
        let quadratic = (marked / Atom::var(marker).pow(2)).expand();
        (!quadratic.contains_symbol(marker)).then_some(2)
    };
    let conventional = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::default(),
        ..toy_bmhv_settings()
    };
    const CHILD: &str = "UV_TEST_CONVENTIONAL_PAIR";
    let (settings, expected) = if std::env::var_os(CHILD).is_some() {
        (conventional, 0)
    } else {
        let child = std::process::Command::new(std::env::current_exe()?)
            .args(["--exact", "--nocapture"])
            .arg("uv::lorentz_bmhv_tests::bmhv_taylor_step_keeps_a_pair_of_four_dimensional_epsilons")
            .env(CHILD, "1")
            .output()?;
        let said = String::from_utf8_lossy(&child.stderr);
        let name = format!("STOPPED BY NAME: {}", idenso::watch::BARRED);
        assert!(child.status.code() == Some(86) && said.contains(&name), "{said}");
        (toy_bmhv_settings(), 2)
    };
    {
        let graph = massive_triangle(numerator, &model)?;
        let root = graph.full_filter();
        let catalogue =
            graph.classified_spinneys(&root, &model, &settings, &graph.loop_momentum_basis)?;
        let support = catalogue
            .iter()
            .find(|spinney| !spinney.filter().is_empty())
            .ok_or_else(|| {
                eyre!(
                    "{}: the triangle is not divergent",
                    settings.lorentz_scheme.name()
                )
            })?;
        let empty = Spinney::empty(&graph);
        let current = ForestNode {
            spinney: support,
            topo_order: 0,
        };
        let given = ForestNode {
            spinney: &empty,
            topo_order: 0,
        };
        let ctx = UVCtx::new(&graph, &model, &settings);
        let integrand = Full4dCts::from_counterterm_product(Atom::one(), 0);
        let entries = [
            (
                "uv_limit",
                local_4d::uv_limit(&integrand, &ctx, &current, &given, &current, &given)?,
            ),
            (
                "plain_forest_uv_limit",
                local_4d::plain_forest_uv_limit(
                    &integrand, &ctx, &current, &given, &current, &given,
                )?,
            ),
        ];
        for (entry, local) in entries {
            let local = local.atom().expand();
            assert!(
                !local.is_zero(),
                "{} ({entry}): zero local counterterm",
                settings.lorentz_scheme.name()
            );
            assert_eq!(
                power(&local),
                Some(expected),
                "{} ({entry}): epsilons after the Taylor step in {local}",
                settings.lorentz_scheme.name()
            );
        }
    }
    Ok(())
}

/// The BMHV algebra after the integration writes the barred part of a boundary
/// momentum in Idenso's dot form inside the embedding, `PiBar(mink(d, a), Q(2,
/// mink(4)))`. As the counterterm of a child, that momentum is a loop momentum
/// of the parent, whose UV rescaling divides it by `t`, and Symbolica's series
/// in `t` refuses a pole inside the argument of the (not `Linear`) embedding
/// head. In components the rescaled momentum is a factor of its own: the series
/// exists and has the order of the momentum. The rewrite keeps the value
/// (Idenso's BMHV algebra gives the same canonical form), reaches a sum of
/// vectors, a hatted embedding and the Levi-Civita tensor, and leaves `Linear`
/// heads and scalar products alone.
#[test]
fn bmhv_components_let_the_rescaling_reach_a_boundary_momentum() -> Result<()> {
    use crate::uv::lorentz::compact_vectors_in_components;
    use idenso::{
        CookMode, CookSettings,
        dirac::{AGS, BMHV, BmhvSpaces, GammaScheme, GammaSimplifySettings},
        epsilon::EPSILON_SYMBOL,
        tensor::{AlgebraSettings, SymbolicTensor},
    };
    test_initialise()?;
    let t = Atom::var(GS.rescale);
    let a = slot(full(), "a");
    let p = |slot: Atom| function!(GS.emr_mom, 7, slot);
    let rescaled = |value: &Atom| -> Atom {
        value.replace_map(|view, _, out| {
            if let AtomView::Fun(momentum) = view
                && momentum.get_symbol() == GS.emr_mom
                && momentum.get(0) == Atom::num(2).as_view()
            {
                **out = view.to_owned() / &t;
            }
        })
    };
    let canonical = |value: &Atom| -> Result<Atom> {
        let spaces = BmhvSpaces::new(GS.dim, hat())?;
        let algebra = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
            ..Default::default()
        };
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let simplified =
            SymbolicTensor::infer_indexed(cooking.try_cook(value.expand().as_view())?)?
                .simplify_algebra(&algebra)?
                .to_dots()?
                .canonize()?;
        Ok(cooking.uncook(simplified.expression().as_view()).expand())
    };
    // The compact form the algebra writes, before and after the rewrite. A
    // sum of vectors inside an embedding (which Spenso does not parse) is
    // what a parent's momentum routing makes of one boundary momentum; its
    // value is the sum of the embeddings of its terms.
    let b = slot(full(), "b");
    let dot_form = function!(BMHV.bar, &a, q(compact(barred())))
        * function!(
            BMHV.hat,
            &b,
            Atom::num(2) * q(compact(hatted())) - p(compact(hatted()))
        );
    let linear_dot_form = function!(BMHV.bar, &a, q(compact(barred())))
        * (Atom::num(2) * function!(BMHV.hat, &b, q(compact(hatted())))
            - function!(BMHV.hat, &b, p(compact(hatted()))));
    let components = compact_vectors_in_components(&dot_form)?;
    for embedding in [BMHV.bar, BMHV.hat] {
        let mut compact_argument = false;
        components.as_view().visitor(&mut |view| {
            if let AtomView::Fun(function) = view
                && function.get_symbol() == embedding
            {
                compact_argument |= !matches!(function.get(1), AtomView::Fun(slot)
                    if slot.get_symbol() == Minkowski::selfless_symbol() && slot.get_nargs() == 2);
                return false;
            }
            true
        });
        assert!(
            !compact_argument,
            "a compact vector left in {embedding:?}: {components}"
        );
    }
    assert_zero(
        canonical(&components)? - canonical(&linear_dot_form)?,
        "the value of the embeddings",
        &components,
    );
    // The rescaling: refused in the dot form, order 1/t^2 in components.
    assert!(
        rescaled(&dot_form)
            .series(GS.rescale, Atom::Zero, 0)
            .is_err()
    );
    let series = rescaled(&components).series(GS.rescale, Atom::Zero, 0)?;
    assert_eq!(series.get_trailing_exponent(), Rational::from(-2));

    // The Levi-Civita tensor holds compact vectors too.
    let levi_civita = function!(
        *EPSILON_SYMBOL,
        slot(barred(), "a"),
        slot(barred(), "c"),
        q(compact(barred())),
        p(compact(barred()))
    );
    let components = compact_vectors_in_components(&levi_civita)?;
    assert!(
        rescaled(&components)
            .series(GS.rescale, Atom::Zero, 0)
            .is_ok()
    );
    assert_zero(
        canonical(&components)? - canonical(&levi_civita)?,
        "the value of the Levi-Civita tensor",
        &components,
    );

    // Linear heads (a slashed matrix) and scalar products are left alone.
    let linear =
        idenso::gamma!(q(compact(barred()))) * dot(q(compact(barred())), p(compact(barred())));
    assert!(linear.contains_symbol(AGS.gamma));
    assert_eq!(compact_vectors_in_components(&linear)?, linear);
    Ok(())
}

/// The canonical form of the keys under BMHV. The root multiplies its vertex
/// embeddings after the pole part, so a key holds embedding pairs `PiBar(a, x)
/// PiBar(b, x)` whose dummy `x` is labelled by the run: two equal terms may
/// carry two labels, and an auxiliary-mass term that cancels as a value stands
/// twice with opposite signs. On the canonical keys it cancels (C1 reads them),
/// equal terms add up, a relabelled copy gives the same keys as expressions, a
/// compact vector with a scalar factor inside an embedding (what the root's
/// momentum replacement leaves) is read, a closed hatted pair is refused as a
/// scalar dimension, and the conventional scheme returns its keys unchanged.
/// (Key form `bmhv_blocks/2`: the Levi-Civita tensor is written under
/// `gammalooprs::levi_civita`.)
#[test]
fn bmhv_canonical_keys_identify_relabelled_terms() -> Result<()> {
    use std::collections::BTreeMap;

    use crate::uv::records::ForestChecks;
    use idenso::dirac::BMHV;
    test_initialise()?;
    let lorentz = bmhv_ctx()?;
    let a = slot(full(), "a");
    let b = slot(full(), "b");
    let pair = |x: &str| {
        function!(BMHV.bar, &a, slot(barred(), x)) * function!(BMHV.bar, &b, slot(barred(), x))
    };
    let mass = Atom::var(GS.m_uv_vacuum).pow(2);
    let square = dot(q(compact(full())), q(compact(full())));
    let raw = |x: &str, y: &str| -> BTreeMap<(u32, u32), Atom> {
        BTreeMap::from([
            (
                (0, 1),
                &mass * pair(x) - &mass * pair(y) + pair(x) * &square,
            ),
            ((0, 2), pair(x) + pair(y)),
            (
                (1, 1),
                function!(BMHV.bar, &a, -q(compact(barred())))
                    * function!(BMHV.bar, &b, q(compact(barred())))
                    + function!(BMHV.bar, &a, slot(barred(), x))
                        * function!(BMHV.bar, &b, slot(barred(), y))
                        * q(slot(barred(), x))
                        * q(slot(barred(), y)),
            ),
        ])
    };
    let raw_xy = raw("x", "y");
    let canonical = lorentz.canonical_keys(&raw_xy)?;
    // C1 on the raw keys sees the auxiliary mass; on the canonical keys it is gone.
    assert!(ForestChecks::of_keys(&raw_xy).auxiliary_mass);
    assert!(
        ForestChecks::of_keys(&canonical).is_clean(),
        "{canonical:?}"
    );
    // Equal terms with two labels add up; the same keys with other labels are equal as expressions.
    let doubled = lorentz.canonical_keys(&BTreeMap::from([((0, 2), Atom::num(2) * pair("z"))]))?;
    assert_eq!(canonical[&(0, 2)], doubled[&(0, 2)]);
    assert_eq!(lorentz.canonical_keys(&raw("u", "v"))?, canonical);
    assert_eq!(
        canonical[&(0, 1)],
        lorentz.canonical_keys(&BTreeMap::from([((0, 1), pair("w") * &square)]))?[&(0, 1)]
    );
    // The embedding of -q is minus the embedding of q, and the pair of embedded
    // components equals the product of the two embeddings: the key (1, 1) cancels.
    assert!(!canonical.contains_key(&(1, 1)), "{canonical:?}");
    // Levi-Civita pairs: the canonical form keeps the sign of the tensor. Its
    // summed slots relabelled give the same text, two slots swapped with a
    // minus sign give the same text, and two slots swapped without the sign
    // give the opposite of that text (and never the same text).
    let levi_civita = |first: &str, second: &str, sign: i64| -> Result<Atom> {
        let x = if first < second { first } else { second };
        let y = if first < second { second } else { first };
        let key = Atom::num(sign)
            * function!(
                *idenso::epsilon::EPSILON_SYMBOL,
                slot(barred(), first),
                slot(barred(), second),
                slot(barred(), "c"),
                slot(barred(), "e")
            )
            * q(slot(barred(), x))
            * function!(GS.emr_mom, 7, slot(barred(), y));
        let mut canonical = lorentz.canonical_keys(&BTreeMap::from([((1, 1), key)]))?;
        Ok(canonical.remove(&(1, 1)).unwrap_or_default())
    };
    let original = levi_civita("x", "y", 1)?;
    // written under the engine's head (`epsilon^{0123} = +1`), never Idenso's
    assert!(
        original.contains_symbol(crate::uv::blocks::levi_civita_symbol())
            && !original.contains_symbol(*idenso::epsilon::EPSILON_SYMBOL),
        "{original}"
    );
    assert_eq!(levi_civita("u", "v", 1)?, original, "relabelled");
    assert_eq!(
        levi_civita("y", "x", -1)?,
        original,
        "swapped with the sign"
    );
    let swapped = levi_civita("y", "x", 1)?;
    assert_ne!(swapped, original, "swapped without the sign");
    assert!(
        (&swapped + &original).expand().is_zero(),
        "swapped without the sign: {swapped} against {original}"
    );
    // A closed hatted pair is a scalar dimension: refused, never rewritten.
    let hatted = BTreeMap::from([(
        (0, 1),
        function!(BMHV.hat, &a, slot(hatted(), "y"))
            * function!(BMHV.hat, &a, slot(hatted(), "z"))
            * metric(slot(hatted(), "y"), slot(hatted(), "z")),
    )]);
    let refusal = lorentz.canonical_keys(&hatted).unwrap_err();
    assert!(
        refusal
            .downcast_ref::<crate::uv::approx::integrated::DimensionAtTruncation>()
            .is_some(),
        "{refusal:?}"
    );
    // The conventional scheme returns the keys as they are.
    let conventional = LorentzCtx::new(
        &UVgenerationSettings::default(),
        &load_generic_model("scalars"),
    )?;
    assert_eq!(conventional.canonical_keys(&raw_xy)?, raw_xy);
    // The records name the form: versioned under BMHV, raw in the
    // conventional scheme.
    use crate::uv::evaluation::KeyForm;
    assert_eq!(lorentz.key_form(), KeyForm::BMHV_BLOCKS);
    assert_eq!(lorentz.key_form().label(), "bmhv_blocks/2");
    assert_eq!(conventional.key_form(), KeyForm::Raw);
    Ok(())
}

/// The Levi-Civita refusal of the two-loop `B gh_B` graphs (an electron or
/// quark loop with the breaking vertex): the BMHV algebra after a child's
/// integration closes the loop's trace with `gamma5` into a Levi-Civita tensor
/// of a boundary momentum, written compact, `epsilon(Q(6, mink(4)), ..)`; the
/// parent's UV rescaling puts `1/t` inside it, and the local Taylor step
/// refused it ("cannot series expand epsilon(Q(6,mink(4))/t, ..)"). First
/// through `LorentzCtx::after_integration` itself (the call there is what is
/// tested: without it this part fails): its result reaches the rescaling. Then
/// the form of the refused records directly: compact it is refused, in
/// components (`compact_vectors_in_components`) the rescaled momentum is a
/// factor of its own and the series reads it, term by term exact (the tensor is
/// multilinear in its arguments). A head that is not multilinear in a rescaled
/// argument is still refused, by name.
#[test]
fn bmhv_levi_civita_of_a_rescaled_loop_momentum_reaches_the_taylor_step() -> Result<()> {
    use crate::uv::lorentz::compact_vectors_in_components;
    use idenso::epsilon::EPSILON_SYMBOL;
    test_initialise()?;
    let t = Atom::var(GS.rescale);
    let q6 = |slot: Atom| function!(GS.emr_mom, 6, slot);
    let rescaled = |value: &Atom| -> Atom {
        value.replace_map(|view, _, out| {
            if let AtomView::Fun(momentum) = view
                && momentum.get_symbol() == GS.emr_mom
                && momentum.get(0) == Atom::num(6).as_view()
            {
                **out = view.to_owned() / &t;
            }
        })
    };
    // Through `after_integration`: an integrated value with the trace's
    // Levi-Civita tensor contracted with the boundary momentum. The algebra
    // after the integration writes the contraction compact; what
    // `after_integration` returns must reach the rescaling.
    let lorentz = bmhv_ctx()?;
    let integrated = function!(
        *EPSILON_SYMBOL,
        slot(barred(), "k"),
        slot(barred(), "v12"),
        slot(barred(), "v22"),
        slot(barred(), "v32")
    ) * q6(slot(barred(), "k"));
    let after = lorentz.after_integration(integrated)?;
    assert!(after.contains_symbol(*EPSILON_SYMBOL), "{after}");
    let series = rescaled(&after)
        .series(GS.rescale, Atom::Zero, 0)
        .map_err(|error| {
            eyre!("the rescaled result of after_integration is refused: {error} ({after})")
        })?;
    assert_eq!(series.get_trailing_exponent(), Rational::from(-1));

    // The form of the refused records (B gh_B positions 0, 42, 48, 96, 97):
    // three vertex slots of the loop and one compact momentum.
    let levi_civita = function!(
        *EPSILON_SYMBOL,
        q6(compact(barred())),
        slot(barred(), "v12"),
        slot(barred(), "v22"),
        slot(barred(), "v32")
    );
    let Err(refusal) = rescaled(&levi_civita).series(GS.rescale, Atom::Zero, 0) else {
        panic!("the compact form must be refused");
    };
    let refusal = refusal.to_string();
    assert!(
        refusal.contains("cannot series expand") && refusal.contains("epsilon"),
        "{refusal}"
    );
    let components = compact_vectors_in_components(&levi_civita)?;
    assert_ne!(components, levi_civita);
    let series = rescaled(&components).series(GS.rescale, Atom::Zero, 0)?;
    assert_eq!(series.get_trailing_exponent(), Rational::from(-1));
    // Term by term exact: t times the series is the components form itself.
    assert_zero(
        (series.to_atom() * &t).expand() - components.expand(),
        "the expansion of the rescaled Levi-Civita tensor",
        &components,
    );
    // Negative control: a head that is not a multilinear tensor keeps its
    // argument, and the series still refuses it by name.
    let opaque = function!(symbol!("uv_bmhv_test::opaque"), q6(compact(barred())));
    assert_eq!(compact_vectors_in_components(&opaque)?, opaque);
    let Err(refusal) = rescaled(&opaque).series(GS.rescale, Atom::Zero, 0) else {
        panic!("a head that is not multilinear must stay refused");
    };
    let refusal = refusal.to_string();
    assert!(
        refusal.contains("cannot series expand") && refusal.contains("opaque"),
        "{refusal}"
    );
    Ok(())
}

/// The equal-mass two-loop sunset with propagator powers `powers`.
fn sunset_with_powers(powers: [i64; 3]) -> Atom {
    let s = &vakint::symbols::S;
    let k1 = function!(s.k, 1);
    let k2 = function!(s.k, 2);
    function!(
        s.topo,
        function!(s.prop, 1, function!(s.edge, 1, 2), &k1, mass(), powers[0])
            * function!(s.prop, 2, function!(s.edge, 2, 1), &k2, mass(), powers[1])
            * function!(
                s.prop,
                3,
                function!(s.edge, 1, 2),
                &k2 - &k1,
                mass(),
                powers[2]
            )
    )
}

/// `BmhvSchemeSettings::separate_term_calls_above_bytes`: a node whose Vakint
/// expression has several terms (two-loop sunsets with different propagator
/// powers and numerators with barred and hatted loop momenta) gives the same
/// value, coefficient by coefficient in `epsilon`, when its terms are issued
/// as separate calls (`Some(0)`) as in one call (`None`); a threshold above
/// the size keeps the single call; the conventional scheme ignores it.
#[test]
fn bmhv_separate_term_calls_give_the_value_of_one_call() -> Result<()> {
    test_initialise()?;
    let together = bmhv_ctx()?;
    let ctx_with = |threshold: Option<usize>| -> Result<LorentzCtx> {
        let mut settings = bmhv_settings();
        let UvLorentzScheme::Bmhv(scheme) = &mut settings.lorentz_scheme else {
            unreachable!()
        };
        scheme.separate_term_calls_above_bytes = threshold;
        Ok(LorentzCtx::new(&settings, &load_generic_model("scalars"))?)
    };
    let separate = ctx_with(Some(0))?;
    assert!(!together.separate_term_calls(13, usize::MAX));
    assert!(separate.separate_term_calls(2, 0));
    assert!(!separate.separate_term_calls(1, usize::MAX));
    assert!(!ctx_with(Some(1 << 40))?.separate_term_calls(13, 1 << 20));
    let conventional = LorentzCtx::new(
        &UVgenerationSettings {
            vakint: rustred(),
            ..Default::default()
        },
        &load_generic_model("scalars"),
    )?;
    assert!(!conventional.separate_term_calls(13, usize::MAX));

    let z = Atom::var(symbol!("uv_bmhv_test::z"));
    let v = |dimension: Atom, index: &str| {
        k(1, slot(dimension.clone(), index)) + &z * k(2, slot(dimension, index))
    };
    let square =
        |dimension: Atom, index: &str| (v(dimension.clone(), index) * v(dimension, index)).expand();
    let expression = (square(hatted(), "a") * square(barred(), "b")).expand()
        * sunset_with_powers([1, 1, 1])
        + (square(full(), "a") * mass()).expand() * sunset_with_powers([2, 1, 1])
        + square(hatted(), "c") * sunset_with_powers([1, 2, 2]);
    let settings = rustred().true_settings();
    let integrated = Integrated::new(crate::utils::vakint()?, &settings);
    let vakint_expression = || {
        VakintExpression::try_from(vakint_rename(expression.as_view()))
            .map_err(|error| eyre!("vakint expression: {error}"))
    };
    assert!(
        vakint_expression()?.0.len() >= 2,
        "the case must have several terms"
    );
    let one_call = integrated.evaluate_terms(vakint_expression()?, 0, &together)?;
    let term_by_term = integrated.evaluate_terms(vakint_expression()?, 0, &separate)?;
    assert!(!one_call.is_zero());
    for power in [-2, -1, 0] {
        let wanted = laurent(&together, &one_call, power)?;
        let actual = laurent(&separate, &term_by_term, power)?;
        assert_zero(&actual - &wanted, "separate term calls", &actual);
    }
    Ok(())
}

/// `BmhvSchemeSettings::alias_loop_coefficients`: the loop-free coefficients
/// of a node's numerators go to the integration behind one alias each and are
/// put back afterwards; the value is the same, coefficient by coefficient in
/// `epsilon`, as with the numerators as written, also when one term's
/// coefficient has a pole at `epsilon = 0` (that term keeps its written form)
/// and together with the term mode. The conventional scheme ignores it.
#[test]
fn bmhv_alias_loop_coefficients_give_the_value_of_the_written_numerators() -> Result<()> {
    test_initialise()?;
    let written = bmhv_ctx()?;
    let ctx_with = |alias: bool, threshold: Option<usize>| -> Result<LorentzCtx> {
        let mut settings = bmhv_settings();
        let UvLorentzScheme::Bmhv(scheme) = &mut settings.lorentz_scheme else {
            unreachable!()
        };
        scheme.alias_loop_coefficients = alias;
        scheme.separate_term_calls_above_bytes = threshold;
        Ok(LorentzCtx::new(&settings, &load_generic_model("scalars"))?)
    };
    let aliased = ctx_with(true, None)?;
    let aliased_split = ctx_with(true, Some(0))?;
    assert!(aliased.alias_loop_coefficients());
    assert!(!written.alias_loop_coefficients());
    let conventional = LorentzCtx::new(
        &UVgenerationSettings {
            vakint: rustred(),
            ..Default::default()
        },
        &load_generic_model("scalars"),
    )?;
    assert!(!conventional.alias_loop_coefficients());

    let z = Atom::var(symbol!("uv_bmhv_test::z"));
    let v = |dimension: Atom, index: &str| {
        k(1, slot(dimension.clone(), index)) + &z * k(2, slot(dimension, index))
    };
    let square =
        |dimension: Atom, index: &str| (v(dimension.clone(), index) * v(dimension, index)).expand();
    let d = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
    let expression = (square(hatted(), "a") * square(barred(), "b")).expand()
        * sunset_with_powers([1, 1, 1])
        + (square(full(), "a") * mass() / (&d - Atom::num(1))).expand()
            * sunset_with_powers([2, 1, 1])
        + square(hatted(), "c") * sunset_with_powers([1, 2, 2])
        + square(full(), "e")
            * Atom::var(GS.dim_epsilon).pow(Atom::num(-1))
            * sunset_with_powers([2, 2, 1]);
    let settings = rustred().true_settings();
    let integrated = Integrated::new(crate::utils::vakint()?, &settings);
    let vakint_expression = || {
        VakintExpression::try_from(vakint_rename(expression.as_view()))
            .map_err(|error| eyre!("vakint expression: {error}"))
    };
    let reference = integrated.evaluate_terms(vakint_expression()?, 0, &written)?;
    assert!(!reference.is_zero());
    for (name, lorentz) in [
        ("aliased", &aliased),
        ("aliased, term by term", &aliased_split),
    ] {
        let value = integrated.evaluate_terms(vakint_expression()?, 0, lorentz)?;
        for power in [-3, -2, -1, 0] {
            let wanted = laurent(&written, &reference, power)?;
            let actual = laurent(lorentz, &value, power)?;
            assert_zero(&actual - &wanted, name, &actual);
        }
    }
    Ok(())
}

/// The Levi-Civita convention of what the engine writes: `epsilon^{0123} = +1` under
/// `gammalooprs::levi_civita`. With explicit Dirac matrices (Dirac representation, mostly-minus
/// metric) and `gamma_5 = i gamma^0 gamma^1 gamma^2 gamma^3`: `tr[gamma^0 gamma^1 gamma^2 gamma^3
/// gamma_5] = -4 i`, i.e. `tr[gamma^mu gamma^nu gamma^rho gamma^sigma gamma_5] = -4 i epsilon^{mu
/// nu rho sigma}`; Idenso's barred trace converted by `blocks::convert_idenso_levi_civita` gives exactly
/// `-4 i levi_civita(mu, nu, rho, sigma)`.
#[test]
fn levi_civita_is_written_with_epsilon_0123_plus_one() -> Result<()> {
    type C = (f64, f64);
    type M = [[C; 4]; 4];
    let mul = |a: &M, b: &M| -> M {
        let mut c = [[(0.0, 0.0); 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                for k in 0..4 {
                    let (x, y) = (a[i][k], b[k][j]);
                    c[i][j].0 += x.0 * y.0 - x.1 * y.1;
                    c[i][j].1 += x.0 * y.1 + x.1 * y.0;
                }
            }
        }
        c
    };
    let z = (0.0, 0.0);
    let (one, mone, i, mi) = ((1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0));
    let g0: M = [
        [one, z, z, z],
        [z, one, z, z],
        [z, z, mone, z],
        [z, z, z, mone],
    ];
    let g1: M = [
        [z, z, z, one],
        [z, z, one, z],
        [z, mone, z, z],
        [mone, z, z, z],
    ];
    let g2: M = [[z, z, z, mi], [z, z, i, z], [z, i, z, z], [mi, z, z, z]];
    let g3: M = [
        [z, z, one, z],
        [z, z, z, mone],
        [mone, z, z, z],
        [z, one, z, z],
    ];
    let word = mul(&mul(&mul(&g0, &g1), &g2), &g3);
    let mut g5 = word;
    for row in &mut g5 {
        for e in row.iter_mut() {
            *e = (-e.1, e.0);
        }
    }
    let product = mul(&word, &g5);
    let trace = (0..4).fold((0.0, 0.0), |t, k| {
        (t.0 + product[k][k].0, t.1 + product[k][k].1)
    });
    assert_eq!(trace, (0.0, -4.0), "tr[g0 g1 g2 g3 g5] = -4 i");

    test_initialise()?;
    let model = load_generic_model("scalars");
    let ctx = LorentzCtx::new(&bmhv_settings(), &model)?;
    let gamma = |i: usize, j: usize, index: &str| {
        format!(
            "spenso::gamma(spenso::bis(4,uv_bmhv_test::i{i}),spenso::bis(4,uv_bmhv_test::i{j}),spenso::mink(4,uv_bmhv_test::{index}))"
        )
    };
    let text = format!(
        "{}*{}*{}*{}*spenso::gamma5(spenso::bis(4,uv_bmhv_test::i4),spenso::bis(4,uv_bmhv_test::i0))",
        gamma(0, 1, "a1"),
        gamma(1, 2, "a2"),
        gamma(2, 3, "a3"),
        gamma(3, 4, "a4")
    );
    let traced = ctx.after_integration(
        Atom::parse(&text, "uv_bmhv_test", Default::default()).map_err(|e| eyre!("{e}"))?,
    )?;
    let written = crate::uv::blocks::convert_idenso_levi_civita(&traced);
    let slot = |index: &str| {
        Atom::parse(
            format!("spenso::mink(4,uv_bmhv_test::{index})"),
            "uv_bmhv_test",
            Default::default(),
        )
        .unwrap()
    };
    let expected = Atom::num(-4)
        * Atom::i()
        * symbolica::function!(
            crate::uv::blocks::levi_civita_symbol(),
            slot("a1"),
            slot("a2"),
            slot("a3"),
            slot("a4")
        );
    assert!(
        (&written - &expected).expand().is_zero(),
        "Idenso's trace converted: {written}, expected {expected}"
    );
    Ok(())
}

/// The engine's Levi-Civita head is antisymmetric: a transposition of two
/// indices is minus the tensor in the same text, a sum of a tensor and its
/// transposition cancels, and the written form of a key does not depend on the
/// order in which its indices came.
#[test]
fn levi_civita_head_is_antisymmetric() -> Result<()> {
    test_initialise()?;
    let head = crate::uv::blocks::levi_civita_symbol();
    let slot = |index: &str| {
        Atom::parse(
            format!("spenso::mink(4,uv_bmhv_test::{index})"),
            "uv_bmhv_test",
            Default::default(),
        )
        .unwrap()
    };
    let (a, b, c, d) = (slot("a"), slot("b"), slot("c"), slot("d"));
    let abcd = symbolica::function!(head, &a, &b, &c, &d);
    let bacd = symbolica::function!(head, &b, &a, &c, &d);
    let cdab = symbolica::function!(head, &c, &d, &a, &b);
    assert_eq!(bacd, -abcd.clone(), "a transposition is minus the tensor");
    assert_eq!(cdab, abcd, "an even permutation is the tensor");
    assert!(
        (&abcd + &bacd).is_zero(),
        "a tensor and its transposition cancel"
    );
    // a repeated index gives zero
    assert!(symbolica::function!(head, &a, &a, &c, &d).is_zero());
    Ok(())
}

/// The direct method, option C, with the B\* fields of [`bmhv_settings`] WITHOUT its symbols override: the direct
/// method reads its four symbols from the model's `regularization` block only; the model of these tests is
/// [`scalars_with_regularization`], whose block declares the override's four names.
fn direct_c_settings() -> UVgenerationSettings {
    let mut settings = bmhv_settings();
    let UvLorentzScheme::Bmhv(mut bmhv) = settings.lorentz_scheme.clone() else {
        unreachable!()
    };
    bmhv.symbols = None;
    settings.lorentz_scheme = UvLorentzScheme::BmhvDirect(crate::uv::lorentz::BmhvDirectSettings {
        direct_option: crate::uv::lorentz::DirectOption::C,
        bmhv,
        publication_manifest_sha256: None,
    });
    settings
}

/// The built-in `scalars` model with a `regularization` block, made here in the test (the asset is unchanged): schema
/// version 2 and the four names of [`bmhv_settings`]' override (`eps`, `d`, `dh`, `eta`; the block parses them in the
/// `UFO` namespace, as the override did), so that option C's tests run under the direct method's admission.
fn scalars_with_regularization() -> Result<crate::model::Model> {
    let mut model: serde_json::Value =
        serde_json::from_str(include_str!("../../../../assets/models/json/scalars/scalars.json"))?;
    model["schema_version"] = serde_json::json!(2);
    model["regularization"] = serde_json::json!({
        "scheme": "BMHV", "epsilon": "eps", "evanescent_tag": "eta", "dimension": "d", "hat_dimension": "dh"
    });
    crate::model::Model::from_json(&model.to_string())
        .map_err(|error| eyre!("the scalars model with a regularization block: {error:?}"))
}

/// Option C's root plan of a loop-free coefficient: a coefficient of open
/// external objects (regulated full labels `mink(4 - 2 eps, x)`, hatted labels)
/// is split: the pole readout of the whole coefficient through `1/eps`, the
/// constant readout of its projection at `eps^0` (hatted objects to zero, full
/// slots to barred); a hatted-only coefficient has no constant readout; a
/// coefficient with a summed full or hatted index (a contraction left to the
/// final pass) is NOT certified: one alias with the complete product through
/// `eps^0`, COUNTED as a fallback; at a cut above `1/eps` (a depth margin) the
/// complete product.
#[test]
fn direct_c_root_plan_certifies_open_tensors_and_falls_back_on_summed_indices() -> Result<()> {
    use crate::uv::{approx::prefactor::root_plan, evaluation::RootChannels};
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let plain = LorentzCtx::new(&direct_c_settings(), &model)?;
    assert!(!plain.root_coefficient_orders(), "only at a ghost-one root");
    let ctx = plain.at_ghost_one_root();
    assert!(ctx.root_coefficient_orders());
    assert!(
        !LorentzCtx::new(&bmhv_settings(), &model)?
            .at_ghost_one_root()
            .root_coefficient_orders(),
        "never in the tagged method"
    );
    let eps = Atom::var(GS.dim_epsilon);
    let regulated = Atom::num(4) - Atom::num(2) * &eps;
    let p = |n: i64, slot: Atom| function!(GS.external_mom, n, slot);
    // a mixed open tensor: a hatted open vector plus eps times a full one
    let mixed = p(0, slot(hatted(), "a")) + &eps * p(0, slot(regulated.clone(), "a"));
    let mut channels = RootChannels::default();
    let parts = root_plan(&ctx, &mixed, -1, &mut channels)?;
    assert_eq!(parts.len(), 2, "pole and constant readouts: {parts:?}");
    assert_eq!(parts[0].1, (i64::MIN, -1));
    assert_eq!(parts[0].0, mixed);
    assert_eq!(parts[1].1, (0, 0));
    // the constant readout: the projection, its port that was full before `P`
    // re-embedded (`PiBar`, the full slot in its regulated form; the root's
    // terminal projects again and re-embeds the ports full before ITS `P`)
    assert!(
        parts[1].0.contains_symbol(idenso::dirac::BMHV.bar)
            && parts[1].0.contains_symbol(GS.dim_epsilon),
        "the full port re-embedded in its regulated form: {}",
        parts[1].0
    );
    let barred_expected = (&eps * p(0, slot(barred(), "a"))).expand();
    assert_eq!(
        (&ctx.projected_constant(
            &crate::uv::approx::integrated::Integrated::restore_lorentz_dimensions(&parts[1].0),
        )? - &barred_expected)
            .expand(),
        Atom::Zero,
        "P of the readout is the barred projection"
    );
    assert_eq!(channels.certified, 1);
    assert_eq!(channels.constant, 1);
    // a hatted-only coefficient: a certified zero constant channel
    let hatted_only = p(1, slot(hatted(), "b"));
    let parts = root_plan(&ctx, &hatted_only, -1, &mut channels)?;
    assert_eq!(parts.len(), 1);
    assert_eq!(channels.zero_constant, 1);
    // a summed full index: not certified, the complete product, counted
    let summed = p(0, slot(regulated.clone(), "c")) * p(1, slot(regulated.clone(), "c"));
    assert!(ctx.root_coefficient_projection(&summed).is_err());
    let parts = root_plan(&ctx, &summed, -1, &mut channels)?;
    assert_eq!(parts, vec![(summed.clone(), (i64::MIN, 0))]);
    assert_eq!(channels.fallbacks, 1);
    // genuine summed full and hatted traces, also as squares (Symbolica writes `g g` as `g^2`; the
    // projection alone counted a squared slot once): never certified, each a counted fallback with
    // the complete product
    let traces = [
        metric(slot(hatted(), "e"), slot(hatted(), "e")),
        metric(slot(hatted(), "e"), slot(hatted(), "f")).pow(Atom::num(2)),
        metric(slot(regulated.clone(), "e"), slot(regulated.clone(), "f")).pow(Atom::num(2)),
        (metric(slot(hatted(), "e"), slot(regulated.clone(), "f"))
            * metric(slot(hatted(), "e"), slot(regulated.clone(), "f"))),
    ];
    for trace in &traces {
        assert!(
            ctx.root_coefficient_projection(trace).is_err(),
            "a summed index is not certified: {trace}"
        );
        let before = channels.fallbacks;
        let parts = root_plan(&ctx, trace, -1, &mut channels)?;
        assert_eq!(parts, vec![(trace.clone(), (i64::MIN, 0))], "{trace}");
        assert_eq!(channels.fallbacks, before + 1, "{trace}: counted");
    }
    // a free hatted slot beside a summed one: the term projects to zero
    // whatever is summed in it (certified, as the projection drops it)
    let free_hatted = metric(slot(hatted(), "x"), slot(hatted(), "y"))
        * metric(slot(hatted(), "y"), slot(hatted(), "z"));
    assert!(
        ctx.root_coefficient_projection(&free_hatted)
            .map_err(|error| eyre!(error))?
            .expand()
            .is_zero()
    );
    // a scalar dimension left: not certified
    let unregulated = Atom::var(GS.dim) * p(0, slot(regulated.clone(), "j"));
    assert!(ctx.root_coefficient_projection(&unregulated).is_err());
    let parts = root_plan(&ctx, &unregulated, -1, &mut channels)?;
    assert_eq!(parts.len(), 1);
    assert_eq!(channels.fallbacks, 2 + traces.len() as u64);
    // a depth margin: the complete product
    let parts = root_plan(&ctx, &mixed, 0, &mut channels)?;
    assert_eq!(parts, vec![(mixed.clone(), (i64::MIN, 1))]);
    assert_eq!(channels.margin, 1);
    Ok(())
}

/// Option C against option A at a ghost-one root on the NON-memoised
/// integration paths (Vakint terms whose numerators hold indexed loop momenta,
/// which the scalar memo does not serve): one call for the whole expression and
/// one call per term, on both prefactor routes (`open_slot_threshold` 0 and 5).
/// The node: two-loop sunsets with hatted loop momenta (closed hatted traces
/// after the reduction: physical, valuation 1), a hatted external vector paired
/// with them (hatted, valuation 0: pole readout only) and `eps` times barred
/// ones (physical, valuation 1). A keeps the product through `eps^0` (one more
/// term), C plans each coefficient's readouts at the cut `1/eps`: the poles are
/// equal exactly, the projected constants are equal exactly; C requests no
/// integral deeper than A (the route is the pure decision
/// `IntegrationRoute::choose`: one call, or one call per term).
#[test]
fn direct_c_against_a_on_the_non_memoised_paths() -> Result<()> {
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let eps = Atom::var(GS.dim_epsilon);
    // the external vector: an edge momentum (Vakint's `p`)
    let p = q;
    let expression = (k(1, slot(hatted(), "a")) * k(1, slot(hatted(), "a"))
        + p(slot(hatted(), "b"))
            * k(1, slot(hatted(), "b"))
            * p(slot(hatted(), "c"))
            * k(2, slot(hatted(), "c"))
        + &eps
            * p(slot(barred(), "d"))
            * k(1, slot(barred(), "d"))
            * p(slot(barred(), "e"))
            * k(1, slot(barred(), "e")))
    .expand()
        * sunset_with_powers([1, 1, 1])
        + (k(2, slot(hatted(), "f")) * k(2, slot(hatted(), "f"))).expand()
            * sunset_with_powers([2, 1, 1]);
    let vakint_expression = || {
        VakintExpression::try_from(vakint_rename(expression.as_view()))
            .map_err(|error| eyre!("vakint expression: {error}"))
    };
    assert!(vakint_expression()?.0.len() >= 2, "several terms");
    assert!(
        vakint_expression()?
            .0
            .iter()
            .all(|term| !term.vectors.is_empty()),
        "indexed loop momenta: the memo does not serve these terms"
    );
    let ctx = |option, threshold: usize, separate: Option<usize>| -> Result<LorentzCtx> {
        let mut settings = direct_c_settings();
        let UvLorentzScheme::BmhvDirect(direct) = &mut settings.lorentz_scheme else {
            unreachable!()
        };
        direct.direct_option = option;
        direct.bmhv.open_slot_threshold = threshold;
        direct.bmhv.separate_term_calls_above_bytes = separate;
        Ok(LorentzCtx::new(&settings, &model)?.at_ghost_one_root())
    };
    // the root's cut at margin 0: two terms for the two-loop node (1/eps); A one more
    let mut settings_c = rustred().true_settings();
    settings_c.number_of_terms_in_epsilon_expansion = 2;
    let mut settings_a = settings_c.clone();
    settings_a.number_of_terms_in_epsilon_expansion = 3;
    let vakint = crate::utils::vakint()?;
    for threshold in [0, 5] {
        for separate in [None, Some(0)] {
            let a = ctx(crate::uv::lorentz::DirectOption::A, threshold, separate)?;
            let c = ctx(crate::uv::lorentz::DirectOption::C, threshold, separate)?;
            assert!(c.root_coefficient_orders() && !a.root_coefficient_orders());
            let value_a =
                Integrated::new(vakint, &settings_a).evaluate_terms(vakint_expression()?, 0, &a)?;
            crate::uv::approx::coefficient_alias::census_start();
            let value_c =
                Integrated::new(vakint, &settings_c).evaluate_terms(vakint_expression()?, 0, &c)?;
            let census = crate::uv::approx::coefficient_alias::census_take().unwrap();
            // the route is the pure decision (`IntegrationRoute::choose`): these terms carry
            // indexed loop momenta, so the memo does not serve them (asserted above), one call or
            // one call per term by `separate`
            let what = format!("open_slot_threshold {threshold}, separate {separate:?}");
            eprintln!("EVIDENCE non-memoised ({what}): C census {census:?}");
            assert_eq!(census.root.fallbacks, 0);
            assert!(census.root.certified > 0 && census.root.constant > 0);
            for power in [-2, -1] {
                let wanted = laurent(&a, &value_a, power)?;
                let actual = laurent(&c, &value_c, power)?;
                assert_zero(
                    &actual - &wanted,
                    &format!("{what}: the open pole eps^{power}"),
                    &actual,
                );
            }
            let wanted = c.projected_constant(&laurent(&a, &value_a, 0)?)?;
            let actual = c.projected_constant(&laurent(&c, &value_c, 0)?)?;
            assert!(!wanted.is_zero(), "{what}: a non-zero projected constant");
            assert_zero(
                &actual - &wanted,
                &format!("{what}: the projected constant"),
                &actual,
            );
        }
    }
    Ok(())
}

/// Option C's split on OPEN DIRAC CHAINS: a chain with a free full index beside
/// the same index hatted (`gamma^mu + eps gammahat^mu`), a chain with `gamma5`,
/// a slashed barred or full momentum: each certified, the projection barred
/// (`gammabar^mu`, the hatted term dropped, the slash compact); a power of an
/// indexed chain: not certified, a counted fallback.
#[test]
fn direct_c_root_plan_on_open_dirac_chains() -> Result<()> {
    use crate::uv::{approx::prefactor::root_plan, evaluation::RootChannels};
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let ctx = LorentzCtx::new(&direct_c_settings(), &model)?.at_ghost_one_root();
    let parse = |text: String| {
        Atom::parse(&text, "uv_bmhv_test", Default::default())
            .map_err(|error| eyre!("'{text}': {error}"))
    };
    let gamma = |i: usize, j: usize, slot: &str| {
        parse(format!(
            "spenso::gamma(spenso::bis(4,uv_bmhv_test::i{i}),spenso::bis(4,uv_bmhv_test::i{j}),{slot})"
        ))
    };
    let gamma5 = parse(
        "spenso::gamma5(spenso::bis(4,uv_bmhv_test::i0),spenso::bis(4,uv_bmhv_test::i1))".into(),
    )?;
    let eps = Atom::var(GS.dim_epsilon);
    let full_mu = "spenso::mink(gammalooprs::dim,uv_bmhv_test::mu)";
    let hat_mu = "spenso::mink(UFO::dh,uv_bmhv_test::mu)";
    let bar_mu = "spenso::mink(4,uv_bmhv_test::mu)";
    let mut channels = RootChannels::default();
    // a free full index and the same index hatted, eps-suppressed
    let mixed = gamma(0, 1, full_mu)? + &eps * gamma(0, 1, hat_mu)?;
    let parts = root_plan(&ctx, &mixed, -1, &mut channels)?;
    assert_eq!(parts.len(), 2, "pole and constant readouts: {parts:?}");
    // the hatted term dropped; the port, full before `P`, re-embedded (`PiBar`; the terminal's `P`
    // identifies it with the barred metric: the reader re-embeds such ports)
    assert!(
        parts[1].0.contains_symbol(idenso::dirac::BMHV.bar),
        "the port re-embedded: {}",
        parts[1].0
    );
    assert_eq!(
        (&ctx.projected_constant(&parts[1].0)? - gamma(0, 1, bar_mu)?).expand(),
        Atom::Zero,
        "P of the readout is the barred chain"
    );
    // with gamma5 on the chain
    let chiral = &gamma5 * gamma(1, 2, full_mu)?;
    let parts = root_plan(&ctx, &chiral, -1, &mut channels)?;
    assert_eq!(parts.len(), 2);
    assert_eq!(
        (&ctx.projected_constant(&parts[1].0)? - &gamma5 * gamma(1, 2, bar_mu)?).expand(),
        Atom::Zero,
        "{}",
        parts[1].0
    );
    // a slashed barred momentum (a barred summation is physical)
    let slashed_bar = gamma(0, 1, "spenso::mink(4,uv_bmhv_test::a)")? * q(slot(barred(), "a"));
    let parts = root_plan(&ctx, &slashed_bar, -1, &mut channels)?;
    assert_eq!(parts.len(), 2);
    // the projection writes the barred slash compactly (`gamma(.., Q(2, mink(4)))`)
    let compact_slash = gamma(0, 1, "gammalooprs::Q(2,spenso::mink(4))")?;
    assert!(
        (&parts[1].0 - &slashed_bar).expand().is_zero()
            || (&parts[1].0 - &compact_slash).expand().is_zero(),
        "the barred slash unchanged as a value: {}",
        parts[1].0
    );
    assert_eq!(channels.fallbacks, 0);
    assert_eq!(channels.certified, 3);
    // a slashed full momentum: the projection contracts the slash itself
    // (`gamma(.., Q(2, mink(4)))`): certified, no fallback
    let slashed_full =
        gamma(0, 1, "spenso::mink(gammalooprs::dim,uv_bmhv_test::a)")? * q(slot(full(), "a"));
    let parts = root_plan(&ctx, &slashed_full, -1, &mut channels)?;
    assert_eq!(parts.len(), 2, "{parts:?}");
    assert!(
        (&parts[1].0 - &compact_slash).expand().is_zero()
            || (&parts[1].0 - &slashed_bar).expand().is_zero(),
        "the projection of a slashed full momentum: {}",
        parts[1].0
    );
    // a squared chain with a free full index (a power of an indexed object):
    // not certified, a counted fallback
    let squared = gamma(0, 1, full_mu)?.pow(Atom::num(2));
    let parts = root_plan(&ctx, &squared, -1, &mut channels)?;
    assert_eq!(parts, vec![(squared.clone(), (i64::MIN, 0))]);
    assert_eq!(channels.fallbacks, 1);
    Ok(())
}

/// Option C's split on summands whose ports differ: `Q(mink(d, a)) - Q(mink(4,
/// a))` (the port full in one summand, barred in the other) has two groups of
/// full ports whose projections cancel only ACROSS the groups. A's terminal
/// embeds each term with its own ports, so the cancellation is not certified:
/// the complete product, counted as a fallback (reading the two groups together
/// would certify a zero constant).
#[test]
fn direct_c_split_does_not_certify_a_cancellation_across_port_groups() -> Result<()> {
    use crate::uv::{approx::prefactor::root_plan, evaluation::RootChannels};
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let ctx = LorentzCtx::new(&direct_c_settings(), &model)?.at_ghost_one_root();
    let coefficient = q(slot(full(), "a")) - q(slot(barred(), "a"));
    let mut channels = RootChannels::default();
    let parts = root_plan(&ctx, &coefficient, -1, &mut channels)?;
    assert_eq!(parts, vec![(coefficient.clone(), (i64::MIN, 0))], "the complete product");
    assert_eq!(channels.fallbacks, 1, "counted");
    assert_eq!(channels.zero_constant, 0);
    assert_eq!(channels.certified, 0);
    Ok(())
}

/// The same with a Levi-Civita tensor contracted with momenta (the full tensor
/// has the ports `{a, b}`, the barred one none): `eps(c1, a, b, c2) Q4^c1
/// Q1^c2` in the full space minus the same tensor barred is NOT certified (two
/// non-zero port groups): a counted fallback. Within ONE port group the
/// cancellation stays certified: the full tensor minus itself with other summed
/// labels (the component writing allocates fresh dummies per call, so the two
/// cancel only when summed before it) is a certified zero constant.
#[test]
fn direct_c_split_cancels_levi_civita_summands_within_one_port_group() -> Result<()> {
    use crate::uv::{approx::prefactor::root_plan, evaluation::RootChannels};
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let ctx = LorentzCtx::new(&direct_c_settings(), &model)?.at_ghost_one_root();
    let momentum = |edge: i64, slot: Atom| function!(GS.emr_mom, edge, slot);
    let tensor = |dimension: fn() -> Atom, first: &str, last: &str| {
        idenso::epsilon::epsilon([
            slot(dimension(), first),
            slot(dimension(), "a"),
            slot(dimension(), "b"),
            slot(dimension(), last),
        ]) * momentum(4, slot(dimension(), first))
            * momentum(1, slot(dimension(), last))
    };
    // across two port groups: a counted fallback
    let across = tensor(full, "c1", "c2") - tensor(barred, "c1", "c2");
    let mut channels = RootChannels::default();
    let parts = root_plan(&ctx, &across, -1, &mut channels)?;
    assert_eq!(parts, vec![(across.clone(), (i64::MIN, 0))], "the complete product");
    assert_eq!(channels.fallbacks, 1, "counted");
    assert_eq!(channels.zero_constant, 0);
    // within one port group: a certified zero constant
    let within = tensor(full, "c1", "c2") - tensor(full, "c3", "c4");
    assert!(!within.expand().is_zero(), "the summands differ as written");
    let mut channels = RootChannels::default();
    let parts = root_plan(&ctx, &within, -1, &mut channels)?;
    assert_eq!(channels.fallbacks, 0, "certified");
    assert_eq!(parts.len(), 1, "the pole readout alone: {parts:?}");
    assert_eq!(channels.zero_constant, 1);
    Ok(())
}

/// Whether the tensor inference of the terminal accepts `value` as one tensor
/// (`hedge_poset`'s common-interface check, `SymbolicTensor::infer_indexed`).
fn common_interface(value: &Atom) -> bool {
    use idenso::{CookMode, CookSettings, tensor::SymbolicTensor};
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    cooking
        .try_cook(value.as_view())
        .is_ok_and(|cooked| SymbolicTensor::infer_indexed(cooked).is_ok())
}

/// Cancellations ACROSS groups of full ports reach option A's readout through
/// A's terminal, on a one-loop ghost-one root (a tadpole), on the memoised,
/// whole-expression and term-by-term integrations:
/// - the counterexample `eps (Q(mink(d, a)) - Q(mink(4, a)))` (written `dh
///   (..)`, `dh = -2 eps` after the regulation): its raw projections cancel
///   across the two groups; reading them together would certify a zero constant
///   and an empty pole window, so that C's value would be 0 where A's constant
///   is not;
/// - its two signed summands alone (one port group each: certified);
/// - the cross-group example `Tr(gamma^a gamma_a) Q(mink(d, mu)) - Tr(gamma^b
///   gamma_b) Q(mink(4, mu)) + Q(mink(4, mu))`: each group's projection holds
///   the hatted dimension (`4 (4 + dh)`), which cancels only in the sum of the
///   groups; a guard on that sum would let the per-group embedding keep `dh` in
///   the constant readout (C's constant would differ from A's). The cross-group
///   coefficients are ONE counted fallback each; the open pole and A's terminal
///   on the `eps^0` coefficient (`projected_and_embedded`, then the
///   common-interface check) give the same values, or the same refusal, for C
///   as for A.
#[test]
fn direct_c_cross_group_cancellations_reach_option_a_through_the_terminal() -> Result<()> {
    use crate::uv::{
        approx::prefactor::{Coefficient, ContractedTerms, PipelineSizes, aliased_expression},
        evaluation::RootChannels,
    };
    use std::collections::{BTreeMap, HashMap};
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let ctx_for = |option| -> Result<LorentzCtx> {
        let mut settings = direct_c_settings();
        let UvLorentzScheme::BmhvDirect(direct) = &mut settings.lorentz_scheme else {
            unreachable!()
        };
        direct.direct_option = option;
        Ok(LorentzCtx::new(&settings, &model)?.at_ghost_one_root())
    };
    let parse = |text: String| {
        Atom::parse(&text, "uv_bmhv_test", Default::default())
            .map_err(|error| eyre!("'{text}': {error}"))
    };
    let trace = |label: &str| {
        parse(format!(
            "spenso::gamma(spenso::bis(4,uv_bmhv_test::i0),spenso::bis(4,uv_bmhv_test::i1),\
             spenso::mink(gammalooprs::dim,uv_bmhv_test::{label}))\
             *spenso::gamma(spenso::bis(4,uv_bmhv_test::i1),spenso::bis(4,uv_bmhv_test::i0),\
             spenso::mink(gammalooprs::dim,uv_bmhv_test::{label}))"
        ))
    };
    let dh = Atom::var(hat());
    // (name, [(structure, weight)], is the coefficient a cross-group one)
    let cases: Vec<(&str, Vec<(Atom, Atom)>, bool)> = vec![
        (
            "the counterexample",
            vec![
                (q(slot(full(), "a")), dh.clone()),
                (q(slot(barred(), "a")), Atom::num(-1) * &dh),
            ],
            true,
        ),
        (
            "the full summand alone",
            vec![(q(slot(full(), "a")), dh.clone())],
            false,
        ),
        (
            "the barred summand alone",
            vec![(q(slot(barred(), "a")), Atom::num(-1) * &dh)],
            false,
        ),
        (
            "the cross-group example",
            vec![
                (trace("a")? * q(slot(full(), "mu")), Atom::num(1)),
                (trace("b")? * q(slot(barred(), "mu")), Atom::num(-1)),
                (q(slot(barred(), "mu")), Atom::num(1)),
            ],
            true,
        ),
    ];
    let contracted = |structures: &[(Atom, Atom)]| -> ContractedTerms {
        let mut coefficient = Coefficient {
            done: HashMap::new(),
            fallback: Vec::new(),
            old: Vec::new(),
        };
        for (structure, weight) in structures {
            coefficient
                .done
                .insert(structure.clone(), vec![weight.clone()]);
        }
        vec![(
            tadpole(1),
            Vec::new(),
            BTreeMap::from([(Vec::new(), coefficient)]),
        )]
    };
    let vakint = crate::utils::vakint()?;
    let run = |lorentz: &LorentzCtx,
               terms: ContractedTerms,
               nterms: i64,
               path: usize|
     -> Result<(Atom, RootChannels)> {
        let mut sizes = PipelineSizes::default();
        let mut channels = RootChannels::default();
        let (expression, aliases) =
            aliased_expression(terms, lorentz, &mut sizes, nterms, &mut channels)?;
        let mut settings = rustred().true_settings();
        settings.number_of_terms_in_epsilon_expansion = nterms;
        let integrate = |e: &mut VakintExpression| -> Result<()> {
            idenso::strict::owned_by_vakint(|| e.evaluate_integral(vakint, &settings))?;
            Ok(())
        };
        let value = match path {
            0 => aliases.evaluate_pieces(&settings, &|terms| vakint_outcomes(vakint, &settings, terms))?,
            1 => {
                let mut whole = expression;
                integrate(&mut whole)?;
                Atom::from(whole)
            }
            _ => {
                let mut sum = Atom::Zero;
                for term in expression.0 {
                    let mut one = VakintExpression(vec![term]);
                    integrate(&mut one)?;
                    sum += Atom::from(one);
                }
                sum
            }
        };
        let restored = Integrated::restore_numerator(aliases.restore(&value, nterms)?, 0);
        Ok((lorentz.after_integration(restored)?, channels))
    };
    let (a, c) = (
        ctx_for(crate::uv::lorentz::DirectOption::A)?,
        ctx_for(crate::uv::lorentz::DirectOption::C)?,
    );
    for (name, structures, across) in &cases {
        for path in 0..3 {
            let what = format!("{name}, integration path {path}");
            let (value_a, _) = run(&a, contracted(structures), 2, path)?;
            let (value_c, channels) = run(&c, contracted(structures), 1, path)?;
            eprintln!("EVIDENCE cross-group ({what}): C channels {channels:?}");
            if *across {
                assert_eq!(channels.fallbacks, 1, "{what}: one counted fallback");
                assert_eq!(channels.certified, 0, "{what}: not certified");
            } else {
                assert_eq!(channels.fallbacks, 0, "{what}: certified");
            }
            let wanted = laurent(&a, &value_a, -1)?;
            let actual = laurent(&c, &value_c, -1)?;
            assert_zero(&actual - &wanted, &format!("{what}: the open pole"), &actual);
            let constant_a = laurent(&a, &value_a, 0)?;
            assert!(!constant_a.is_zero(), "{what}: A's constant is not zero");
            let terminal_a = a.projected_and_embedded(&constant_a);
            let terminal_c = c.projected_and_embedded(&laurent(&c, &value_c, 0)?);
            match (&terminal_a, &terminal_c) {
                (Ok(wanted), Ok(actual)) => {
                    assert_zero(
                        actual - wanted,
                        &format!("{what}: A's terminal on the eps^0 coefficient"),
                        actual,
                    );
                    assert_eq!(
                        common_interface(actual),
                        common_interface(wanted),
                        "{what}: the same verdict of the common-interface check"
                    );
                }
                (Err(wanted), Err(actual)) => {
                    assert_eq!(format!("{actual}"), format!("{wanted}"), "{what}: the same refusal")
                }
                _ => panic!(
                    "{what}: A's terminal {:?} against C's {:?}",
                    terminal_a.as_ref().map_err(|error| format!("{error}")),
                    terminal_c.as_ref().map_err(|error| format!("{error}"))
                ),
            }
        }
    }
    Ok(())
}

/// A certified coefficient whose projection's search found no leading term
/// counts as `mixed` when the certified lower bound of the projection's
/// valuation already exceeds the whole's: `H + eps^2 B` at one loop (`P H = 0`,
/// `P B != 0`): the whole has valuation 0, the constant readout is searched
/// through order 1 and is empty (its valuation is at least 2); before, `mixed`
/// stayed 0. A projection found at the whole's order is not mixed.
#[test]
fn direct_c_counts_a_projection_beyond_its_search_as_mixed() -> Result<()> {
    use crate::uv::{approx::prefactor::planned_parts, evaluation::RootChannels};
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let ctx = LorentzCtx::new(&direct_c_settings(), &model)?.at_ghost_one_root();
    let eps = Atom::var(GS.dim_epsilon);
    let beyond = q(slot(hatted(), "a")) + eps.pow(Atom::num(2)) * q(slot(full(), "a"));
    let mut channels = RootChannels::default();
    let parts = planned_parts(&ctx, &beyond, -1, 1, &mut channels)?;
    assert_eq!(channels.certified, 1, "{channels:?}");
    assert_eq!(channels.fallbacks, 0, "{channels:?}");
    assert_eq!(channels.empty, 1, "the constant readout's window is empty: {channels:?}");
    assert_eq!(parts.len(), 1, "the pole readout alone is requested");
    assert_eq!(channels.mixed, 1, "a projection of valuation at least 2 beside a whole of 0");
    let same = q(slot(full(), "a")) + &eps * q(slot(hatted(), "a"));
    let mut channels = RootChannels::default();
    planned_parts(&ctx, &same, -1, 1, &mut channels)?;
    assert_eq!(channels.certified, 1, "{channels:?}");
    assert_eq!(channels.mixed, 0, "the projection at the whole's order: {channels:?}");
    Ok(())
}

/// A forest evaluation inside a running integral-request census on the same
/// thread is refused at its entry, also when its own scheme takes no census (B*
/// without the census request): its requests and master orders would enter the
/// outer census (`NestedCensusRefused`). Before, the census-disabled inner
/// evaluation bypassed the nesting guard and ran. Without the outer census the
/// same evaluation runs.
#[test]
fn a_forest_evaluation_inside_a_running_census_is_refused() -> Result<()> {
    use crate::uv::{
        approx::coefficient_alias::{CensusGuard, census_running},
        evaluation::{ForestRequest, evaluate_forest},
    };
    test_initialise()?;
    let model = toy_model()?;
    let numerator = "-spenso::g(spenso::mink(UFO::d,uv_toy::a),spenso::mink(UFO::d,uv_toy::a))*Q(3,spenso::mink(UFO::dh,edge(3,1)))*Q(3,spenso::mink(UFO::dh,edge(3,1)))";
    let settings = toy_bmhv_settings();
    let outer = CensusGuard::start()?;
    let mut graph = massive_triangle(numerator, &model)?;
    let nested = evaluate_forest(&mut graph, &model, &settings, &ForestRequest::default());
    drop(outer);
    let refused = nested.err().expect("the nested evaluation is refused");
    assert!(format!("{refused}").starts_with("NestedCensusRefused"), "{refused}");
    assert!(!census_running(), "the outer census ended with its guard");
    let mut graph = massive_triangle(numerator, &model)?;
    evaluate_forest(&mut graph, &model, &settings, &ForestRequest::default())?;
    Ok(())
}

/// Option C's readout of a census that did not run is refused: before, a missing census read as "0
/// fallbacks, no requests".
#[test]
fn direct_c_readout_refuses_a_missing_census() {
    use crate::uv::evaluation::{IntegralRequests, OptionCReadout};
    assert!(OptionCReadout::from_census(None).is_err(), "a missing census is refused");
    let readout = OptionCReadout::from_census(Some(&IntegralRequests::default()))
        .expect("an empty census is a census");
    assert_eq!(readout.fallbacks, 0);
    // the link census -> readout carries the fallbacks
    let mut census = IntegralRequests::default();
    census.root.fallbacks = 3;
    census.root.certified = 1;
    let readout = OptionCReadout::from_census(Some(&census)).expect("a census");
    assert_eq!(readout.fallbacks, 3);
    assert_eq!(readout.root.fallbacks, 3);
}

/// Dirac algebra in the final pass on a CERTIFIED root coefficient (C certifies
/// `P c` before the final algebra): a one-loop ghost-one root whose
/// coefficients hold the chain `Qslash gamma5 Qslash` (two summed full indices,
/// each contracted with the external momentum: Idenso's projection contracts
/// them itself; the final pass splits each into barred and hatted parts and
/// moves `gamma5`) beside a hatted external square (`P` drops it; its pole
/// stays) and a barred square, on two integrals. C certifies every coefficient
/// (no fallback) and, on the memoised, whole-expression and term-by-term
/// integrations, its open pole and projected constant after the final pass
/// equal option A's exactly.
#[test]
fn direct_c_dirac_algebra_after_a_certified_split_equals_option_a() -> Result<()> {
    use crate::uv::{
        approx::prefactor::{Coefficient, ContractedTerms, PipelineSizes, aliased_expression},
        evaluation::RootChannels,
    };
    use std::collections::{BTreeMap, HashMap};
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let ctx_for = |option| -> Result<LorentzCtx> {
        let mut settings = direct_c_settings();
        let UvLorentzScheme::BmhvDirect(direct) = &mut settings.lorentz_scheme else {
            unreachable!()
        };
        direct.direct_option = option;
        Ok(LorentzCtx::new(&settings, &model)?.at_ghost_one_root())
    };
    let parse = |text: String| {
        Atom::parse(&text, "uv_bmhv_test", Default::default())
            .map_err(|error| eyre!("'{text}': {error}"))
    };
    let chain = parse(
        "spenso::gamma(spenso::bis(4,uv_bmhv_test::i0),spenso::bis(4,uv_bmhv_test::i1),\
         spenso::mink(gammalooprs::dim,uv_bmhv_test::a))\
         *spenso::gamma5(spenso::bis(4,uv_bmhv_test::i1),spenso::bis(4,uv_bmhv_test::i2))\
         *spenso::gamma(spenso::bis(4,uv_bmhv_test::i2),spenso::bis(4,uv_bmhv_test::i3),\
         spenso::mink(gammalooprs::dim,uv_bmhv_test::b))"
            .to_owned(),
    )? * q(slot(full(), "a"))
        * q(slot(full(), "b"));
    let barred_square = dot(q(compact(barred())), q(compact(barred())));
    let hatted_square = dot(q(compact(hatted())), q(compact(hatted())));
    let contracted = || -> ContractedTerms {
        let mut terms = Vec::new();
        for (power, weight) in [(2, 1), (1, 3)] {
            let mut coefficient = Coefficient {
                done: HashMap::new(),
                fallback: Vec::new(),
                old: Vec::new(),
            };
            coefficient.done.insert(chain.clone(), vec![Atom::num(weight)]);
            coefficient
                .done
                .insert(hatted_square.clone(), vec![Atom::num(1)]);
            coefficient.done.insert(barred_square.clone(), vec![mass()]);
            terms.push((
                tadpole(power),
                Vec::new(),
                BTreeMap::from([(Vec::new(), coefficient)]),
            ));
        }
        terms
    };
    let vakint = crate::utils::vakint()?;
    let run = |lorentz: &LorentzCtx,
               terms: ContractedTerms,
               nterms: i64,
               path: usize|
     -> Result<(Atom, RootChannels)> {
        let mut sizes = PipelineSizes::default();
        let mut channels = RootChannels::default();
        let (expression, aliases) =
            aliased_expression(terms, lorentz, &mut sizes, nterms, &mut channels)?;
        let mut settings = rustred().true_settings();
        settings.number_of_terms_in_epsilon_expansion = nterms;
        let integrate = |e: &mut VakintExpression| -> Result<()> {
            idenso::strict::owned_by_vakint(|| e.evaluate_integral(vakint, &settings))?;
            Ok(())
        };
        let value = match path {
            0 => aliases.evaluate_pieces(&settings, &|terms| vakint_outcomes(vakint, &settings, terms))?,
            1 => {
                let mut whole = expression;
                integrate(&mut whole)?;
                Atom::from(whole)
            }
            _ => {
                let mut sum = Atom::Zero;
                for term in expression.0 {
                    let mut one = VakintExpression(vec![term]);
                    integrate(&mut one)?;
                    sum += Atom::from(one);
                }
                sum
            }
        };
        let restored = Integrated::restore_numerator(aliases.restore(&value, nterms)?, 0);
        Ok((lorentz.after_integration(restored)?, channels))
    };
    let (a, c) = (
        ctx_for(crate::uv::lorentz::DirectOption::A)?,
        ctx_for(crate::uv::lorentz::DirectOption::C)?,
    );
    for path in 0..3 {
        let what = format!("Dirac chain, integration path {path}");
        let (value_a, _) = run(&a, contracted(), 2, path)?;
        let (value_c, channels) = run(&c, contracted(), 1, path)?;
        eprintln!("EVIDENCE Dirac algebra ({what}): C channels {channels:?}");
        assert_eq!(channels.fallbacks, 0, "{what}: every coefficient certified");
        assert!(channels.certified >= 1, "{what}: certified coefficients");
        for power in [-2, -1] {
            let wanted = laurent(&a, &value_a, power)?;
            let actual = laurent(&c, &value_c, power)?;
            assert_zero(
                &actual - &wanted,
                &format!("{what}: the open pole eps^{power}"),
                &actual,
            );
        }
        let wanted = c.projected_constant(&laurent(&a, &value_a, 0)?)?;
        let actual = c.projected_constant(&laurent(&c, &value_c, 0)?)?;
        assert!(!wanted.is_zero(), "{what}: a non-zero projected constant");
        assert_zero(
            &actual - &wanted,
            &format!("{what}: the projected constant"),
            &actual,
        );
    }
    Ok(())
}

/// A LATE contraction carried through option C's fallback to option A's
/// readout: a one-loop ghost-one root whose coefficients hold an uncontracted
/// squared full metric (the final pass contracts it to `d = 4 - 2 eps`) beside
/// a barred and a hatted square, on two integrals. Injected as a bookkept
/// structure (the open-slot route: not reduced again before the planning) the
/// late structure is NOT certified: counted fallback, complete product;
/// injected as a fallback-route term (`reduce_prefactor` contracts it before
/// the planning) it is certified with no fallback (the invariant of that
/// route). On both routes and on the memoised, whole-expression and
/// term-by-term integrations, the open pole and the projected constant after
/// the final pass equal option A's EXACTLY.
#[test]
fn direct_c_late_contraction_falls_back_to_option_a_readout() -> Result<()> {
    use crate::uv::{
        approx::prefactor::{Coefficient, ContractedTerms, PipelineSizes, aliased_expression},
        evaluation::RootChannels,
    };
    use std::collections::{BTreeMap, HashMap};
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let ctx_for = |option| -> Result<LorentzCtx> {
        let mut settings = direct_c_settings();
        let UvLorentzScheme::BmhvDirect(direct) = &mut settings.lorentz_scheme else {
            unreachable!()
        };
        direct.direct_option = option;
        Ok(LorentzCtx::new(&settings, &model)?.at_ghost_one_root())
    };
    let late = metric(slot(full(), "e"), slot(full(), "f")).pow(Atom::num(2));
    let barred_square = dot(q(compact(barred())), q(compact(barred())));
    let hatted_square = dot(q(compact(hatted())), q(compact(hatted())));
    let contracted = |late_bookkept: bool| -> ContractedTerms {
        let mut terms = Vec::new();
        for (power, with_late) in [(2, true), (1, false)] {
            let mut coefficient = Coefficient {
                done: HashMap::new(),
                fallback: Vec::new(),
                old: Vec::new(),
            };
            if with_late {
                if late_bookkept {
                    coefficient.done.insert(late.clone(), vec![Atom::num(3)]);
                } else {
                    coefficient.fallback.push(Atom::num(3) * &late);
                }
            }
            coefficient.done.insert(barred_square.clone(), vec![mass()]);
            coefficient
                .done
                .insert(hatted_square.clone(), vec![Atom::num(1)]);
            terms.push((
                tadpole(power),
                Vec::new(),
                BTreeMap::from([(Vec::new(), coefficient)]),
            ));
        }
        terms
    };
    let vakint = crate::utils::vakint()?;
    let run = |lorentz: &LorentzCtx,
               terms: ContractedTerms,
               nterms: i64,
               path: usize|
     -> Result<(Atom, RootChannels)> {
        let mut sizes = PipelineSizes::default();
        let mut channels = RootChannels::default();
        let (expression, aliases) =
            aliased_expression(terms, lorentz, &mut sizes, nterms, &mut channels)?;
        let mut settings = rustred().true_settings();
        settings.number_of_terms_in_epsilon_expansion = nterms;
        let integrate = |e: &mut VakintExpression| -> Result<()> {
            idenso::strict::owned_by_vakint(|| e.evaluate_integral(vakint, &settings))?;
            Ok(())
        };
        let value = match path {
            0 => aliases.evaluate_pieces(&settings, &|terms| vakint_outcomes(vakint, &settings, terms))?,
            1 => {
                let mut whole = expression;
                integrate(&mut whole)?;
                Atom::from(whole)
            }
            _ => {
                let mut sum = Atom::Zero;
                for term in expression.0 {
                    let mut one = VakintExpression(vec![term]);
                    integrate(&mut one)?;
                    sum += Atom::from(one);
                }
                sum
            }
        };
        let restored = Integrated::restore_numerator(aliases.restore(&value, nterms)?, 0);
        Ok((lorentz.after_integration(restored)?, channels))
    };
    let (a, c) = (
        ctx_for(crate::uv::lorentz::DirectOption::A)?,
        ctx_for(crate::uv::lorentz::DirectOption::C)?,
    );
    for late_bookkept in [true, false] {
        for path in 0..3 {
            let what = format!(
                "late structure {}, integration path {path}",
                if late_bookkept {
                    "bookkept (open-slot route)"
                } else {
                    "on the fallback route"
                }
            );
            let (value_a, _) = run(&a, contracted(late_bookkept), 2, path)?;
            let (value_c, channels) = run(&c, contracted(late_bookkept), 1, path)?;
            eprintln!("EVIDENCE late contraction ({what}): C channels {channels:?}");
            if late_bookkept {
                assert!(
                    channels.fallbacks >= 1,
                    "{what}: the late structure falls back, counted"
                );
            } else {
                assert_eq!(
                    channels.fallbacks, 0,
                    "{what}: contracted before the planning"
                );
            }
            for power in [-2, -1] {
                let wanted = laurent(&a, &value_a, power)?;
                let actual = laurent(&c, &value_c, power)?;
                assert_zero(
                    &actual - &wanted,
                    &format!("{what}: the open pole eps^{power}"),
                    &actual,
                );
            }
            let wanted = c.projected_constant(&laurent(&a, &value_a, 0)?)?;
            let actual = c.projected_constant(&laurent(&c, &value_c, 0)?)?;
            assert!(!wanted.is_zero(), "{what}: a non-zero projected constant");
            assert_zero(
                &actual - &wanted,
                &format!("{what}: the projected constant"),
                &actual,
            );
        }
    }
    Ok(())
}

/// Verify that the collapsed `C'` plan produces a single alias with window `(i64::MIN, kmax + 1)`
/// when `v(P c) == v(c)`, matching Option A.
#[test]
fn direct_c_prime_collapsed_plan_single_alias_matches_option_a() -> Result<()> {
    use crate::uv::{
        approx::prefactor::{Coefficient, ContractedTerms, PipelineSizes, aliased_expression},
        evaluation::RootChannels,
    };
    use std::collections::{BTreeMap, HashMap};
    test_initialise()?;
    let model = scalars_with_regularization()?;
    let ctx_for = |option| -> Result<LorentzCtx> {
        let mut settings = direct_c_settings();
        let UvLorentzScheme::BmhvDirect(direct) = &mut settings.lorentz_scheme else {
            unreachable!()
        };
        direct.direct_option = option;
        Ok(LorentzCtx::new(&settings, &model)?.at_ghost_one_root())
    };
    let barred_square = dot(q(compact(barred())), q(compact(barred())));
    let hatted_square = dot(q(compact(hatted())), q(compact(hatted())));
    let make_terms = || -> ContractedTerms {
        let mut c = Coefficient {
            done: HashMap::new(),
            fallback: Vec::new(),
            old: Vec::new(),
        };
        c.done.insert(barred_square.clone(), vec![mass()]);
        c.done.insert(hatted_square.clone(), vec![Atom::num(2)]);
        vec![(tadpole(1), Vec::new(), BTreeMap::from([(Vec::new(), c)]))]
    };
    let a_ctx = ctx_for(crate::uv::lorentz::DirectOption::A)?;
    let c_ctx = ctx_for(crate::uv::lorentz::DirectOption::C)?;
    let mut sizes_a = PipelineSizes::default();
    let mut channels_a = RootChannels::default();
    let (_, aliases_a) = aliased_expression(make_terms(), &a_ctx, &mut sizes_a, 2, &mut channels_a)?;
    let mut sizes_c = PipelineSizes::default();
    let mut channels_c = RootChannels::default();
    let (_, aliases_c) = aliased_expression(make_terms(), &c_ctx, &mut sizes_c, 1, &mut channels_c)?;
    // Collapsed C' must create exactly 1 alias (matching Option A's alias count,
    // NOT 2 aliases!) with window (i64::MIN, kmax + 1 = 0).
    assert_eq!(sizes_c.aliases, 1, "C' must collapse to 1 alias");
    assert_eq!(sizes_a.aliases, 1);
    assert_eq!(channels_c.certified, 1);
    assert_eq!(channels_c.fallbacks, 0);
    let vakint = crate::utils::vakint()?;
    let mut sa = rustred().true_settings();
    sa.number_of_terms_in_epsilon_expansion = 2;
    let val_a = aliases_a.evaluate_pieces(&sa, &|terms| vakint_outcomes(vakint, &sa, terms))?;
    let res_a = a_ctx.after_integration(Integrated::restore_numerator(aliases_a.restore(&val_a, 2)?, 0))?;
    let mut sc = rustred().true_settings();
    sc.number_of_terms_in_epsilon_expansion = 1;
    let val_c = aliases_c.evaluate_pieces(&sc, &|terms| vakint_outcomes(vakint, &sc, terms))?;
    let res_c = c_ctx.after_integration(Integrated::restore_numerator(aliases_c.restore(&val_c, 1)?, 0))?;
    let pole_diff = laurent(&c_ctx, &res_c, -1)? - laurent(&a_ctx, &res_a, -1)?;
    assert_zero(pole_diff, "C' pole matches A", &res_c);
    let const_a = c_ctx.projected_constant(&laurent(&a_ctx, &res_a, 0)?)?;
    let const_c = c_ctx.projected_constant(&laurent(&c_ctx, &res_c, 0)?)?;
    assert!(!const_a.is_zero());
    assert_zero(&const_c - &const_a, "C' constant matches A", &const_c);
    Ok(())
}

/// `closed_traces_first` must skip `trace(...)` inside a `Pow`, and must never assign colliding
/// fresh dummies to two gamma-bearing `Add` factors multiplied together.
#[test]
fn early_traces_skips_pow_and_keeps_disjoint_dummies_across_add_factors() -> Result<()> {
    use idenso::{dirac::AGS, gamma, representations::Bispinor};
    use spenso::trace;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let ctx = LorentzCtx::new(&bmhv_settings(), &model)?;
    let spin_atom = idenso::bis!(4);
    let spin = Bispinor {}.new_rep(4);
    let bar4 = Minkowski {}.new_rep(4);
    let full_d = Minkowski {}.new_rep(GS.dim);
    let [a, b] =
        ["ea", "eb"].map(|n| Atom::var(symbol!(format!("early_trace_test::{n}"))));
    let tr_pow = trace!(spin_atom; [gamma!(bar4.to_symbolic([a.clone()])), gamma!(bar4.to_symbolic([b.clone()]))])
        .pow(Atom::num(2));
    let after_pow = ctx.closed_traces_first(&tr_pow)?;
    assert_eq!(
        after_pow, tr_pow,
        "trace(...) inside a Pow must not be rewritten by early_traces"
    );

    // Build two large gamma-bearing Add factors whose Cartesian product exceeds
    // trace_factorized_mul's 128-term cap so walk_trace traces each Add factor independently inside
    // the Mul loop.
    let make_add_trace = |prefix: &str| -> Atom {
        let mut terms = Vec::new();
        let [la, lb, lc, le] = ["a", "b", "c", "e"]
            .map(|n| Atom::var(symbol!(format!("early_trace_test::{prefix}_{n}"))));
        let i0 = spin.to_symbolic([Atom::var(symbol!(format!("early_trace_test::{prefix}_i0")))]);
        let i1 = spin.to_symbolic([Atom::var(symbol!(format!("early_trace_test::{prefix}_i1")))]);
        let i2 = spin.to_symbolic([Atom::var(symbol!(format!("early_trace_test::{prefix}_i2")))]);
        let i3 = spin.to_symbolic([Atom::var(symbol!(format!("early_trace_test::{prefix}_i3")))]);
        let i4 = spin.to_symbolic([Atom::var(symbol!(format!("early_trace_test::{prefix}_i4")))]);
        for k in 0..12 {
            let coeff = Atom::var(symbol!(format!("early_trace_test::{prefix}_c{k}")));
            let term = coeff
                * function!(AGS.gamma5, &i0, &i1)
                * function!(AGS.gamma, &i1, &i2, full_d.to_symbolic([la.clone()]))
                * function!(AGS.gamma, &i2, &i3, full_d.to_symbolic([lb.clone()]))
                * function!(AGS.gamma, &i3, &i4, full_d.to_symbolic([lc.clone()]))
                * function!(AGS.gamma, &i4, &i0, full_d.to_symbolic([le.clone()]));
            terms.push(term);
        }
        Atom::add_many(terms)
    };
    let prod = make_add_trace("left") * make_add_trace("right");
    let traced = ctx.closed_traces_first(&prod)?;
    // Verify no representation slot occurs more than twice in any product summand
    // (a dummy collision between left and right factors produces multiplicity 4).
    let expanded = traced.expand();
    let summands: Vec<symbolica::atom::AtomView<'_>> = match expanded.as_view() {
        symbolica::atom::AtomView::Add(sum) => sum.iter().collect(),
        v => vec![v],
    };
    for s in summands {
        let mut counts: std::collections::HashMap<(symbolica::atom::Symbol, Atom, Atom), usize> =
            std::collections::HashMap::new();
        s.visitor(&mut |part| {
            if let symbolica::atom::AtomView::Fun(f) = part
                && f.get_nargs() == 2
                && f.get_symbol().has_tag(&spenso::network::tags::SPENSO_TAG.representation)
            {
                let key = (f.get_symbol(), f.get(0).to_owned(), f.get(1).to_owned());
                let cnt = counts.entry(key).or_insert(0);
                *cnt += 1;
                return false;
            }
            true
        });
        for ((rep, dim, lbl), cnt) in counts {
            assert!(
                cnt <= 2,
                "slot ({rep}, {dim}, {lbl}) appeared {cnt} times in {s}"
            );
        }
    }
    Ok(())
}

/// The closed traces do not go into the data of a declared scalar, whether the trace stands there as a word or as separate
/// matrices: `F(tr(gamma_a gamma_a))` is a label, not `F(4 (4 + dh))`. The same trace beside it is taken: every matrix is
/// the sum of its barred and its hatted part, so that `gamma_a gamma_a` is `4 + dh`, and the unit matrix has the trace 4.
#[test]
fn early_traces_leave_the_data_of_a_scalar() -> Result<()> {
    use idenso::{dirac::AGS, gamma, gamma5, representations::Bispinor};
    use spenso::trace;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let ctx = LorentzCtx::new(&bmhv_settings(), &model)?;
    let name = |name: &str| Atom::var(symbol!(format!("early_trace_test::{name}")));
    let spin = |end: &str| Bispinor {}.new_rep(4).to_symbolic([name(end)]);
    let full = Minkowski {}.new_rep(GS.dim).to_symbolic([name("a")]);
    let barred = Minkowski {}.new_rep(4).to_symbolic([name("x")]);
    let label = |data: &Atom| function!(symbol!("early_trace_test::F"; Scalar), data);

    let closed = trace!(idenso::bis!(4); [gamma!(full.clone()), gamma!(full.clone())]);
    let value = ctx.closed_traces_first(&closed)?;
    let hatted = Atom::var(ctx.hatted_dimension().expect("the BMHV scheme"));
    let traced = Atom::num(4) * (Atom::num(4) + hatted);
    assert!(
        crate::uv::approx::prefactor::difference_is_zero(&ctx, &(value.clone() - traced))?
            .is_none(),
        "tr(gamma_a gamma_a) = {value}"
    );
    let matrices = function!(AGS.gamma, spin("i"), spin("j"), full.clone())
        * function!(AGS.gamma, spin("j"), spin("i"), full);
    let open = function!(AGS.gamma, spin("k"), spin("l"), barred);
    for data in [closed.clone(), trace!(idenso::bis!(4), gamma5!()), matrices] {
        let scalar = label(&data);
        for (text, wanted) in [
            (scalar.clone(), scalar.clone()),
            (&scalar * &open, &scalar * &open),
            (&scalar * &open + &open, &scalar * &open + &open),
            (&scalar * &closed, &scalar * &value),
            (scalar.pow(-1) * &closed, scalar.pow(-1) * &value),
        ] {
            let came = ctx.closed_traces_first(&text)?;
            assert!(
                (came.clone() - wanted).expand().is_zero(),
                "{text} became {came}"
            );
        }
    }
    Ok(())
}

/// A refusal of the closed traces before the integration leaves the text as it is, and no record shows it: it is counted by
/// the name of the graph and its own. The planted texts have an open matrix, so that the algebra is asked at all, and
/// nothing that it could take.
#[test]
fn early_traces_count_their_refusals_by_graph_and_name() -> Result<()> {
    use crate::uv::index_guards::{Watch, early_traces};
    use idenso::{dirac::AGS, gamma5, representations::Bispinor};
    use spenso::trace;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let ctx = LorentzCtx::new(&bmhv_settings(), &model)?;
    let name = |name: &str| Atom::var(symbol!(format!("early_trace_test::{name}")));
    let spin = |end: &str| Bispinor {}.new_rep(4).to_symbolic([name(end)]);
    let full = Minkowski {}.new_rep(GS.dim).to_symbolic([name("a")]);
    let barred = Minkowski {}.new_rep(4).to_symbolic([name("x")]);
    let label = |data: Atom| function!(symbol!("early_trace_test::F"; Scalar), data);
    let open = function!(AGS.gamma, spin("i"), spin("j"), barred);
    for (graph, text, wanted) in [
        (
            "an index",
            label(function!(GS.emr_mom, 0, full)),
            Some("IndexInScalarData"),
        ),
        (
            "a word",
            label(trace!(idenso::bis!(4), gamma5!())),
            Some("WordInScalarData"),
        ),
        ("a control", label(Atom::num(1)), None),
    ] {
        let text = text * &open;
        let before = early_traces::seen().0;
        let watch = Watch::start(graph);
        assert_eq!(ctx.closed_traces_first(&text)?, text, "{graph}");
        watch.finish()?;
        let (asked, refusals) = early_traces::seen();
        assert!(asked > before, "{graph}: the algebra was not asked");
        let refusals: Vec<_> = refusals
            .into_iter()
            .filter(|((of, _), _)| of == graph)
            .collect();
        let wanted: Vec<_> = wanted
            .map(|name| ((graph.to_owned(), name.to_owned()), 1))
            .into_iter()
            .collect();
        assert_eq!(refusals, wanted, "{graph}");
    }
    Ok(())
}

/// The algebra before the integration leaves the first three arguments of a denominator letter by letter: its line, its
/// momentum and its squared mass, which are what the integral is made of. The value beside it is the one without it. Two
/// Levi-Civita tensors with three common indices stand beside it: the algebra writes them as a chain, and it is compared as
/// the integration reads it, written out again.
#[test]
fn the_algebra_leaves_the_denominator_beside_two_epsilon_tensors() -> Result<()> {
    use crate::uv::approx::{integrated::Integrated, prefactor::difference_is_zero};
    use idenso::epsilon::EPSILON_SYMBOL;
    test_initialise()?;
    let model = load_generic_model("scalars");
    let ctx = LorentzCtx::new(&bmhv_settings(), &model)?;
    let algebra = ctx.pre_integration_algebra();
    let four = |name: &str| {
        Minkowski {}.to_symbolic([
            Atom::num(4),
            Atom::var(symbol!(format!("denominator_test::{name}"))),
        ])
    };
    let volume =
        |last: &str| function!(*EPSILON_SYMBOL, four("a"), four("b"), four("x"), four(last));
    let text = volume("c")
        * volume("e")
        * function!(GS.emr_mom, 2, four("c"))
        * function!(GS.emr_mom, 3, four("e"));
    let momentum = function!(GS.emr_mom, 1, Minkowski {}.to_symbolic([Atom::var(GS.dim)]));
    let denominator = GS.den(
        Atom::num(1),
        momentum.clone(),
        mass(),
        function!(SPENSO_TAG.dot, momentum.clone(), momentum.clone()) - mass(),
    );
    let first = |value: &Atom| {
        let mut all = Vec::new();
        value.visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == GS.den
            {
                all.push(
                    f.iter()
                        .take(3)
                        .map(|argument| argument.to_owned())
                        .collect::<Vec<_>>(),
                );
            }
            true
        });
        all
    };
    let simplify = |text: &Atom| crate::uv::approx::integrated::simplify(text, &algebra);
    let beside = simplify(&(&text * denominator.pow(-1)))?;
    let found = first(&beside);
    assert!(!found.is_empty(), "{beside}");
    for arguments in found {
        assert_eq!(
            arguments,
            [Atom::num(1), momentum.clone(), mass()],
            "{beside}"
        );
    }
    let one = beside.replace_map(|part, _, out| {
        if matches!(part, AtomView::Fun(f) if f.get_symbol() == GS.den) {
            **out = Atom::num(1);
        }
    });
    let read = |value: &Atom| Integrated::materialize_tensor_view(value.as_view());
    let alone = read(&simplify(&text)?)?;
    let not_zero = difference_is_zero(&ctx, &alone)?;
    assert!(not_zero.is_some(), "the control has a value: {alone}");
    let difference = difference_is_zero(&ctx, &(read(&one)? - alone))?;
    assert!(difference.is_none(), "{difference:?}");
    Ok(())
}

/// A spinor `Pow` beside a spinor `Add` must be declined cleanly by
/// `trace_factorized_mul` (never expanding a `Pow` and duplicating dummies),
/// and a summed trace with spectators, endpoints, signs, and mixed spaces must
/// match full BMHV simplification without early traces.
#[test]
fn early_trace_f11_spinor_pow_declined_and_summed_trace_with_spectators_exact() -> Result<()> {
    use idenso::dirac::AGS;
    use idenso::representations::Bispinor;
    use spenso::structure::representation::{Minkowski, RepName};
    test_initialise()?;
    let model = load_generic_model("scalars");
    let ctx = LorentzCtx::new(&bmhv_settings(), &model)?;
    let spin = Bispinor {}.new_rep(4);
    let full_d = Minkowski {}.new_rep(GS.dim);
    let bar4 = Minkowski {}.new_rep(4);

    let i0 = spin.to_symbolic([Atom::var(symbol!("f11_test::i0"))]);
    let i1 = spin.to_symbolic([Atom::var(symbol!("f11_test::i1"))]);
    let mu = full_d.to_symbolic([Atom::var(symbol!("f11_test::mu"))]);
    let nu = full_d.to_symbolic([Atom::var(symbol!("f11_test::nu"))]);
    let rho = bar4.to_symbolic([Atom::var(symbol!("f11_test::rho"))]);
    let sig = bar4.to_symbolic([Atom::var(symbol!("f11_test::sig"))]);

    // 1. Spinor `Pow` beside spinor `Add`: must not panic or duplicate indices.
    let g_pow = function!(AGS.gamma, &i0, &i1, &mu).pow(Atom::num(2));
    let spin_add = function!(AGS.gamma, &i1, &i0, &nu) + function!(AGS.gamma, &i1, &i0, &rho);
    let expr_pow = g_pow * spin_add;
    let out_pow = ctx.closed_traces_first(&expr_pow)?;
    assert!(
        out_pow.contains_symbol(AGS.gamma),
        "spinor Pow beside spinor Add must be declined by early trace: {out_pow}"
    );

    // 2. Summed closed trace with spectator tensor + open spinor chain + signs + mixed spaces.
    let j0 = spin.to_symbolic([Atom::var(symbol!("f11_test::j0"))]);
    let j1 = spin.to_symbolic([Atom::var(symbol!("f11_test::j1"))]);
    let k0 = spin.to_symbolic([Atom::var(symbol!("f11_test::k0"))]);
    let k1 = spin.to_symbolic([Atom::var(symbol!("f11_test::k1"))]);
    let spectator = function!(GS.emr_mom, 1, &rho) * function!(AGS.gamma, &k0, &k1, &sig);
    let tr_sum = (function!(AGS.gamma, &j0, &j1, &mu) * function!(AGS.gamma, &j1, &j0, &nu))
        - Atom::num(3) * (function!(AGS.gamma, &j0, &j1, &mu) * function!(AGS.gamma, &j1, &j0, &nu));
    let combined = spectator * tr_sum;
    let traced = ctx.closed_traces_first(&combined)?;
    let red_early = ctx.after_integration(traced)?;
    let red_direct = ctx.after_integration(combined)?;
    assert!(
        crate::uv::approx::prefactor::difference_is_zero(&ctx, &(red_early.clone() - red_direct.clone()))?
            .is_none(),
        "early-trace summed trace with spectator must match direct reduction: early={red_early} vs direct={red_direct}"
    );
    Ok(())
}

/// Option C / `3l_e3` regression: when a product contains two Dirac words (e.g.
/// a closed trace producing `epsilon` beside an open chain sharing 4D bound
/// indices), `integrated::simplify` must expand and contract the residual
/// `(Sum A) * (Sum B)` so `g(4, a, b) * chain(..., gamma(4, a), gamma(4, b), ...)`
/// reduces identically regardless of the initial gamma-index ordering.
#[test]
fn integrated_simplify_contracts_unexpanded_trace_chain_product_canonically() -> Result<()> {
    use idenso::dirac::AGS;
    use idenso::representations::Bispinor;
    use spenso::network::library::symbolic::ETS;
    use spenso::structure::representation::{Minkowski, RepName};
    test_initialise()?;
    let model = load_generic_model("scalars");
    let ctx = LorentzCtx::new(&bmhv_settings(), &model)?;
    let spin = Bispinor {}.new_rep(4);
    let bar4 = Minkowski {}.new_rep(4);
    let bar4_compact = bar4.to_symbolic([]);

    let s0 = spin.to_symbolic([Atom::var(symbol!("e3_prod_test::s0"))]);
    let s1 = spin.to_symbolic([Atom::var(symbol!("e3_prod_test::s1"))]);
    let a = bar4.to_symbolic([Atom::var(symbol!("e3_prod_test::a"))]);
    let b = bar4.to_symbolic([Atom::var(symbol!("e3_prod_test::b"))]);
    let c = bar4.to_symbolic([Atom::var(symbol!("e3_prod_test::c"))]);
    let q_c = function!(GS.emr_mom, 1, &c);
    let q_a = function!(GS.emr_mom, 1, &a);
    let q_b = function!(GS.emr_mom, 1, &b);
    let q_compact = function!(GS.emr_mom, 1, &bar4_compact);
    let eps = function!(
        *idenso::epsilon::EPSILON_SYMBOL,
        &q_compact,
        &a,
        &b,
        &c
    );
    let sum_a = Atom::num(-4) * &q_c * ETS.metric_literal(&a, &b)
        - Atom::num(4) * &eps
        + Atom::num(4) * &q_a * ETS.metric_literal(&b, &c)
        + Atom::num(4) * &q_b * ETS.metric_literal(&a, &c);

    let chain_of = |gammas: &[&Atom]| -> Atom {
        let mut args = vec![s0.clone(), s1.clone()];
        for g in gammas {
            args.push(function!(
                AGS.gamma,
                Atom::var(spenso::network::tags::SPENSO_TAG.chain_in),
                Atom::var(spenso::network::tags::SPENSO_TAG.chain_out),
                (*g).clone()
            ));
        }
        args.push(function!(
            AGS.projm,
            Atom::var(spenso::network::tags::SPENSO_TAG.chain_in),
            Atom::var(spenso::network::tags::SPENSO_TAG.chain_out)
        ));
        let mut fb = symbolica::atom::FunctionBuilder::new(spenso::network::tags::SPENSO_TAG.chain);
        for arg in args {
            fb = fb.add_arg(arg);
        }
        fb.finish()
    };

    // Two mathematically identical orderings of the open-chain sum (matching
    // the exact `VAL1` vs `VAL2` forms observed on `3l_e3` node 3).
    let sum_b1 = Atom::num(-4) * chain_of(&[&a]) * ETS.metric_literal(&b, &c)
        - Atom::num(4) * chain_of(&[&b]) * ETS.metric_literal(&a, &c)
        + Atom::num(2) * chain_of(&[&b, &c, &a])
        + Atom::num(4) * chain_of(&[&c]) * ETS.metric_literal(&a, &b);
    let sum_b2 = Atom::num(-2) * chain_of(&[&b, &a, &c])
        - Atom::num(4) * chain_of(&[&a]) * ETS.metric_literal(&b, &c)
        + Atom::num(4) * chain_of(&[&c]) * ETS.metric_literal(&a, &b);

    let spaces = idenso::dirac::BmhvSpaces::new(GS.dim, hat())?;
    let alg = idenso::tensor::AlgebraSettings {
        gamma: Some(
            idenso::dirac::GammaSimplifySettings::canonical()
                .with_scheme(idenso::dirac::GammaScheme::Bmhv(spaces)),
        ),
        epsilon: true,
        ..Default::default()
    };
    let r1 = crate::uv::approx::integrated::simplify(&(&sum_a * &sum_b1), &alg)?;
    let r2 = crate::uv::approx::integrated::simplify(&(&sum_a * &sum_b2), &alg)?;
    assert!(
        !r1.contains_symbol(ETS.metric) && !r2.contains_symbol(ETS.metric),
        "all 4D metrics must be contracted into the chain: r1={r1}, r2={r2}"
    );
    let (_, n1) = crate::uv::approx::open_slots::bound_normal_form_signed(&r1);
    let (_, n2) = crate::uv::approx::open_slots::bound_normal_form_signed(&r2);
    assert!(
        crate::uv::approx::prefactor::difference_is_zero(&ctx, &(r1.clone() - r2.clone()))?
            .is_none(),
        "both orderings must simplify to identical values: r1={r1} (norm={n1}) vs r2={r2} (norm={n2})"
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// FeynKit's tensor reducer counts every metric of a sum that is not split into
// its terms as part of the loop block, also a barred or hatted one
// (`feynkit-tensor`, `reduction/blocks.rs`, `block_rows_with`), and then
// multiplies it by `4/d` or `dh/d`. The tests below ask whether that can be
// seen in a value of the vacuum integration.
// ---------------------------------------------------------------------------

/// The equal-mass vacuum graph of `loops` loops (the tadpole, the sunset, the
/// tetrahedron) with propagators to the first power; the tadpole's to the
/// third.
fn vacuum_graph(loops: i64) -> Atom {
    let s = &vakint::symbols::S;
    let momentum = |n: i64| function!(s.k, n);
    let line = |n: i64, from: i64, to: i64, q: Atom| {
        function!(s.prop, n, function!(s.edge, from, to), q, mass(), 1)
    };
    match loops {
        1 => tadpole(3),
        2 => sunset(),
        3 => function!(
            s.topo,
            line(1, 1, 2, momentum(1))
                * line(2, 2, 3, momentum(2))
                * line(3, 3, 1, momentum(3))
                * line(4, 1, 4, momentum(3) - momentum(1))
                * line(5, 2, 4, momentum(1) - momentum(2))
                * line(6, 3, 4, momentum(2) - momentum(3))
        ),
        _ => unreachable!("one to three loops"),
    }
}

/// `K(1).K(last)` in the full space.
fn first_dot_last(last: i64) -> Atom {
    dot(k(1, compact(full())), k(last, compact(full())))
}

/// Whether `difference` is zero as a rational function of `epsilon`, the mass,
/// the masters and the metrics that stand in it.
fn vanishes(difference: &Atom) -> bool {
    difference.expand().is_zero() || difference.together().expand().is_zero()
}

/// Whether `numerator` is a product with a sum, or a power of a sum, as a
/// factor, as it is written.
fn has_sum_as_factor(numerator: &Atom) -> bool {
    let is_sum = |factor: AtomView<'_>| match factor {
        AtomView::Add(_) => true,
        AtomView::Pow(power) => matches!(power.get_base(), AtomView::Add(_)),
        _ => false,
    };
    matches!(numerator.as_view(), AtomView::Mul(product) if product.iter().any(is_sum))
}

/// Which of the two reductions served this process so far: with the fast table
/// on (the default) it answered every loop tensor, with
/// `GAMMALOOP_FAST_VACUUM_TENSOR=0` it answered none and Vakint's call of
/// FeynKit's reducer was made. With `GAMMALOOP_FAST_VACUUM_TENSOR_CHECK=1` the
/// table was compared with that reducer at least once, and without it never.
/// nextest runs every test in its own process.
fn assert_who_reduced(what: &str) {
    use crate::uv::approx::{fast_vacuum_tensor::repo_adapter as fast, prefactor};
    let [accepted, gate, grammar, checked, mismatch] = fast::stats();
    let misses = prefactor::TENSOR_MEMO_COUNTS
        .misses
        .load(std::sync::atomic::Ordering::Relaxed);
    println!(
        "{what}: fast table on {}, accepted {accepted}, refused {gate} + {grammar}, checked \
         {checked}, mismatches {mismatch}; tables made {misses}",
        fast::enabled_raw()
    );
    if fast::enabled_raw() {
        assert!(accepted > 0, "{what}: the fast table was not asked");
        assert_eq!((gate, grammar, mismatch), (0, 0, 0), "{what}");
        assert_eq!(
            checked > 0,
            fast::check_raw(),
            "{what}: {checked} comparisons"
        );
    } else {
        assert_eq!(accepted, 0, "{what}: the fast table is switched off");
        assert!(misses > 0, "{what}: FeynKit's reducer was not asked");
    }
}

/// value(g N) = g value(N) and its variants for the vacuum graph of `loops`
/// loops, with a barred and with a hatted metric; the numerators are not
/// multiplied out.
fn split_metrics_keep_their_value(loops: i64) -> Result<()> {
    test_initialise()?;
    split_metrics_keep_their_value_in("direct", &direct_ctx()?, loops)?;
    split_metrics_keep_their_value_in("tagged", &bmhv_ctx()?, loops)?;
    assert_who_reduced(&format!("{loops} loops"));
    Ok(())
}

/// The direct method on the `scalars` model with a `regularization` block.
fn direct_ctx() -> Result<LorentzCtx> {
    Ok(LorentzCtx::new(
        &direct_c_settings(),
        &scalars_with_regularization()?,
    )?)
}

fn split_metrics_keep_their_value_in(scheme: &str, lorentz: &LorentzCtx, loops: i64) -> Result<()> {
    let (graph, last) = (vacuum_graph(loops), loops);
    let value = |numerator: &Atom| integrate(lorentz, numerator, graph.clone());
    let kk = first_dot_last(last);
    let bracket = mass() + &kk;
    let of_bracket = value(&bracket)?;
    let of_kk = value(&kk)?;
    assert!(!vanishes(&of_bracket) && !vanishes(&of_kk));
    let d = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);

    for (name, space, wrong) in [
        (
            "hatted",
            hatted(),
            Atom::num(-2) * Atom::var(GS.dim_epsilon) / &d,
        ),
        ("barred", barred(), Atom::num(4) / &d),
    ] {
        let g = metric(slot(space.clone(), "nu"), slot(space.clone(), "rho"));

        // (a) the metric beside the bracket
        let numerator = &g * &bracket;
        assert!(has_sum_as_factor(&numerator), "{numerator}");
        let found = value(&numerator)?;
        let difference = &found - &g * &of_bracket;
        assert!(
            vanishes(&difference),
            "{scheme}, {loops} loops, {name}, (a): got {found}, difference {difference}"
        );
        // the comparison would see the fault
        assert!(!vanishes(&(&found * &wrong - &g * &of_bracket)));

        // (b) the metric inside the bracket, beside open loop momenta
        let open = k(1, slot(space.clone(), "nu")) * k(last, slot(space.clone(), "rho"));
        let of_open = value(&open)?;
        let inside = mass() * &g + &kk * &g + &open;
        let numerator = &bracket * &inside;
        assert!(has_sum_as_factor(&numerator), "{numerator}");
        let found = value(&numerator)?;
        let squared = value(&(&bracket * &bracket))?;
        let with_open = value(&(&bracket * &open))?;
        let difference = &found - &g * &squared - &with_open;
        assert!(
            vanishes(&difference),
            "{scheme}, {loops} loops, {name}, (b): got {found}, difference {difference}"
        );
        // the average of two open loop momenta, g_X / d, pole by pole
        for power in -loops..=-1 {
            let difference =
                laurent(lorentz, &(&of_open * &d), power)? - &g * laurent(lorentz, &of_kk, power)?;
            assert!(
                vanishes(&difference),
                "{scheme}, {loops} loops, {name}, average, epsilon^{power}: {difference}"
            );
        }

        // (c) the metric beside a bracket and a split product of loop momenta,
        // and the same product written with the metric and open slots
        let split = dot(
            k(1, compact(space.clone())),
            k(last, compact(space.clone())),
        );
        let of_split = value(&(&bracket * &split))?;
        assert!(!vanishes(&of_split));
        let found = value(&(&g * &bracket * &split))?;
        let difference = &found - &g * &of_split;
        assert!(
            vanishes(&difference),
            "{scheme}, {loops} loops, {name}, (c): got {found}, difference {difference}"
        );
        let contracted = metric(slot(space.clone(), "a"), slot(space.clone(), "b"))
            * k(1, slot(space.clone(), "a"))
            * k(last, slot(space.clone(), "b"));
        let found = value(&(&bracket * &contracted))?;
        let difference = &found - &of_split;
        assert!(
            vanishes(&difference),
            "{scheme}, {loops} loops, {name}, (d): got {found}, difference {difference}"
        );
    }
    Ok(())
}

#[test]
fn split_metrics_keep_their_value_at_one_loop() -> Result<()> {
    split_metrics_keep_their_value(1)
}

#[test]
fn split_metrics_keep_their_value_at_two_loops() -> Result<()> {
    split_metrics_keep_their_value(2)
}

#[test]
fn split_metrics_keep_their_value_at_three_loops() -> Result<()> {
    split_metrics_keep_their_value(3)
}

/// Shapes the tests above do not have, at one and two loops: a bracket with an
/// external momentum, four open loop momenta, and a split metric that shares
/// one index with a loop momentum.
#[test]
fn split_metrics_keep_their_value_beside_external_momenta_and_on_a_loop_momentum() -> Result<()> {
    test_initialise()?;
    for (scheme, lorentz) in [("direct", direct_ctx()?), ("tagged", bmhv_ctx()?)] {
        for loops in 1..=2 {
            let (graph, last) = (vacuum_graph(loops), loops);
            let value = |numerator: &Atom| integrate(&lorentz, numerator, graph.clone());
            for (name, space) in [("hatted", hatted()), ("barred", barred())] {
                let what = format!("{scheme}, {loops} loops, {name}");
                let at = |index: &str| slot(space.clone(), index);

                // (e) up to four open loop momenta, two of them split
                let full_bracket = mass() + dot(k(1, compact(full())), q(compact(full())));
                let split_bracket =
                    mass() + dot(k(last, compact(space.clone())), q(compact(space.clone())));
                let brackets = full_bracket.pow(Atom::num(2)) * split_bracket.pow(Atom::num(2));
                let g = metric(at("nu"), at("rho"));
                let of_brackets = value(&brackets)?;
                assert!(!vanishes(&of_brackets), "{what}, (e)");
                let numerator = &g * &brackets;
                assert!(has_sum_as_factor(&numerator), "{numerator}");
                let found = value(&numerator)?;
                let difference = &found - &g * &of_brackets;
                assert!(
                    vanishes(&difference),
                    "{what}, (e): got {found}, difference {difference}"
                );

                // (f) the metric moves the index of a loop momentum
                let bracket = mass() + first_dot_last(last);
                let moved = metric(at("nu"), at("a")) * k(1, at("a")) * k(last, at("rho"));
                let written = k(1, at("nu")) * k(last, at("rho"));
                let of_written = value(&(&bracket * &written))?;
                assert!(!vanishes(&of_written), "{what}, (f)");
                let found = value(&(&bracket * &moved))?;
                let difference = &found - &of_written;
                assert!(
                    vanishes(&difference),
                    "{what}, (f): got {found}, difference {difference}"
                );
            }
        }
    }
    assert_who_reduced("further shapes");
    Ok(())
}

/// What the reducer is given: for the numerators of the tests above every loop
/// tensor is one product of loop momenta, without a metric and without a sum;
/// with the shield, and also without it (the split alone).
#[test]
fn loop_tensors_hold_no_metric_and_no_sum() -> Result<()> {
    use crate::uv::approx::prefactor;
    test_initialise()?;
    let lorentz = direct_ctx()?;
    let mut tensors = 0;
    for loops in 1..=3 {
        let (graph, last) = (vacuum_graph(loops), loops);
        let kk = first_dot_last(last);
        let bracket = mass() + &kk;
        for space in [hatted(), barred(), full()] {
            let g = metric(slot(space.clone(), "nu"), slot(space.clone(), "rho"));
            let open = k(1, slot(full(), "nu")) * k(last, slot(full(), "rho"));
            for numerator in [
                &g * &bracket,
                &bracket * (mass() * &g + &kk * &g + &open),
                &g * bracket.pow(Atom::num(2)),
            ] {
                let written = vakint_rename(numerator.as_view());
                let mut aliases = SpectatorAliases::default();
                let shielded = lorentz.before_canonicalize(written.clone(), &mut aliases)?;
                for text in [shielded, written] {
                    let expression = VakintExpression::try_from(text * &graph)
                        .map_err(|error| eyre!("vakint expression: {error}"))?;
                    for term in prefactor::collect(&expression)? {
                        for (loop_part, _, _) in &term.groups {
                            let factors: Vec<AtomView<'_>> = match loop_part.as_view() {
                                AtomView::Mul(product) => product.iter().collect(),
                                AtomView::Num(_) => Vec::new(),
                                other => vec![other],
                            };
                            tensors += usize::from(!factors.is_empty());
                            for factor in factors {
                                assert!(prefactor::is_loop_form(factor), "{loop_part}");
                            }
                            for head in
                                [vakint::symbols::S.g, vakint::symbols::S.metric, ETS.metric]
                            {
                                assert!(!loop_part.contains_symbol(head), "{loop_part}");
                            }
                            loop_part.as_view().visitor(&mut |part| {
                                assert!(!matches!(part, AtomView::Add(_)), "{loop_part}");
                                true
                            });
                        }
                    }
                }
            }
        }
    }
    println!("loop tensors looked at: {tensors}");
    // seven of each text: 1, 4 and 2 of the three numerators; with and without
    // the shield, three metrics, three graphs
    assert_eq!(tensors, 126);
    Ok(())
}

/// The control: handed to FeynKit's reducer directly, a barred or hatted
/// metric comes back with the factor `4/d` or `dh/d` if a sum with a Lorentz
/// object stands beside it or if it stands in such a sum, and unchanged in a
/// product without a sum. When the reducer is repaired this test has to be
/// changed: then all factors are one.
#[test]
fn control_reducer_called_directly_changes_a_split_metric_of_a_sum() -> Result<()> {
    test_initialise()?;
    let reducer = feynkit_tensor::TensorReducer::new(full()).with_integrated_head(GS.loop_mom);
    let ll = first_dot_last(1);
    let mut wrong = Vec::new();
    for (name, space) in [("hatted", hatted()), ("barred", barred()), ("full", full())] {
        let g = metric(slot(space.clone(), "nu"), slot(space.clone(), "rho"));
        let fault = &space / full();
        for (what, numerator, factor) in [
            ("product", &g * &ll, Atom::one()),
            ("beside a sum", &g * (mass() + &ll), fault.clone()),
            (
                "in the terms of a sum",
                mass() * &g + &ll * &g,
                fault.clone(),
            ),
        ] {
            let source = reducer.admit(numerator.clone())?;
            let found = reducer
                .reduce(&source)?
                .into_expression()?
                .into_expression();
            println!("{name}, {what}: {numerator} -> {found}");
            if !vanishes(&(&found - &numerator * &factor)) {
                wrong.push(format!("{name}, {what}: {found}, expected factor {factor}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    Ok(())
}

/// Vakint's own step in front of the reducer, without the shield and without
/// the split into monomials: a free metric beside a closed loop square comes
/// back without a factor. Vakint first takes the square out under a name, so
/// the reducer gets the metric alone; the case of the control is not reached
/// here. A metric with Vakint's head (the head of [`vakint_rename`]) comes back
/// with its own slots; one with Spenso's head comes back without its space.
#[test]
fn vakint_alone_gives_a_split_metric_no_factor() -> Result<()> {
    test_initialise()?;
    let mut settings = rustred().true_settings();
    // the loop square comes back as `dot(k(1), k(1))`, as it is written below
    settings.use_dot_product_notation = true;
    let vakint = crate::utils::vakint()?;
    let s = &vakint::symbols::S;
    let d = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
    let square = function!(s.dot, function!(s.k, 1), function!(s.k, 1));
    let bracket = mass() + &square;
    let mut expression = VakintExpression::try_from(tadpole(3))
        .map_err(|error| eyre!("vakint expression: {error}"))?;
    expression.canonicalize(&settings, &vakint.topologies, false)?;
    let mut wrong = Vec::new();
    for (name, space) in [
        ("hatted", hatted()),
        ("barred", barred()),
        ("full", d.clone()),
    ] {
        let (nu, rho) = (slot(space.clone(), "nu"), slot(space.clone(), "rho"));
        let label = |name: &str| Atom::var(symbol!(format!("uv_bmhv_test::{name}")));
        for (head, g, back) in [
            (
                "vakint",
                function!(s.g, &nu, &rho),
                function!(s.g, &nu, &rho),
            ),
            (
                "spenso",
                metric(nu.clone(), rho.clone()),
                function!(s.g, label("nu"), label("rho")),
            ),
        ] {
            let mut case = expression.clone();
            assert_eq!(case.0.len(), 1);
            case.0[0].numerator = &g * &bracket;
            case.tensor_reduce(vakint, &settings)?;
            let found = case.0[0].numerator.clone();
            println!("{name}, {head}: {found}");
            if !vanishes(&(&found - &back * &bracket)) {
                wrong.push(format!("{name}, {head}: {found}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    Ok(())
}
