//! Parity of the scalar vacuum fast path with the legacy evaluation.
//!
//! The reference is `VakintExpression::evaluate_integral` on the
//! canonicalised term, then `Atom::from(..).expand()`. Equality is
//! STRUCTURAL (`==`); a value-only difference is reported separately so that
//! a failure says which one broke.

use symbolica::atom::{Atom, AtomCore};
use symbolica::domains::float::Complex;

use super::super::canonical_ibp_cache::{Calibration, VacuumFamily};
use crate::citations::{CitationSource, USED_CITATIONS};
use crate::{
    AlphaLoopOptions, EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, PySecDecOptions,
    RustRedEvaluationOptions, RustRedMasterMode, Vakint, VakintExpression, VakintSettings,
    vakint_parse,
};

fn settings(nterms: i64) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        use_dot_product_notation: false,
        number_of_terms_in_epsilon_expansion: nterms,
        form_exe_path: "/fast-path-tests-must-not-call-form".into(),
        ..Default::default()
    }
}

fn canonical(engine: &Vakint, settings: &VakintSettings, input: &str) -> VakintExpression {
    let mut expression = VakintExpression::try_from(vakint_parse!(input).unwrap()).unwrap();
    expression
        .canonicalize(settings, &engine.topologies, false)
        .unwrap();
    expression
}

fn legacy(engine: &Vakint, settings: &VakintSettings, expression: &VakintExpression) -> Atom {
    let mut expression = expression.clone();
    expression.evaluate_integral(engine, settings).unwrap();
    Atom::from(expression).expand()
}

/// Every term of `input` served by the fast path, equal to legacy.
fn assert_parity(engine: &Vakint, settings: &VakintSettings, input: &str) {
    let expression = canonical(engine, settings, input);
    let reference = legacy(engine, settings, &expression);
    let mut fast = Atom::Zero;
    for term in &expression.0 {
        fast += engine
            .evaluate_scalar_vacuum_fast(settings, term)
            .unwrap_or_else(|| panic!("{input}: the fast path declined {term:?}"));
    }
    let fast = fast.expand();
    if fast != reference {
        let value_equal = (&fast - &reference).expand().is_zero();
        panic!(
            "{input} (nterms {}): structural mismatch (values equal: {value_equal})\nfast   {fast}\nlegacy {reference}",
            settings.number_of_terms_in_epsilon_expansion
        );
    }
}

fn eps(settings: &VakintSettings) -> String {
    settings.epsilon_symbol.clone()
}

#[test]
fn fast_path_matches_legacy_one_loop() {
    let engine = Vakint::new().unwrap();
    for nterms in [3, 5] {
        let settings = settings(nterms);
        let e = eps(&settings);
        for a in 1..=4 {
            for numerator in [
                "1".to_owned(),
                "dot(k(1),k(1))".to_owned(),
                format!("dot(k(1),k(1))^2*{e}^-1"),
                format!("dot(k(1),k(1))^3*{e}^2"),
            ] {
                assert_parity(
                    &engine,
                    &settings,
                    &format!("({numerator})*topo(I1L(muvsq,{a}))"),
                );
            }
        }
    }
}

#[test]
fn fast_path_matches_legacy_two_loops() {
    let engine = Vakint::new().unwrap();
    for nterms in [3, 5] {
        let settings = settings(nterms);
        let e = eps(&settings);
        for powers in ["1,1,1", "2,1,1", "2,2,1", "0,1,2", "1,0,3", "-1,2,2"] {
            for numerator in [
                "1".to_owned(),
                "dot(k(1),k(2))".to_owned(),
                format!("dot(k(1),k(2))^2*dot(k(2),k(2))*{e}^-2"),
                format!("dot(k(1),k(1))*dot(k(1),k(2))*{e}"),
            ] {
                assert_parity(
                    &engine,
                    &settings,
                    &format!("({numerator})*topo(I2L(muvsq,{powers}))"),
                );
            }
        }
    }
}

#[test]
fn fast_path_matches_legacy_three_loops() {
    let engine = Vakint::new().unwrap();
    let settings = settings(5);
    let e = eps(&settings);
    for powers in [
        "1,1,1,1,1,1",
        "2,1,1,1,1,1",
        "2,2,2,1,1,1",
        "0,1,1,1,1,1",
        "1,1,1,1,1,0",
    ] {
        for numerator in [
            "1".to_owned(),
            "dot(k(1),k(2))*dot(k(2),k(3))".to_owned(),
            format!("dot(k(1),k(3))^2*{e}^-1"),
        ] {
            assert_parity(
                &engine,
                &settings,
                &format!("({numerator})*topo(I3L(muvsq,{powers}))"),
            );
        }
    }
    assert_parity(&engine, &settings, "topo(I3L_pinch_1_6(muvsq,0,1,1,1,2,0))");
}

/// A numerical mass, spectator symbols and sums of terms with different
/// spectators go through the same kernel.
#[test]
fn fast_path_matches_existing_with_spectators_and_numerical_mass() {
    let engine = Vakint::new().unwrap();
    let settings = settings(4);
    let e = eps(&settings);
    for input in [
        format!("(g^2*dot(k(1),k(2))+3/7*{e}*y)*topo(I2L(13/10,2,1,1))"),
        format!("(x*dot(k(1),k(1))/(1-{e}))*topo(I1L(muvsq,3))+y*topo(I2L(muvsq,1,1,1))"),
        "(z*dot(k(2),k(3))^2)*topo(I3L(13/10,1,1,1,1,1,1))".to_owned(),
    ] {
        assert_parity(&engine, &settings, &input);
    }
}

/// With the masters substituted by their exact formulas (the `Symbolic`
/// mode, the only one the fast path serves) the fast path agrees with the
/// existing evaluation; with numerical master values it declines and the
/// existing path decides.
#[test]
fn fast_path_matches_existing_with_substituted_masters() {
    let engine = Vakint::new().unwrap();
    let symbolic = settings(4);
    let mut numerical = settings(4);
    numerical.evaluation_order =
        EvaluationOrder(vec![EvaluationMethod::RustRed(RustRedEvaluationOptions {
            master_mode: RustRedMasterMode::Numerical,
        })]);
    for input in [
        "dot(k(1),k(1))*topo(I1L(muvsq,2))",
        "dot(k(1),k(2))*topo(I2L(muvsq,2,1,1))",
        "dot(k(1),k(2))*topo(I3L(muvsq,1,1,1,1,1,1))",
    ] {
        let expression = canonical(&engine, &symbolic, input);
        let reference = legacy(&engine, &symbolic, &expression);
        let mut fast = Atom::Zero;
        for term in &expression.0 {
            fast += engine
                .evaluate_scalar_vacuum_fast(&symbolic, term)
                .unwrap_or_else(|| panic!("{input}: the fast path declined {term:?}"));
        }
        let fast = fast.expand();
        assert!(
            fast == reference || (&fast - &reference).expand().is_zero(),
            "{input}: fast path differs\nfast   {fast}\nlegacy {reference}"
        );
        let expression = canonical(&engine, &numerical, input);
        for term in &expression.0 {
            assert!(
                engine
                    .evaluate_scalar_vacuum_fast(&numerical, term)
                    .is_none(),
                "{input}: the fast path served numerical masters"
            );
        }
    }
}

/// The symmetry and closed-form states of `family` in every live scope that
/// checked its symmetry.
fn symmetry_states(family: VacuumFamily) -> Vec<(Calibration, Calibration)> {
    let scopes = super::SCOPES.get().expect("a fast-path scope");
    let scopes = scopes.lock().unwrap();
    scopes
        .values()
        .map(|scope| {
            (
                scope.ibp.symmetry(family).unwrap(),
                scope.ibp.calibration(family).unwrap(),
            )
        })
        .filter(|(symmetry, _)| *symmetry != Calibration::Unchecked)
        .collect()
}

/// The symmetry of every shipped family is verified on the shipped data
/// (every symmetry image of every terminal master reduces to that master's
/// row) before canonical keys are used, and the one- and two-loop closed
/// forms are calibrated against the reducer.
#[test]
fn shipped_families_verify_their_symmetry() {
    let engine = Vakint::new().unwrap();
    let settings = settings(4);
    for (family, input) in [
        (VacuumFamily::K1, "topo(I1L(muvsq,2))"),
        (VacuumFamily::K3, "topo(I2L(muvsq,2,1,1))"),
        (VacuumFamily::K6, "topo(I3L(muvsq,2,1,1,1,1,1))"),
    ] {
        assert_parity(&engine, &settings, input);
        let states = symmetry_states(family);
        assert!(
            !states.is_empty(),
            "{family:?}: no scope checked the symmetry"
        );
        for (symmetry, calibration) in states {
            assert_eq!(symmetry, Calibration::Verified, "{family:?} symmetry");
            if family != VacuumFamily::K6 {
                assert_eq!(
                    calibration,
                    Calibration::Verified,
                    "{family:?} closed forms"
                );
            }
        }
    }
}

/// The distinct images of `base` under the symmetry group of `family`.
fn distinct_images(family: VacuumFamily, base: &[i64]) -> Vec<String> {
    let mut images = std::collections::BTreeSet::new();
    for perm in family.symmetries() {
        let mut image = vec![0i64; base.len()];
        for (edge, power) in base.iter().enumerate() {
            image[perm[edge]] = *power;
        }
        images.insert(image);
    }
    images
        .into_iter()
        .map(|image| {
            image
                .iter()
                .map(i64::to_string)
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect()
}

/// Every distinct image of `base` under the symmetry group gives the legacy
/// value of that image, and the canonical cache reduces exactly one
/// representative for the whole orbit: one miss, every other image a hit.
/// The scopes start empty (each test runs in its own process); `warm_up`
/// completes the symmetry and closed-form calibration first, whose own cached
/// rows are not counted.
fn assert_orbit_shares_one_reduction(
    family: VacuumFamily,
    integral: &str,
    base: &[i64],
    warm_up: &str,
) {
    super::clear_fast_path_caches();
    let engine = Vakint::new().unwrap();
    let settings = settings(4);
    assert_parity(&engine, &settings, warm_up);
    let images = distinct_images(family, base);
    assert!(images.len() > 1, "{family:?}: a nontrivial orbit");
    let (hits, misses, _) = super::fast_path_cache_stats();
    for powers in &images {
        assert_parity(
            &engine,
            &settings,
            &format!("topo({integral}(muvsq,{powers}))"),
        );
    }
    let (after_hits, after_misses, _) = super::fast_path_cache_stats();
    assert_eq!(
        after_misses - misses,
        1,
        "{family:?}: one representative reduced"
    );
    assert_eq!(
        after_hits - hits,
        images.len() as u64 - 1,
        "{family:?}: every other distinct image served by the cache"
    );
}

/// The S_4 orbit of a K6 power tuple shares one reduction.
#[test]
fn s4_images_share_one_reduction() {
    assert_orbit_shares_one_reduction(
        VacuumFamily::K6,
        "I3L",
        &[2, 1, 1, 1, 1, 0],
        "topo(I3L(muvsq,1,1,1,1,1,1))",
    );
}

/// The S_3 orbit of a K3 power tuple shares one reduction.
#[test]
fn s3_images_share_one_reduction() {
    assert_orbit_shares_one_reduction(
        VacuumFamily::K3,
        "I2L",
        &[3, 2, 1],
        "topo(I2L(muvsq,1,1,1))",
    );
}

/// The fast path serves a term only when selection, with the Laurent depth of
/// its coefficients, chooses RustRed. AlphaLoop supports four terms; a simple
/// pole of the numerator requires a fifth, so RustRed evaluates that term.
#[test]
fn fast_path_follows_the_coefficient_aware_selection() {
    let engine = Vakint::new().unwrap();
    let mut settings = settings(4);
    settings.evaluation_order = EvaluationOrder(vec![
        EvaluationMethod::AlphaLoop(AlphaLoopOptions::default()),
        EvaluationMethod::RustRed(RustRedEvaluationOptions {
            master_mode: RustRedMasterMode::Symbolic,
        }),
    ]);
    let e = eps(&settings);
    // Beyond AlphaLoop's depth: RustRed is selected and the fast path serves.
    assert_parity(&engine, &settings, &format!("({e}^-1)*topo(I1L(muvsq,2))"));
    // Within AlphaLoop's depth: AlphaLoop is selected and the fast path declines.
    let expression = canonical(&engine, &settings, "topo(I1L(muvsq,2))");
    for term in &expression.0 {
        assert!(
            engine
                .evaluate_scalar_vacuum_fast(&settings, term)
                .is_none(),
            "the fast path served a term that AlphaLoop evaluates"
        );
    }
}

/// The scale logarithms that the normalization replaces over the combined
/// result are not spectators: the fast route declines them, directly and in
/// the shadow run, and the existing path decides.
#[test]
fn fast_path_declines_normalization_vocabulary() {
    let engine = Vakint::new().unwrap();
    let settings = settings(4);
    for spelling in ["vakint::logmUVmu", "vakint::log_mu_sq"] {
        let input = format!("{spelling}*topo(I1L(muvsq,1))+topo(I1L(muvsq,2))");
        let expression = canonical(&engine, &settings, &input);
        let reference = legacy(&engine, &settings, &expression);
        let mut value = Atom::Zero;
        for term in &expression.0 {
            let spectator = Atom::from(VakintExpression(vec![term.clone()]))
                .contains_symbol(crate::utils::vakint_macros::vk_symbol!(spelling));
            let direct = engine.evaluate_scalar_vacuum_fast(&settings, term);
            let shadow = engine
                .evaluate_scalar_vacuum_shadow(&settings, term)
                .unwrap();
            let existing = legacy(&engine, &settings, &VakintExpression(vec![term.clone()]));
            assert_eq!(
                shadow.value.expand(),
                existing,
                "{input}: never the fast value"
            );
            if spectator {
                assert!(direct.is_none(), "{input}: the fast path served {spelling}");
                assert_eq!(shadow.verdict, super::FastPathShadowVerdict::Declined);
            } else {
                assert_eq!(direct.map(|fast| fast.expand()), Some(existing));
                assert_eq!(shadow.verdict, super::FastPathShadowVerdict::Identical);
            }
            value += shadow.value;
        }
        assert_eq!(value.expand(), reference, "{input}");
    }
}

/// The fast path declines outside its domain and the legacy path decides.
#[test]
fn fast_path_declines_outside_its_domain() {
    let engine = Vakint::new().unwrap();
    // not MSbar
    let mut other = settings(5);
    other.integral_normalization_factor = LoopNormalizationFactor::FMFTandMATAD;
    let expression = canonical(&engine, &other, "topo(I1L(muvsq,2))");
    assert!(
        engine
            .evaluate_scalar_vacuum_fast(&other, &expression.0[0])
            .is_none()
    );
    // not Symbolic
    let mut retain = settings(5);
    retain.evaluation_order =
        EvaluationOrder(vec![EvaluationMethod::RustRed(RustRedEvaluationOptions {
            master_mode: RustRedMasterMode::Retain,
        })]);
    let expression = canonical(&engine, &retain, "topo(I1L(muvsq,2))");
    assert!(
        engine
            .evaluate_scalar_vacuum_fast(&retain, &expression.0[0])
            .is_none()
    );
}

/// Settings whose `Debug` text differs between equal values (the PySecDec
/// options' `HashMap`s iterate in a per-instance order) and whose worker count
/// differs still share one data scope and every normalised row.
#[test]
fn equal_settings_share_scopes_and_rows() {
    super::clear_fast_path_caches();
    let engine = Vakint::new().unwrap();
    let fresh = |n_cores: usize| {
        let mut options = PySecDecOptions::default();
        for i in 0..32 {
            options
                .numerical_parameters
                .insert(format!("m{i}"), Complex::new(f64::from(i), 0.0));
        }
        let mut settings = settings(4);
        settings
            .evaluation_order
            .0
            .push(EvaluationMethod::PySecDec(options));
        settings.n_cores = n_cores;
        settings
    };
    let input = "dot(k(1),k(2))*topo(I2L(muvsq,2,1,1))";
    let footprint = || {
        let scopes = super::SCOPES
            .get()
            .expect("a fast-path scope")
            .lock()
            .unwrap();
        let rows = scopes
            .values()
            .map(|scope| scope.rows.lock().unwrap().len())
            .sum::<usize>();
        (scopes.len(), rows)
    };
    assert_parity(&engine, &fresh(1), input);
    let first = footprint();
    assert!(first.1 > 0, "the first evaluation caches its rows");
    for n_cores in [1, 2, 1] {
        assert_parity(&engine, &fresh(n_cores), input);
        assert_eq!(
            footprint(),
            first,
            "{n_cores} cores: a scope or row was rebuilt"
        );
    }
}

/// A served value records the RustRed citation, as the legacy RustRed path
/// does.
#[test]
fn served_values_record_the_rustred_citation() {
    let engine = Vakint::new().unwrap();
    let settings = settings(3);
    let expression = canonical(&engine, &settings, "topo(I1L(muvsq,2))");
    for term in &expression.0 {
        assert!(
            engine
                .evaluate_scalar_vacuum_fast(&settings, term)
                .is_some()
        );
    }
    assert!(USED_CITATIONS.is_recorded(CitationSource::RustRed));
}

/// The shadow run returns the existing value and reports the comparison.
#[test]
fn shadow_returns_the_existing_value() {
    let engine = Vakint::new().unwrap();
    let settings = settings(4);
    let input = "dot(k(1),k(2))*topo(I2L(muvsq,2,1,1))";
    let expression = canonical(&engine, &settings, input);
    let reference = legacy(&engine, &settings, &expression);
    let mut value = Atom::Zero;
    for term in &expression.0 {
        let shadow = engine
            .evaluate_scalar_vacuum_shadow(&settings, term)
            .unwrap();
        assert_eq!(shadow.verdict, super::FastPathShadowVerdict::Identical);
        let existing = legacy(&engine, &settings, &VakintExpression(vec![term.clone()]));
        assert_eq!(shadow.value.expand(), existing, "never the fast value");
        value += shadow.value;
    }
    assert_eq!(value.expand(), reference);
}

/// The fast route serves `input` exactly when `served`, directly and in the
/// shadow run; the shadow value is always the existing one. Returns the
/// existing value of the whole input.
fn assert_route(engine: &Vakint, settings: &VakintSettings, input: &str, served: bool) -> Atom {
    let expression = canonical(engine, settings, input);
    let reference = legacy(engine, settings, &expression);
    let mut value = Atom::Zero;
    for term in &expression.0 {
        let existing = legacy(engine, settings, &VakintExpression(vec![term.clone()]));
        let direct = engine.evaluate_scalar_vacuum_fast(settings, term);
        let shadow = engine
            .evaluate_scalar_vacuum_shadow(settings, term)
            .unwrap();
        assert_eq!(
            shadow.value.expand(),
            existing,
            "{input}: never the fast value"
        );
        if served {
            assert_eq!(
                direct.map(|fast| fast.expand()),
                Some(existing),
                "{input}: direct"
            );
            assert_eq!(shadow.verdict, super::FastPathShadowVerdict::Identical);
        } else {
            assert!(direct.is_none(), "{input}: the fast path served {term:?}");
            assert_eq!(shadow.verdict, super::FastPathShadowVerdict::Declined);
        }
        value += shadow.value;
    }
    assert_eq!(value.expand(), reference, "{input}");
    reference
}

/// A mass spelled with a scale logarithm that the normalization replaces
/// (`vakint::logmUVmu`, `vakint::log_mu_sq`) keeps its value on the existing
/// path: the value of an ordinary mass symbol renamed afterwards, with the
/// distinct scale `mursq`. The fast route declines it, directly and in the
/// shadow run.
#[test]
fn masses_spelled_with_the_normalization_vocabulary_keep_their_value() {
    let engine = Vakint::new().unwrap();
    for nterms in [2, 4] {
        let settings = settings(nterms);
        let control = assert_route(
            &engine,
            &settings,
            "topo(I1L(user_space::mass_control,1))",
            true,
        );
        for spelling in ["vakint::logmUVmu", "vakint::log_mu_sq"] {
            let input = format!("topo(I1L({spelling},1))");
            let value = assert_route(&engine, &settings, &input, false);
            let renamed = control
                .replace(
                    vakint_parse!("user_space::mass_control")
                        .unwrap()
                        .to_pattern(),
                )
                .with(vakint_parse!(spelling).unwrap().to_pattern())
                .expand();
            assert!(
                (&value - &renamed).expand().is_zero(),
                "{input} (nterms {nterms}): {value} differs from the renamed control {renamed}"
            );
        }
    }
}

/// A spectator that the existing path's final `simplify_real` rewrites over
/// the combined result (`log(x^2)` into `2*log(x)`, products of exponentials)
/// is declined by the fast route, directly and in the shadow run, and the
/// existing path decides. A polynomial spectator is still served.
#[test]
fn fast_path_declines_spectators_that_simplification_rewrites() {
    let engine = Vakint::new().unwrap();
    let settings = settings(2);
    let _ = assert_route(
        &engine,
        &settings,
        "user_space::x^2*topo(I1L(muvsq,1))",
        true,
    );
    for input in [
        "log(user_space::x^2)*topo(I1L(muvsq,1))",
        "exp(user_space::x)*topo(I1L(muvsq,1))",
        "user_space::x^(user_space::a+1)*topo(I1L(muvsq,1))",
    ] {
        let _ = assert_route(&engine, &settings, input, false);
    }
}

/// A scale named like the first protected mass symbol
/// (`vakint::protected_mass_symbol_0`) does not capture a mass spelled with
/// the scale logarithm `vakint::logmUVmu`: its value is that of an ordinary
/// mass symbol renamed afterwards, at the same scale, which stays in the
/// result. The fast route declines it, directly and in the shadow run.
#[test]
fn protected_masses_avoid_the_settings_symbols() {
    let engine = Vakint::new().unwrap();
    let scale = "vakint::protected_mass_symbol_0";
    let settings = VakintSettings {
        mu_r_sq_symbol: scale.into(),
        ..settings(2)
    };
    let control = assert_route(
        &engine,
        &settings,
        "topo(I1L(user_space::mass_control,1))",
        true,
    );
    let value = assert_route(&engine, &settings, "topo(I1L(vakint::logmUVmu,1))", false);
    let renamed = control
        .replace(
            vakint_parse!("user_space::mass_control")
                .unwrap()
                .to_pattern(),
        )
        .with(vakint_parse!("vakint::logmUVmu").unwrap().to_pattern())
        .expand();
    assert!(
        (&value - &renamed).expand().is_zero(),
        "{value} differs from the renamed control {renamed}"
    );
    assert!(value.contains_symbol(symbolica::symbol!(scale)), "{value}");
}

/// A mass that the existing path's final `simplify_real` rewrites
/// (`log(x^2)` into `2*log(x)`) is declined by the fast route, directly and
/// in the shadow run, and the existing path decides. A polynomial mass is
/// still served.
#[test]
fn fast_path_declines_masses_that_simplification_rewrites() {
    let engine = Vakint::new().unwrap();
    let settings = settings(2);
    let _ = assert_route(&engine, &settings, "topo(I1L(user_space::x^2,1))", true);
    let _ = assert_route(
        &engine,
        &settings,
        "topo(I1L(log(user_space::x^2),1))",
        false,
    );
}
