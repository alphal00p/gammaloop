//! Parity of the scalar vacuum fast route with the existing evaluation.
//!
//! The reference is `VakintExpression::evaluate_integral` on the
//! canonicalised expression, then `Atom::from(..).expand()`. With symbolic
//! masters (`substitute_masters: false`) equality is STRUCTURAL (`==`); a
//! value-only difference is reported separately so that a failure says which
//! one broke. With substituted (numerical) masters the values are compared.

use symbolica::atom::{Atom, AtomCore};

use super::super::canonical_ibp_cache::{Calibration, VacuumFamily};
use super::{FastPathShadowVerdict, fast_path_cache_stats};
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, MATADOptions,
    RustRedEvaluationOptions, Vakint, VakintExpression, VakintSettings, vakint_parse,
};

fn settings(nterms: i64, substitute_masters: bool) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions { substitute_masters },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        use_dot_product_notation: false,
        number_of_terms_in_epsilon_expansion: nterms,
        run_time_decimal_precision: 32,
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

fn fast(
    engine: &Vakint,
    settings: &VakintSettings,
    expression: &VakintExpression,
    input: &str,
) -> Atom {
    let mut fast = Atom::Zero;
    for term in &expression.0 {
        fast += engine
            .evaluate_scalar_vacuum_fast(settings, term)
            .unwrap_or_else(|| panic!("{input}: the fast route declined {term}"));
    }
    fast.expand()
}

/// Every term of `input` served by the fast route, structurally equal to the
/// existing evaluation.
fn assert_parity(engine: &Vakint, settings: &VakintSettings, input: &str) {
    let expression = canonical(engine, settings, input);
    let reference = legacy(engine, settings, &expression);
    let fast = fast(engine, settings, &expression, input);
    if fast != reference {
        let value_equal = (&fast - &reference).expand().is_zero();
        panic!(
            "{input} (nterms {}): structural mismatch (values equal: {value_equal})\nfast     {fast}\nexisting {reference}",
            settings.number_of_terms_in_epsilon_expansion
        );
    }
}

fn eps(settings: &VakintSettings) -> String {
    settings.epsilon_symbol.clone()
}

#[test]
fn fast_path_matches_existing_one_loop() {
    let engine = Vakint::new().unwrap();
    for nterms in [3, 5] {
        let settings = settings(nterms, false);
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
fn fast_path_matches_existing_two_loops() {
    let engine = Vakint::new().unwrap();
    for nterms in [3, 5] {
        let settings = settings(nterms, false);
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
fn fast_path_matches_existing_three_loops() {
    let engine = Vakint::new().unwrap();
    let settings = settings(5, false);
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
/// coefficient aliases go through the same kernel.
#[test]
fn fast_path_matches_existing_with_spectators_and_numerical_mass() {
    let engine = Vakint::new().unwrap();
    let settings = settings(4, false);
    let e = eps(&settings);
    for input in [
        format!("(g^2*dot(k(1),k(2))+3/7*{e}*y)*topo(I2L(13/10,2,1,1))"),
        format!("(x*dot(k(1),k(1))/(1-{e}))*topo(I1L(muvsq,3))+y*topo(I2L(muvsq,1,1,1))"),
        "(z*dot(k(2),k(3))^2)*topo(I3L(13/10,1,1,1,1,1,1))".to_owned(),
    ] {
        assert_parity(&engine, &settings, &input);
    }
}

/// With numerical master substitution the fast route agrees in value.
#[test]
fn fast_path_matches_existing_with_substituted_masters() {
    let engine = Vakint::new().unwrap();
    let settings = settings(4, true);
    for input in [
        "dot(k(1),k(1))*topo(I1L(muvsq,2))",
        "dot(k(1),k(2))*topo(I2L(muvsq,2,1,1))",
        "dot(k(1),k(2))*topo(I3L(muvsq,1,1,1,1,1,1))",
    ] {
        let expression = canonical(&engine, &settings, input);
        let reference = legacy(&engine, &settings, &expression);
        let fast = fast(&engine, &settings, &expression, input);
        let difference = (&fast - &reference).expand();
        assert!(
            fast == reference || difference.is_zero(),
            "{input}: fast route differs\nfast     {fast}\nexisting {reference}"
        );
    }
}

/// Every S_4 image of a K6 power tuple gives the existing value of that
/// image, and the images after the first are served by the cache.
#[test]
fn s4_images_share_one_reduction() {
    let engine = Vakint::new().unwrap();
    let settings = settings(4, false);
    let base = [2i64, 1, 1, 1, 1, 0];
    let before = fast_path_cache_stats();
    for perm in VacuumFamily::K6.symmetries() {
        let mut image = [0i64; 6];
        for (edge, power) in base.iter().enumerate() {
            image[perm[edge]] = *power;
        }
        let powers = image
            .iter()
            .map(i64::to_string)
            .collect::<Vec<_>>()
            .join(",");
        assert_parity(&engine, &settings, &format!("topo(I3L(muvsq,{powers}))"));
    }
    let after = fast_path_cache_stats();
    assert!(after.0 > before.0, "the cache served S_4 images");
}

/// The symmetry of every shipped family is verified on the shipped data
/// before canonical keys are used.
#[test]
fn shipped_families_verify_their_symmetry() {
    for (family, artifact_family) in [
        (VacuumFamily::K1, super::ArtifactFamily::UnitMassVacuumK1),
        (VacuumFamily::K3, super::ArtifactFamily::UnitMassVacuumK3),
        (VacuumFamily::K6, super::ArtifactFamily::UnitMassVacuumK6),
    ] {
        let artifact = artifact_family.artifact().unwrap();
        let terminals = artifact_family.terminals().unwrap();
        let scope = super::scope_for(artifact_family, artifact, terminals);
        assert!(scope.enabled);
        let rows = super::RustRedRows {
            reducer: std::cell::RefCell::new(rustred::reduction::Reducer::new(artifact).unwrap()),
            scope: &scope,
            dimension: super::rustred_dimension().unwrap(),
        };
        let powers = vec![1; family.propagators()];
        assert!(scope.ibp.row(&rows, family, &powers).unwrap().is_some());
        assert_eq!(
            scope.ibp.symmetry(family),
            Calibration::Verified,
            "{family:?}"
        );
    }
}

/// The fast route declines outside its domain and the existing path decides.
#[test]
fn fast_path_declines_outside_its_domain() {
    let engine = Vakint::new().unwrap();
    // another backend
    let mut matad = settings(5, false);
    matad.evaluation_order = EvaluationOrder::matad_only(Some(MATADOptions::default()));
    let expression = canonical(&engine, &matad, "topo(I1L(muvsq,2))");
    assert!(
        engine
            .evaluate_scalar_vacuum_fast(&matad, &expression.0[0])
            .is_none()
    );
    // a loop momentum the scalar parser does not know
    let settings = settings(4, false);
    let expression = canonical(&engine, &settings, "dot(k(1),p(1))^2*topo(I1L(muvsq,2))");
    for term in &expression.0 {
        if engine
            .evaluate_scalar_vacuum_fast(&settings, term)
            .is_some()
        {
            // tensor projection produced a scalar numerator: then it must agree
            assert_parity(&engine, &settings, "dot(k(1),p(1))^2*topo(I1L(muvsq,2))");
        }
    }
}

/// The shadow run returns the existing value and reports the comparison.
#[test]
fn shadow_returns_the_existing_value() {
    let engine = Vakint::new().unwrap();
    let settings = settings(4, false);
    let input = "dot(k(1),k(2))*topo(I2L(muvsq,2,1,1))";
    let expression = canonical(&engine, &settings, input);
    let reference = legacy(&engine, &settings, &expression);
    let mut value = Atom::Zero;
    for term in &expression.0 {
        let shadow = engine
            .evaluate_scalar_vacuum_shadow(&settings, term)
            .unwrap();
        assert_eq!(shadow.verdict, FastPathShadowVerdict::Identical);
        let mut existing = term.clone();
        existing.evaluate_integral(&engine, &settings).unwrap();
        assert_eq!(shadow.value, Atom::from(existing), "never the fast value");
        value += shadow.value;
    }
    assert_eq!(value.expand(), reference);
}
