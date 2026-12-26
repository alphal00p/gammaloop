//! Parity of the scalar vacuum fast path with the legacy evaluation.
//!
//! Included by `fast_path.rs`. The reference is exactly what gammaloop
//! calls for one alias piece: `VakintExpression::evaluate_integral` on the
//! canonicalised term, then `Atom::from(..).expand()`. Equality is
//! STRUCTURAL (`==`), as the fast path requires; a value-only difference is
//! reported separately so that a failure says which one broke.

use symbolica::atom::{Atom, AtomCore};

use super::super::canonical_ibp_cache::VacuumFamily;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, Vakint, VakintExpression, VakintSettings, vakint_parse,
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

/// Every S_4 image of a K6 power tuple gives the legacy value of that image, and the images after
/// the first are served by the cache.
#[test]
fn s4_images_share_one_reduction() {
    let engine = Vakint::new().unwrap();
    let settings = settings(4);
    let base = [2i64, 1, 1, 1, 1, 0];
    let before = super::fast_path_cache_stats();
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
    let after = super::fast_path_cache_stats();
    assert!(after.0 > before.0, "the cache served S_4 images");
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
    retain.evaluation_order = EvaluationOrder(vec![EvaluationMethod::RustRed(
        RustRedEvaluationOptions {
            master_mode: RustRedMasterMode::Retain,
        },
    )]);
    let expression = canonical(&engine, &retain, "topo(I1L(muvsq,2))");
    assert!(
        engine
            .evaluate_scalar_vacuum_fast(&retain, &expression.0[0])
            .is_none()
    );
}
