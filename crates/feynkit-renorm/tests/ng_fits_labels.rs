//! The `N_g` bound of a basis row is its density's (flavour factors recomputed); a `flavour` label that disagrees
//! with the density is refused by name (`FlavourLabelMismatch`).

mod ng_fits_support;

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    matching::density_traces,
    order_loop::basis_element,
    orders::{ClassSelection, FitOptions, OrderError, match_local},
    readout::Readout,
};
use ng_fits_support::*;
use symbolica::atom::AtomCore;

/// The JSON row of an all-order element as `feynkit-bases write` exports it, with a given `flavour` label.
fn row(e: &feynkit_renorm::bases::AllOrderElement, flavour: &str) -> serde_json::Value {
    let text = feynkit_renorm::store::to_oracle_text(
        &e.functional.density().expression().to_canonical_string(),
    );
    serde_json::json!({"name": e.name, "class": e.leg_class, "classes": e.classes, "degree": e.degree,
        "density": text, "flavour": flavour})
}

/// The order-1 row `B B` with the trace `Tr(y_u y_u^dag)` relabelled `1` (both labels type on two gauge legs) would
/// admit `N_g` times its traced density. The relabelled row is refused by name (`FlavourLabelMismatch`); the genuine
/// row reads and keeps `OutOfSupport`; an element that carries the label `1` on the traced density (built directly,
/// past the reader) still refuses the fit, since the bound is its density's.
#[test]
fn a_label_that_disagrees_with_its_density_is_refused() {
    let model = sm_ng(1);
    let ctx = context(&model, 1);
    let c = canonical(&model, &class(&["B", "B"]));
    let b = all_order_basis_on(&model, 0, 1, Some(std::slice::from_ref(&c))).unwrap();
    let traced = b
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().unwrap().to_string() == "Tr(y_u y_u^dag)")
        .unwrap();
    let genuine = basis_element(&model, &row(traced, "Tr(y_u y_u^dag)"), false).unwrap();
    assert_eq!(density_traces(&model, &genuine.functional).unwrap(), 1);
    let refused = basis_element(&model, &row(traced, "1"), false).unwrap_err();
    assert!(refused.starts_with("FlavourLabelMismatch"), "{refused}");
    assert!(refused.contains(&traced.name), "{refused}");
    // the datum N_g x (traced density): N_g^1 with one trace is out of the support at order 1
    let datum = scale(
        &model,
        &genuine.functional,
        &monomial(&ctx, &genuine.functional, 1),
    );
    let cls = ClassSelection::subset(&genuine.classes, "trace-grade");
    let fit = |e: &feynkit_renorm::matching::Element| {
        match_local(
            &ctx,
            &pole_data(&model, 1, &datum),
            &[Readout::kf(0, 1).unwrap()],
            std::slice::from_ref(e),
            &cls,
            &FitOptions::default(),
        )
    };
    assert!(matches!(
        fit(&genuine),
        Err(OrderError::OutOfSupport { .. })
    ));
    let mut relabelled = genuine.clone();
    relabelled.flavour = Some(Default::default());
    assert!(matches!(
        fit(&relabelled),
        Err(OrderError::OutOfSupport { .. })
    ));
}

/// Every row of the all-order bases of a few classes (a trace, chains with their hermitian partner on another
/// class, ghost number 1), exported as `feynkit-bases write` does, reads back: its label agrees with its density.
#[test]
fn every_exported_row_agrees_with_its_density() {
    let model = sm_ng(1);
    let mut n = 0;
    for (ghost, fields) in [
        (0, vec!["B", "B"]),
        (0, vec!["Qbar", "U", "Hdag"]),
        (0, vec!["Lbar", "L", "B"]),
        (1, vec!["Qbar", "Q", "gh_W"]),
    ] {
        let c = canonical(&model, &class(&fields));
        let b = all_order_basis_on(&model, ghost, 1, Some(std::slice::from_ref(&c))).unwrap();
        for e in &b.elements {
            let label = e.flavour.as_ref().unwrap().to_string();
            let read = basis_element(&model, &row(e, &label), false)
                .unwrap_or_else(|x| panic!("{}: {x}", e.name));
            assert_eq!(read.flavour, e.flavour);
            n += 1;
        }
    }
    assert!(n > 20, "{n}");
}

