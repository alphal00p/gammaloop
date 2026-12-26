//! A fit's measurement reports the verification actually done (`fit_cost::fit_outcome`).

mod ng_fits_support;

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    fit_cost::fit_outcome,
    orders::{ClassSelection, FitOptions, elements, match_local},
    readout::Readout,
};
use ng_fits_support::*;

/// A fit's measurement says what its verification did: "fitted and verified" for a verified fit, "fitted, not
/// verified (<reason>)" for one whose verification was switched off (the six rows labelled verified). On the step
/// path a symbolic model's fit with its verification switched off is refused at the fit (`EvidenceMissing`): only
/// the measurement path (`fit_cost::record_fits`, the test below) runs one.
#[test]
fn a_fit_is_reported_verified_only_when_it_was_verified() {
    let ng = sm_ng(1);
    let ctx = context(&ng, 1);
    let c = canonical(&ng, &class(&["B", "B"]));
    let b = all_order_basis_on(&ng, 0, 1, Some(std::slice::from_ref(&c))).unwrap();
    let els = elements(&b);
    let data = feynkit_renorm::fit_cost::synthetic_data(&ctx, &els).unwrap();
    let sel = ClassSelection::subset(std::slice::from_ref(&c), "the outcome");
    let fit = |opts: &FitOptions| {
        match_local(
            &ctx,
            &pole_data(&ng, 1, &data),
            &[Readout::kf(0, 1).unwrap()],
            &els,
            &sel,
            opts,
        )
        .unwrap()
    };
    let verified = fit(&FitOptions::default());
    assert_eq!(fit_outcome(&verified.dimensions), "fitted and verified");
    let refused = match_local(
        &ctx,
        &pole_data(&ng, 1, &data),
        &[Readout::kf(0, 1).unwrap()],
        &els,
        &sel,
        &FitOptions::unverified("a deliberate skip"),
    )
    .unwrap_err()
    .to_string();
    assert!(refused.starts_with("EvidenceMissing:"), "{refused}");
    let mut skipped = verified.dimensions.clone();
    skipped.verification = feynkit_renorm::orders::Verification::Skipped("a deliberate skip".into());
    assert_eq!(fit_outcome(&skipped), "fitted, not verified (a deliberate skip)");
}

