//! Each planted defect is a required test with its exact refusal or failure. A coefficient `(N_g
//! - n) p0 p1` (zero on the two reconstruction fields, zero at one value `n` of `N_g`) no
//! longer verifies: every verification sample of a symbolic model has its own `N_g`.

mod ng_fits_support;

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    exact::PrimeSequence,
    fingerprint::ISign,
    matching::{MatchingError, verify},
    orders::{ClassSelection, FitOptions, OrderError, elements, match_local},
    readout::Readout,
};
use ng_fits_support::*;
use symbolica::atom::Atom;

/// The barred trace-free `B B` column at order 1 with the datum `monomial (N_g - n) p0 p1`, `n` the value of
/// `N_g` at the context's fingerprinter on the verification prime. Both reconstruction fields see zero, so the
/// fit is zero; the verification draws a fresh `N_g` per sample and refuses the zero fit by name
/// (`MatchingError::Verification` on the class `B B`).
#[test]
fn an_alias_of_one_multiplicity_value_fails_verification() {
    let model = sm_ng(1);
    let ctx = context(&model, 1);
    let c = canonical(&model, &class(&["B", "B"]));
    let b = all_order_basis_on(&model, 0, 1, Some(std::slice::from_ref(&c))).unwrap();
    let f = &b
        .elements
        .iter()
        .find(|e| e.form == 'b' && e.flavour.as_ref().unwrap().degree() == 0)
        .unwrap()
        .functional;
    let fp = ctx.fingerprinter(&ctx.prime(6).unwrap(), 4, ISign::Plus).unwrap();
    let n = fp.scalar_value("N_g").unwrap();
    let ng = Atom::var(feynkit_renorm::functional::parameter(&model, "N_g").unwrap());
    let mut coeff = (ng - Atom::num(n as i64)) * monomial(&ctx, f, 0);
    for p in PrimeSequence::standard().take(2) {
        coeff *= Atom::num(p.p() as i64);
    }
    let datum = scale(&model, f, &coeff);
    assert!(!datum.is_zero());
    let sel = ClassSelection::subset(std::slice::from_ref(&c), "alias");
    let fit = match_local(
        &ctx,
        &pole_data(&model, 1, &datum),
        &[Readout::kf(0, 1).unwrap()],
        &elements(&b),
        &sel,
        &FitOptions::default(),
    );
    match fit {
        Err(OrderError::Matching(MatchingError::Verification { classes, .. })) => {
            assert_eq!(classes, vec![c]);
        }
        // The alias's coefficient is a multiple of the standard pair, which sees nothing; the independent pair
        // sees it: the verification's own refusal by name
        Err(other) if other.to_string().contains("sm_ng.fit_verification: FieldsDisagree:") => {}
        Err(other) => panic!("refused, but not by the verification: {other}"),
        Ok(fit) => panic!(
            "the alias verified: {:?}",
            fit.coefficients().values().collect::<Vec<_>>()
        ),
    }
}

/// A wrong in-support coefficient `(1 + N_g - n)` times the right one would pass `verify` in D = 4, 6, 8, 10 at
/// one scalar point; it fails on the same prime. The verification points of a dimension carry pairwise different
/// values of `N_g`, none the context's own, and the points of two dimensions differ.
#[test]
fn the_verification_draws_a_fresh_multiplicity_per_sample() {
    let model = sm_ng(1);
    let ctx = context(&model, 1);
    let c = canonical(&model, &class(&["B", "B"]));
    let b = all_order_basis_on(&model, 0, 1, Some(std::slice::from_ref(&c))).unwrap();
    let e = b
        .elements
        .iter()
        .find(|e| e.form == 'b' && e.flavour.as_ref().unwrap().degree() == 0)
        .unwrap();
    let coeff = monomial(&ctx, &e.functional, 0);
    let good = scale(&model, &e.functional, &coeff);
    let data = pole_data(&model, 1, &good);
    let field = ctx.prime(6).unwrap();
    let fp = ctx.fingerprinter(&field, 4, ISign::Plus).unwrap();
    let n = fp.scalar_value("N_g").unwrap();
    let ng = Atom::var(feynkit_renorm::functional::parameter(&model, "N_g").unwrap());
    let wrong = scale(&model, &good, &(ng - Atom::num(n as i64) + Atom::num(1)));
    let test = |f, max| {
        verify(
            &ctx,
            &data,
            &[Readout::kf(0, 1).unwrap()],
            1,
            f,
            std::slice::from_ref(&c),
            &[4, 6, 8, 10],
            2,
            61,
            max,
            "review",
        )
    };
    test(&good, 6).unwrap();
    match test(&wrong, 6) {
        Err(MatchingError::Verification {
            dimensions,
            classes,
            ..
        }) => {
            assert_eq!(dimensions, vec![4, 6, 8, 10]);
            assert_eq!(classes, vec![c.clone()]);
        }
        other => panic!("the wrong coefficient verified or failed otherwise: {other:?}"),
    }
    let mut all = Vec::new();
    for d in [4, 6, 8, 10] {
        let points = ctx.verification_points(&field, d, 2).unwrap();
        assert_eq!(points.len(), 2);
        for p in points {
            all.push(p.scalar_value("N_g").unwrap());
        }
    }
    let distinct: std::collections::BTreeSet<u64> = all.iter().copied().collect();
    assert_eq!(distinct.len(), all.len(), "{all:?}");
    assert!(!distinct.contains(&n));
    // a numeric model has no verification points (its verification is unchanged)
    let sm = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    assert!(context(&sm, 1).verification_points(&field, 4, 2).is_err());
}
