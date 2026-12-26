//! The read-off and the last order of the loop on fits of known data
//! (chiral QED, all-order bases computed by the crate, `L = T = 1`): the
//! class data are `c[0, 1] = F + b_d F` with `F` an element of the
//! ghost-number-0 basis whose `b_d` image is non-zero, so the counterterm
//! read off is `deltaS^(1) = -F` (the sign of the read-off), the fits of
//! ghost number 1 hold the diagonal key `(1, 1)` at `L = T`, the pole identity
//! on a ghost-number-1 class that `F`'s image reaches closes when every
//! ghost-number-0 class `b_d` couples to it is fitted, and is NOT run (its
//! classes named as missing inputs) when one of them is not; every
//! ghost-number-1 class that is not fitted is named in the missing list.

mod orders_support;

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::orders::ClassSelection;
use feynkit_renorm::params::GaussianRational;
use feynkit_renorm::{
    functional::LocalFunctional,
    order_loop::{bd_couplings, fit_order, partial_closing, singular_readout},
    orders::{FitOptions, KeyData, all_order, fit_classes},
    store::OrderStore,
};
use orders_support::{chiral_qed, context, equal_value, rational, scale};
use symbolica::atom::Atom;

fn sorted(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

fn sum(a: &LocalFunctional, b: &LocalFunctional) -> LocalFunctional {
    LocalFunctional::integrate(a.density() + b.density()).unwrap()
}

#[test]
fn the_read_off_sign_the_diagonal_keys_at_l_equal_t_and_the_partial_closing() {
    feynkit_renorm::certificate::bd_prunes_not_carried("tests/order_loop_readoff.rs:the_read_off_sign_the_diagonal_keys_at_l_equal_t_and_the_partial_closing", || {
        the_read_off_sign_the_diagonal_keys_at_l_equal_t_and_the_partial_closing_body();
        Ok::<(), std::convert::Infallible>(())
    })
    .unwrap();
}

/// The body of `the_read_off_sign_the_diagonal_keys_at_l_equal_t_and_the_partial_closing`, inside its not-carried scope
/// (a non-closing entry).
fn the_read_off_sign_the_diagonal_keys_at_l_equal_t_and_the_partial_closing_body() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: `Brst::bd_image` refuses an undeclared input.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let model = chiral_qed();
    let ctx = context(&model, 1);
    let basis = all_order(&ctx, 0).unwrap();
    // F: the first ghost-number-0 element with a non-zero b_d image
    // F: the first element with a coupling monomial of the order and a non-zero b_d image,
    // times that monomial (the data carry the loop's coupling grading)
    let (f, img, k0) = basis
        .elements
        .iter()
        .filter_map(|e| {
            let support = ctx.support(&e.functional).unwrap();
            let mono = support.first()?.clone();
            let c = ctx
                .space
                .expression(&[(mono, GaussianRational::real(rational("1")))].into());
            let f = scale(&model, &e.functional, &c);
            let img = ctx.brst.bd_image(&f).unwrap();
            (!img.is_zero()).then(|| (f, img, sorted(&e.leg_class)))
        })
        .next()
        .expect("an element with a coupling and a b_d image");
    let couplings = bd_couplings(&ctx).unwrap();
    // K: a ghost-number-1 class of the image that b_d couples to the class of F
    let k1 = img
        .by_class()
        .unwrap()
        .into_iter()
        .filter(|(_, p)| !p.is_zero())
        .map(|(c, _)| sorted(&c))
        .find(|c| couplings.get(c).is_some_and(|s| s.contains(&k0)))
        .expect("a class of the image coupled to the class of F");
    let data = KeyData::new(
        1,
        BTreeMap::from([((0, 1), sum(&f, &img))]),
        BTreeMap::new(),
        true,
        BTreeMap::new(),
    )
    .unwrap();
    let [g0, g1] = fit_order(
        &ctx,
        &data,
        [&ClassSelection::Enumeration, &ClassSelection::Enumeration],
        1,
        &FitOptions::default(),
    )
    .unwrap();
    // the diagonal keys of ghost number 1 are fitted at L = T (X_T, the restoring solve)
    assert!(g1.contains_key(&(1, 1)), "{:?}", g1.keys());
    assert_eq!(g0.keys().copied().collect::<Vec<_>>(), vec![(0, 1)]);
    // the read-off: deltaS^(1) = -pole(1) = -c0[0, 1] = -F
    let singular = singular_readout(&ctx, &g0).unwrap();
    let minus_f = scale(&model, &f, &Atom::num(-1));
    assert!(
        equal_value(&model, &singular[&1], &minus_f),
        "deltaS^(1) is not -F"
    );
    assert!(!equal_value(&model, &singular[&1], &f), "control: F != -F");
    let lower = OrderStore::new(model.name(), 1).unwrap();
    let all0: Vec<Vec<String>> = fit_classes(&ctx, 0)
        .unwrap()
        .iter()
        .map(|c| sorted(c))
        .collect();
    let all1: BTreeSet<Vec<String>> = fit_classes(&ctx, 1)
        .unwrap()
        .iter()
        .map(|c| sorted(c))
        .collect();
    let name = k1.join(" ");
    let check = format!("order 1: pole identity at eps^-1 on {name}");
    // every ghost-number-0 class fitted: the identity on K closes
    let pc = partial_closing(
        &ctx,
        &lower,
        &g0,
        &g1,
        &all0,
        std::slice::from_ref(&k1),
        &BTreeMap::new(),
        None,
        &couplings,
        1,
    )
    .unwrap();
    assert!(
        pc.closed.iter().any(|c| c.starts_with(&check)),
        "{:?}",
        pc.closed
    );
    // every ghost-number-1 class not fitted is named, with its pole keys and its X_1 row
    let named: BTreeSet<String> = pc
        .missing
        .iter()
        .filter(|m| m.object.starts_with("ghost-number-1 pole keys"))
        .map(|m| m.class.clone())
        .collect();
    let want: BTreeSet<String> = all1
        .iter()
        .filter(|c| **c != k1)
        .map(|c| c.join(" "))
        .collect();
    assert!(!want.is_empty());
    assert_eq!(named, want, "the ghost-number-1 classes not fitted");
    let rows: BTreeSet<String> = pc
        .missing
        .iter()
        .filter(|m| m.check.contains("restoring solve"))
        .map(|m| m.class.clone())
        .collect();
    assert_eq!(rows, want, "the restoring solve's rows");
    // the class of F not fitted: the identity on K is not run, the class is a missing input
    let without: Vec<Vec<String>> = all0.iter().filter(|c| **c != k0).cloned().collect();
    let pc = partial_closing(
        &ctx,
        &lower,
        &g0,
        &g1,
        &without,
        std::slice::from_ref(&k1),
        &BTreeMap::new(),
        None,
        &couplings,
        1,
    )
    .unwrap();
    assert!(
        !pc.closed.iter().any(|c| c.starts_with(&check)),
        "the identity on {name} ran without the class {k0:?}: {:?}",
        pc.closed
    );
    assert!(
        pc.missing
            .iter()
            .any(|m| m.check == check && m.class == k0.join(" ")),
        "{:?}",
        pc.missing
    );
}

/// The per-class fit record that the loop writes
/// (`order_loop::class_fit_record`) is "verified" only with TWO fit dimensions
/// at least, even when the fit was verified, decided and has a verification
/// dimension; with fit dimensions [4, 6] (the control) it is verified.
#[test]
fn a_class_fit_record_with_one_fit_dimension_is_not_verified() {
    use feynkit_renorm::{
        order_loop::class_fit_record,
        orders::{BoundSet, DimensionSet, LocalMatch, TermBound, Verification},
        store::ClassStatus,
    };
    let class = vec!["B".to_owned(), "B".to_owned()];
    let fits = |fit: Vec<usize>| {
        let m = LocalMatch {
            readouts: Vec::new(),
            elements: Vec::new(),
            channels: BTreeMap::new(),
            classes: vec![class.clone()],
            dimensions: DimensionSet {
                fit,
                check: vec![8],
                bounds: BoundSet::single(TermBound {
                    h: 0,
                    t: 0,
                    hatted: false,
                }),
                data_bound: None,
                verification: Verification::Verified(3),
            },
            subset: None,
        };
        BTreeMap::from([((0, 1), m)])
    };
    let one = class_fit_record("E2", &class, &fits(vec![6])).unwrap();
    assert_eq!(one.status, ClassStatus::Unverified);
    assert_eq!(one.verification_dimension, None);
    assert_eq!(one.fit_dimensions, vec![6]);
    let two = class_fit_record("E2", &class, &fits(vec![4, 6])).unwrap();
    assert_eq!(two.status, ClassStatus::Verified);
    assert_eq!(two.verification_dimension, Some(8));
}

fn own_order2_model() -> String {
    let raw = std::fs::read(format!(
        "{}/tests/fixtures/model_equivalence/loop_order2.json.gz",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let mut t = String::new();
    std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&raw[..]), &mut t).unwrap();
    t
}

/// The classes a caller claims proven zero are re-run in the closing on the
/// loop's own insertion model of the order
/// (`order_loop::recheck_proven_zeros`): on an order-2 model `gh_B src_B`
/// re-runs (src_B occurs only in the two-leg rule), `B B` does not (refused by
/// name, with the legs per field); claims without the model, and a claim that
/// does not re-run, refuse `partial_closing` itself.
#[test]
fn proven_zeros_are_re_run_in_the_closing() {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "tests/order_loop_readoff.rs:proven_zeros_are_re_run_in_the_closing",
        || {
            proven_zeros_are_re_run_in_the_closing_body();
            Ok::<(), std::convert::Infallible>(())
        },
    )
    .unwrap();
}

/// The body of `proven_zeros_are_re_run_in_the_closing`, inside its not-carried scope (a non-closing entry).
fn proven_zeros_are_re_run_in_the_closing_body() {
    use feynkit_renorm::order_loop::recheck_proven_zeros;
    let own = own_order2_model();
    let claim = |c: &[&str]| {
        BTreeMap::from([(
            c.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>(),
            "claimed by the caller".to_owned(),
        )])
    };
    let ok = recheck_proven_zeros(&own, &claim(&["gh_B", "src_B"])).unwrap();
    let proof = &ok[&vec!["gh_B".to_owned(), "src_B".to_owned()]];
    assert!(
        proof.starts_with("re-run on the loop's own insertion model (sha256 0b72189c248c")
            && proof.contains("the leg field src_B occurs only in vertex rules of {2} legs"),
        "{proof}"
    );
    let err = recheck_proven_zeros(&own, &claim(&["B", "B"]))
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("B B (claimed: claimed by the caller): no leg field occurs only in vertex rules of fewer than three legs"),
        "{err}"
    );
    // in the closing itself
    let model = chiral_qed();
    let ctx = context(&model, 1);
    let store = OrderStore::new(model.name(), 1).unwrap();
    let none = BTreeMap::new();
    let run = |zero0: &BTreeMap<Vec<String>, String>, own: Option<&str>| {
        partial_closing(
            &ctx,
            &store,
            &none,
            &none,
            &[],
            &[],
            zero0,
            own,
            &BTreeMap::new(),
            1,
        )
        .unwrap_err()
        .to_string()
    };
    let err = run(&claim(&["B", "B"]), None);
    assert!(
        err.contains("claimed proven zero (B B) and no own insertion model"),
        "{err}"
    );
    let err = run(&claim(&["B", "B"]), Some(&own));
    assert!(
        err.contains("proven zeros that do not re-run on the loop's own insertion model"),
        "{err}"
    );
}
