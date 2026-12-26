//! The cost of the joint fits (`fit_cost`): the layout of a fit read from the real elements and classes,
//! its allocation bound by the code's rule, and synthetic data of full support fitted and recovered by
//! value (the pilot's input).

mod ng_fits_support;

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    fit_cost::{WORD, fit_layout, synthetic_data},
    matching::{combine, counts},
    orders::{ClassSelection, FitOptions, elements, match_local},
    readout::Readout,
};
use ng_fits_support::*;

/// The units `B B` and `Qbar Q B` at order 1: the layout's rows are the rows of `matching::counts` (elements
/// touching each class plus the margin), its columns the elements, its bound the code's rule; the synthetic
/// data of full support are fitted (complex fit, both embeddings, real coefficients) and recovered.
#[test]
fn the_layout_and_the_pilot_of_a_joint_fit() {
    let ng = sm_ng(1);
    let ctx = context(&ng, 1);
    let units = [
        canonical(&ng, &class(&["B", "B"])),
        canonical(&ng, &class(&["Qbar", "Q", "B"])),
    ];
    let basis = all_order_basis_on(&ng, 0, 1, Some(&units)).unwrap();
    let els = elements(&basis);
    let classes: Vec<Vec<String>> = units.to_vec();
    let opts = FitOptions::default();
    let layout = fit_layout(&ctx, &els, &classes, &opts, true).unwrap();
    let rows: usize = counts(&els, &classes, ctx.margin)
        .iter()
        .map(|(_, n)| n)
        .sum();
    assert_eq!(layout.columns, els.len());
    assert_eq!(layout.rows_per_dimension, rows);
    assert_eq!(layout.components, 2, "two disjoint units");
    assert_eq!(
        layout.element_exponents, 1,
        "the elements carry no parameter"
    );
    assert_eq!(layout.evaluators, 2 * opts.max_primes);
    assert_eq!(
        layout.dense_bytes(),
        (rows * opts.fit_dimensions.len() * els.len()) as u128 * WORD
    );
    // per-component storage: each unit is one component; its rows times its columns
    let cnt = counts(&els, &classes, ctx.margin);
    let per_class: std::collections::BTreeMap<&Vec<String>, usize> =
        cnt.iter().map(|(c, n)| (c, *n)).collect();
    let stored: u128 = classes
        .iter()
        .map(|c| {
            let cols = els.iter().filter(|e| e.classes.contains(c)).count() as u128;
            (per_class[c] * opts.fit_dimensions.len()) as u128 * cols
        })
        .sum();
    assert_eq!(layout.stored_entries, stored);
    assert!(layout.bound_bytes() < layout.global_bound_bytes());
    assert!(layout.component_bytes() < layout.dense_bytes());
    let data = synthetic_data(&ctx, &els).unwrap();
    let sel = ClassSelection::subset(&classes, "the pilot's two units");
    let fit = match_local(
        &ctx,
        &pole_data(&ng, 1, &data),
        &[Readout::kf(0, 1).unwrap()],
        &els,
        &sel,
        &opts,
    )
    .unwrap();
    let fitted = combine(&ctx, &els, fit.coefficients()).unwrap();
    assert!(
        equal_by_value(&ng, &fitted, &data, &classes),
        "the synthetic data recovered"
    );
    let nonzero = fit
        .coefficients()
        .values()
        .filter(|p| !p.is_empty())
        .count();
    assert_eq!(
        nonzero,
        els.len(),
        "full support: every element carries a coefficient"
    );
    eprintln!("{}", layout.to_json());
}
