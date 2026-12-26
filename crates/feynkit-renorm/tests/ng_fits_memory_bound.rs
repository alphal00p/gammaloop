//! The memory bound of a joint fit counts the buffers live at once (the kept evaluators, the last evaluator's
//! per-dimension matrices AND their `vstack` copies; the dense copies at a point), reproduced on the fixture.

use feynkit_renorm::{
    exact::PrimeField,
    fit_cost::{FitLayout, WORD},
    params::ParametricMatrix,
};

/// The fixture: one column, one class, four rows in each of two fit dimensions, one exponent, twelve evaluators.
/// While the last evaluator stacks, the eleven kept evaluators, its per-dimension parts and their stacked copies are
/// live: 1,664 bytes of matrix payload, which the former bound (1,600) missed. The bound now has the stacking phase
/// (exactly that payload), the preparing phase and the point (three dense copies of the largest component), and is
/// their largest.
#[test]
fn the_bound_counts_the_live_buffers_of_the_last_evaluators_stacking() {
    let field = PrimeField::standard();
    let block = ParametricMatrix::from_values(field, &[vec![1], vec![2], vec![3], vec![4]]);
    let dims = vec![block.clone(), block];
    let entries = |m: &ParametricMatrix| m.terms().values().map(|v| v.len() as u128).sum::<u128>();
    let layout = FitLayout {
        columns: 1,
        classes: 1,
        rows_per_dimension: 4,
        fit_dimensions: vec![6, 8],
        channels: 1,
        components: 1,
        largest: (1, 1, 4),
        support_max: 1,
        support_union: 1,
        element_exponents: 1,
        evaluators: 12,
        points: 4,
        stored_entries: 8,
        data_entries: 8,
        largest_dense_entries: 8,
    };
    let retained = (0..layout.evaluators - 1)
        .map(|_| {
            (
                ParametricMatrix::vstack(&dims),
                ParametricMatrix::vstack(&dims),
            )
        })
        .collect::<Vec<_>>();
    let a_parts = dims.clone();
    let r_parts = dims;
    let a_m = ParametricMatrix::vstack(&a_parts);
    let r_m = ParametricMatrix::vstack(&r_parts);
    let buffers = retained
        .iter()
        .map(|(a, r)| entries(a) + entries(r))
        .sum::<u128>()
        + a_parts.iter().chain(&r_parts).map(entries).sum::<u128>()
        + entries(&a_m)
        + entries(&r_m);
    let live = WORD * buffers;
    assert_eq!(live, 1664);
    assert_eq!(layout.evaluator_bytes(), 128);
    assert_eq!(layout.stacking_bytes(), live);
    assert_eq!(layout.preparing_bytes(), 1536 + 2 * 4 * WORD);
    assert_eq!(layout.point_bytes(), 1536 + 3 * 8 * WORD);
    assert_eq!(layout.bound_bytes(), 1728);
    assert!(live <= layout.bound_bytes());
    let record = layout.to_json();
    assert_eq!(record["bound_bytes"], "1728");
    assert_eq!(record["stacking_bytes"], "1664");
}
