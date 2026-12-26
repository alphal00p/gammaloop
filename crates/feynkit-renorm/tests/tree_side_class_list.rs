//! `T_L` is tested on the model's FULL class list of ghost number 1 (`model_fit_classes`), not on
//! `leg_classes(model, 1, physical = false)`.
//!
//! PLANTED CONTROL: the old set, taken as the candidate list, fails the equality (it misses the classes only the
//! all-order enumeration adds; they are named).

use feynkit_renorm::classes::{canonical, leg_classes};
use feynkit_renorm::orders::model_fit_classes;
use feynkit_renorm::spec::Model;
use feynkit_renorm::tree_side::tree_side_classes;

#[test]
fn t_l_is_tested_on_the_full_class_list_and_planted_the_old_set_misses_the_all_order_classes() {
    let m = Model::builtin("sm_one_family").unwrap();
    let full = model_fit_classes(&m, 1).unwrap();
    assert_eq!(tree_side_classes(&m).unwrap(), full);
    // PLANTED: the old candidate list (leg_classes, physical = false) is not the full list
    let old: Vec<Vec<String>> = leg_classes(&m, 1, None, false, None)
        .unwrap()
        .into_iter()
        .map(|c| canonical(&m, &c.fields))
        .collect();
    assert_ne!(old, full, "the old set must fail the equality");
    let missing: Vec<String> = full
        .iter()
        .filter(|c| !old.contains(c))
        .map(|c| c.join(" "))
        .collect();
    let extra: Vec<String> = old
        .iter()
        .filter(|c| !full.contains(c))
        .map(|c| c.join(" "))
        .collect();
    eprintln!("only in the full list: {missing:?}; only in the old set: {extra:?}");
    assert!(extra.is_empty(), "the full list contains the old set");
    assert_eq!(
        (full.len(), old.len(), missing.len()),
        (171, 168, 3),
        "{missing:?}"
    );
}
