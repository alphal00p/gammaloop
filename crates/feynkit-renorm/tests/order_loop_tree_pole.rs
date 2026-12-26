//! The missing-input line for a pole of the tree side on a class that is not a
//! ghost-number-1 fit class: such a class (an antighost or auxiliary leg) is
//! neither enumerated nor fitted and the loop does not apply the antighost
//! equation, so the pole identity there is a missing input, named, never passed
//! (`order_loop::tree_poles_off_the_fit_classes`, which `partial_closing` adds
//! to its missing inputs).

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    brst::without_loop_factor,
    functional::LocalFunctional,
    order_loop::{MissingInput, tree_poles_off_the_fit_classes},
    spec::Model,
    store::OrderStore,
    tree_side::TreeSeries,
};

const POLE_OFF_THE_FIT_CLASSES: &str =
    "the tree side has a pole on this class, which is not a fit class";

fn store_at(model: &Model, path: &str) -> OrderStore {
    let raw = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut text = String::new();
    if path.ends_with(".gz") {
        std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&raw[..]), &mut text)
            .unwrap();
    } else {
        text = String::from_utf8(raw).unwrap();
    }
    OrderStore::from_json(model, &text).unwrap()
}

const LOOP_STORE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/order_loop/sm_loop_store_T2.json.gz"
);

/// A planted tree side of order 2 with a pole at `eps^-2` on one class and a
/// zero at `eps^-1`: the class is named with its check when it is not among
/// the fit classes, and not named when it is; a zero is no pole.
#[test]
fn a_tree_side_pole_off_the_fit_classes_is_named() {
    let model = Model::builtin("sm_one_family").unwrap();
    let store = store_at(&model, LOOP_STORE);
    let ds = without_loop_factor(
        model.fields(),
        &store.entry("deltaS1").unwrap().coefficient((0, -1)),
        1,
    )
    .unwrap();
    let (class, part) = ds
        .by_class()
        .unwrap()
        .into_iter()
        .find(|(c, _)| {
            let mut s = c.clone();
            s.sort();
            s == ["B", "B"]
        })
        .expect("deltaS1 on B B");
    let tree = TreeSeries {
        terms: BTreeMap::from([(-2, part), (-1, LocalFunctional::default())]),
        upto: 0,
    };
    let missing = tree_poles_off_the_fit_classes(&model, &tree, &BTreeSet::new(), 2).unwrap();
    assert_eq!(missing.len(), 1, "{missing:?}");
    let m: &MissingInput = &missing[0];
    assert_eq!(m.class, "B B");
    assert_eq!(m.check, "order 2: pole identity at eps^-2 on B B");
    assert_eq!(m.order, 2);
    assert!(
        m.object.starts_with(POLE_OFF_THE_FIT_CLASSES),
        "{}",
        m.object
    );
    let mut sorted = class.clone();
    sorted.sort();
    let fit = BTreeSet::from([sorted]);
    assert!(
        tree_poles_off_the_fit_classes(&model, &tree, &fit, 2)
            .unwrap()
            .is_empty()
    );
}
