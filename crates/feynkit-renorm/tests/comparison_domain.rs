//! The public comparisons of written models by value refuse an empty domain (no dimension or no seed: an empty loop
//! finds no failure) and carry the evidence of a visit per claimed group; [`FamilyComparison::outcomes`] never calls
//! a group that was not examined equal.
//!
//! The certified M13 entry itself (one entry, the fixed domain `order_l::M13_SCOPE`) and its plant through production
//! (1 against 0 on a supported expression) are in `tests/order_two_synthetic.rs`.

use std::collections::HashMap;

use feynkit_renorm::closed_list::{self, ReaderRefusalKind, StoreDeclared};
use feynkit_renorm::model_values::{
    Scope, compare, compare_in_family, compare_with_vertices, compared_groups,
};
use serde_json::{Value, json};

/// An admitted empty store (`compare_with_vertices` takes the store's admission).
fn no_store() -> closed_list::AdmittedStore {
    closed_list::admit_store_file(br#"{"entries": []}"#, &StoreDeclared::default())
        .expect("the empty store admitted")
}

/// A written model with one scalar `phi` and one rule `(op_k, [phi, phi])` per coupling expression (colour and
/// Lorentz structure `1`), with the reverse map of its particles (read by `compare_with_vertices`).
fn model(couplings: &[&str]) -> Value {
    let cpl: Vec<Value> = couplings
        .iter()
        .enumerate()
        .map(|(k, e)| json!({"name": format!("GC_{k}"), "expression": e, "orders": [], "value": null}))
        .collect();
    let rules: Vec<Value> = (0..couplings.len())
        .map(|k| {
            json!({"name": format!("V_{k}"), "particles": ["phi", "phi"], "color_structures": ["1"],
                   "lorentz_structures": ["L1"], "couplings": [[format!("GC_{k}")]], "loop_order": 0,
                   "role": "tree", "operator": format!("op_{k}"), "grassmann_order": []})
        })
        .collect();
    json!({
        "parameters": [],
        "particles": [{"name": "phi", "color": 1}],
        "lorentz_structures": [{"name": "L1", "structure": "1"}],
        "couplings": cpl,
        "vertex_rules": rules,
        "extensions": {"hepkit_renorm": {"reverse_map": {"particles": {"phi": {"field": "phi", "components": []}}}}},
    })
}

const FULL: Scope<'static> = Scope {
    dims: &[4, 6, 8],
    seeds: &[1, 2],
    operators: None,
    groups_of_a: false,
};

/// THE PLANT: no dimension, no seed, or neither, at each public comparison; the refusal is `EmptyDomain`, before any
/// verdict. Control: the full domain finds `1` against `0` at its six points.
#[test]
fn a_comparison_with_no_dimension_or_no_seed_is_refused() {
    let (a, b) = (model(&["1"]), model(&["0"]));
    let cases: [(&[usize], &[u64]); 3] = [(&[], &[1, 2]), (&[4, 6, 8], &[]), (&[], &[])];
    for (dims, seeds) in cases {
        let s = Scope {
            dims,
            seeds,
            operators: None,
            groups_of_a: false,
        };
        match compare(&a, &b, &s) {
            Ok(c) => panic!(
                "compare at dimensions {dims:?}, seeds {seeds:?}: {} failures in {} comparisons (an empty domain read as a verdict)",
                c.failures.len(),
                c.compared()
            ),
            Err(e) => assert!(
                e.kind == ReaderRefusalKind::EmptyDomain && e.text.starts_with("EmptyDomain"),
                "compare: {:?} {e}",
                e.kind
            ),
        }
        match compare_in_family(&a, &b, &s) {
            Ok(f) => panic!(
                "compare_in_family at dimensions {dims:?}, seeds {seeds:?}: outcomes {:?} (an empty domain read as a verdict)",
                f.outcomes(&compared_groups(&a, &b, &FULL).unwrap())
            ),
            Err(e) => assert!(
                e.kind == ReaderRefusalKind::EmptyDomain && e.text.starts_with("EmptyDomain"),
                "compare_in_family: {:?} {e}",
                e.kind
            ),
        }
        match compare_with_vertices(
            &no_store(),
            &a,
            &[],
            &HashMap::new(),
            &HashMap::new(),
            dims,
            seeds,
        ) {
            Ok(c) => panic!(
                "compare_with_vertices at dimensions {dims:?}, seeds {seeds:?}: {} failures in {} comparisons (an empty domain read as a verdict)",
                c.failures.len(),
                c.compared()
            ),
            Err(e) => assert!(
                e.kind == ReaderRefusalKind::EmptyDomain && e.text.starts_with("EmptyDomain"),
                "compare_with_vertices: {:?} {e}",
                e.kind
            ),
        }
    }
    // control: the full domain
    let c = compare(&a, &b, &FULL).expect("compare on the full domain");
    assert_eq!(c.compared(), 6, "one comparison per point");
    assert_eq!(c.failed_keys.len(), 1, "1 against 0: {:?}", c.failures);
    compare_with_vertices(
        &no_store(),
        &a,
        &[],
        &HashMap::new(),
        &HashMap::new(),
        &[4, 6, 8],
        &[1, 2],
    )
    .expect("compare_with_vertices on the full domain");
}

/// THE PLANT: `outcomes` asked for a group no field examined must not call it equal; every claimed group carries
/// its visits at the six points, and a comparison whose evidence lost one visit is refused `UnvisitedGroup`.
#[test]
fn an_unexamined_group_is_never_called_equal_and_every_claimed_group_carries_its_visits() {
    let a = model(&["2", "1/3"]);
    let fc = compare_in_family(&a, &a, &FULL).expect("the family");
    let keys = compared_groups(&a, &a, &FULL).expect("the groups");
    assert_eq!(keys.len(), 2);
    assert_eq!(fc.per_field.len(), 2, "the companion family");
    let ghost = (
        "op_never".to_owned(),
        vec!["phi".to_owned(), "phi".to_owned()],
    );
    let mut claimed = keys.clone();
    claimed.insert(ghost.clone());
    let o = fc.outcomes(&claimed);
    assert_eq!(
        o[&ghost],
        vec![false, false],
        "outcomes called a group that no field examined equal"
    );
    for k in &keys {
        assert_eq!(o[k], vec![true, true], "{k:?}: examined and equal");
    }
    for (name, _, c) in &fc.per_field {
        assert_eq!(c.domain.len(), 6, "{name}: the domain");
        for k in &keys {
            assert!(c.examined(k), "{name}: {k:?} examined");
            assert_eq!(c.visits[k].len(), 6, "{name}: {k:?} visited at every point");
        }
        c.check_visits(&keys)
            .unwrap_or_else(|e| panic!("{name}: every claimed group visited: {e}"));
        let e = c.check_visits(&claimed).unwrap_err();
        assert!(
            e.kind == ReaderRefusalKind::UnvisitedGroup
                && e.text.starts_with("UnvisitedGroup")
                && e.text.contains("op_never"),
            "{name}: {:?} {e}",
            e.kind
        );
    }
    // a comparison whose evidence lost the visit at (D = 8, seed 2)
    let mut c = fc.per_field[0].2.clone();
    let k0 = keys.first().unwrap().clone();
    assert!(c.visits.get_mut(&k0).unwrap().remove(&(8, 2)));
    assert!(!c.examined(&k0));
    let e = c.check_visits(&keys).unwrap_err();
    assert!(
        e.kind == ReaderRefusalKind::UnvisitedGroup
            && e.text.starts_with("UnvisitedGroup")
            && e.text.contains("op_0"),
        "{:?} {e}",
        e.kind
    );
}
