//! Leg classes, structure counts, split counts and flavour multiplicities
//! against the Python oracle: the exported class lists
//! (`tests/fixtures/classes/*.json.gz`, written by `classes_document` of the
//! export script) and the golden manifest of the all-order basis
//! (`tests/fixtures/golden/all_order_manifest_sm_one_family.json`).
//!
//! Every number is read from a fixture at test time (85 / 168 / 280 classes;
//! 109 / 353 / 879 structures for one family, 571 / 2,892 / 8,875 with three
//! families; 487 hatted ghost-1 elements): none is typed into a test.

mod bases_support;
mod support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    classes::{
        ClassError, ClassSet, HATTED_RANK, LegClass, Q, Support, all_order_classes,
        allowed_dimensions, brst_dimension, by_sector, conjugate_fields, invariant_trace,
        leg_classes, split_structure_counts, structure_counts,
    },
    groups::{GaugeFactor, Rep},
    spec::Model,
};
use serde_json::Value;
use support::json;

fn strings(v: &Value) -> Vec<String> {
    v.as_array()
        .expect("an array")
        .iter()
        .map(|x| x.as_str().expect("a string").to_owned())
        .collect()
}

fn counts(v: &Value) -> Vec<u64> {
    v.as_array()
        .expect("an array")
        .iter()
        .map(|x| x.as_u64().expect("a count"))
        .collect()
}

fn fixture(model: &str) -> Value {
    json(&format!("classes/{model}.json.gz"))
}

fn check_classes(model_name: &str, ghost: i32) {
    let model = Model::builtin(model_name).expect("model");
    let fx = fixture(model_name);
    let rows = fx["classes"][ghost.to_string()].as_array().expect("rows");
    let mine = leg_classes(&model, ghost, None, true, None).expect("classes");
    let total = fx["totals"][ghost.to_string()]["classes"]
        .as_u64()
        .expect("total") as usize;
    assert_eq!(rows.len(), total);
    assert_eq!(
        mine.len(),
        total,
        "{model_name} g{ghost}: number of classes"
    );
    for (c, row) in mine.iter().zip(rows) {
        assert_eq!(
            c.fields,
            strings(&row["fields"]),
            "{model_name} g{ghost}: class order"
        );
        assert_eq!(
            c.dimension.to_string(),
            row["dimension"].as_str().unwrap(),
            "{:?}",
            c.fields
        );
        assert_eq!(
            c.bound.to_string(),
            row["bound"].as_str().unwrap(),
            "{:?}",
            c.fields
        );
        assert_eq!(c.structures, counts(&row["structures"]), "{:?}", c.fields);
        assert_eq!(
            c.signature,
            row["signature"].as_str().unwrap(),
            "{:?}",
            c.fields
        );
        assert_eq!(c.sector, row["sector"].as_str().unwrap(), "{:?}", c.fields);
    }
    let structures: u64 = mine.iter().map(LegClass::n_structures).sum();
    assert_eq!(
        structures,
        fx["totals"][ghost.to_string()]["structures"]
            .as_u64()
            .unwrap()
    );
}

#[test]
fn one_family_classes_and_structure_counts_ghost_0() {
    check_classes("sm_one_family", 0);
}

#[test]
fn one_family_classes_and_structure_counts_ghost_1() {
    check_classes("sm_one_family", 1);
}

#[test]
fn one_family_classes_and_structure_counts_ghost_2() {
    check_classes("sm_one_family", 2);
}

#[test]
fn three_family_classes_ghost_0_1_2() {
    for g in 0..3 {
        check_classes("sm", g);
    }
}

#[test]
fn toy_flavour_classes() {
    for g in 0..3 {
        check_classes("toy_flavour", g);
    }
}

#[test]
fn split_counts_equal_the_oracle_and_its_four_dimensional_part_equals_the_count() {
    let model = Model::builtin("sm_one_family").expect("model");
    let fx = fixture("sm_one_family");
    for g in 0..2 {
        for row in fx["classes"][g.to_string()].as_array().unwrap() {
            let fields = strings(&row["fields"]);
            let want: Vec<(u64, u64)> = row["split"]
                .as_array()
                .unwrap()
                .iter()
                .map(|p| (p[0].as_u64().unwrap(), p[1].as_u64().unwrap()))
                .collect();
            let degree = want.len() as i128 - 1;
            let got = split_structure_counts(&model, &fields, degree, &[], HATTED_RANK).unwrap();
            assert_eq!(got, want, "{fields:?}");
            // the four-dimensional part of a reachable degree is the plain count
            let plain = structure_counts(&model, &fields, degree, true).unwrap();
            for (k, ((a, _), n)) in got.iter().zip(&plain).enumerate() {
                if *a != 0 {
                    assert_eq!(a, n, "{fields:?} k = {k}");
                }
            }
        }
    }
}

#[test]
fn allowed_dimensions_equal_the_oracle() {
    for m in ["sm_one_family", "sm", "toy_flavour"] {
        let model = Model::builtin(m).unwrap();
        let fx = fixture(m);
        for g in 0..2 {
            let mut got: Vec<String> = allowed_dimensions(&model, g)
                .unwrap()
                .iter()
                .map(Q::to_string)
                .collect();
            let mut want = strings(&fx["allowed_dimensions"][g.to_string()]);
            got.sort();
            want.sort();
            assert_eq!(got, want, "{m} g{g}");
        }
    }
}

/// The flavour multiplicities at loop order 1 (the oracle's
/// `FlavourStructures(model, 1).count(fields, 2 - n)`), and the totals with
/// flavour (571 / 2,892 / 8,875 for the three-family Standard Model, read from
/// the fixture).
#[test]
fn flavour_multiplicities_at_order_one() {
    for m in ["sm", "toy_flavour", "sm_one_family"] {
        let model = Model::builtin(m).unwrap();
        let fx = fixture(m);
        for g in 0..3 {
            let set = ClassSet::at_order(&model, g, 1).unwrap();
            let rows = fx["classes"][g.to_string()].as_array().unwrap();
            assert_eq!(set.classes.len(), rows.len());
            for ((c, mult), row) in set.classes.iter().zip(&set.flavour_multiplicity).zip(rows) {
                assert_eq!(
                    *mult,
                    row["flavour_multiplicity"].as_u64().unwrap(),
                    "{m} {:?}",
                    c.fields
                );
            }
            assert_eq!(
                set.structures_with_flavour(),
                fx["totals"][g.to_string()]["structures_with_flavour"]
                    .as_u64()
                    .unwrap(),
                "{m} g{g}"
            );
        }
    }
}

/// The class list at a loop order is a function of the order: at order 2 the
/// flavour multiplicities of the three-family model are not those of order 1
/// (more structures fit under the weight bound), while the leg classes are the
/// same; at one family nothing changes.
#[test]
fn class_sets_depend_on_the_order() {
    let sm = Model::builtin("sm").unwrap();
    let one = ClassSet::at_order(&sm, 0, 1).unwrap();
    let two = ClassSet::at_order(&sm, 0, 2).unwrap();
    assert_eq!(one.classes, two.classes);
    assert!(two.structures_with_flavour() > one.structures_with_flavour());
    for (a, b) in one
        .flavour_multiplicity
        .iter()
        .zip(&two.flavour_multiplicity)
    {
        assert!(b >= a);
    }
    let sm1 = Model::builtin("sm_one_family").unwrap();
    let a = ClassSet::at_order(&sm1, 1, 1).unwrap();
    let b = ClassSet::at_order(&sm1, 1, 2).unwrap();
    assert_eq!(a.structures_with_flavour(), b.structures_with_flavour());
}

/// A support is selected per order and refuses a class that is not a leg class.
#[test]
fn supports_are_per_order_and_refuse_unknown_classes() {
    let model = Model::builtin("sm_one_family").unwrap();
    let set = ClassSet::at_order(&model, 1, 2).unwrap();
    let named = vec![
        vec!["Qbar".to_owned(), "gh_G".to_owned(), "Q".to_owned()],
        vec!["G".to_owned(), "gh_G".to_owned()],
    ];
    let s = Support::from_named(&model, &set, 2, &named).unwrap();
    assert_eq!((s.order, s.len()), (2, 2));
    assert_eq!(s.classes[0], vec!["G".to_owned(), "gh_G".to_owned()]);
    let bad = vec![vec!["G".to_owned(), "G".to_owned()]]; // ghost number 0
    assert!(matches!(
        Support::from_named(&model, &set, 2, &bad),
        Err(ClassError::UnknownField(_))
    ));
}

/// The all-order classes: their split counts summed by form equal the numbers
/// of elements of the oracle's golden all-order manifest (form `b`, form `e`,
/// sterile `e`; at ghost number 1 the 487 hatted elements, counted from the
/// manifest's names).
#[test]
fn all_order_counts_equal_the_manifest() {
    let model = Model::builtin("sm_one_family").unwrap();
    let manifest = json("golden/all_order_manifest_sm_one_family.json");
    for g in 0..2 {
        let mut want: BTreeMap<&str, u64> = BTreeMap::new();
        for el in manifest[format!("ghost_{g}")]["elements"]
            .as_array()
            .unwrap()
        {
            let name = el[0].as_str().unwrap();
            let (cls, form) = name.rsplit_once('_').unwrap();
            let kind = match (form.starts_with('b'), cls.contains('~')) {
                (true, false) => "b",
                (false, false) => "e",
                (false, true) => "e_sterile",
                (true, true) => "b_sterile",
            };
            *want.entry(kind).or_insert(0) += 1;
        }
        let bound = feynkit_renorm::classes::dimension_bound(&model, g).unwrap();
        let mut got: BTreeMap<&str, u64> = BTreeMap::new();
        for (legs, sterile) in all_order_classes(&model, g).unwrap() {
            let dim = legs.iter().fold(Q::int(0), |acc, n| {
                acc + Q::from_rational(&model.fields().get(n).unwrap().dimension)
            });
            let c =
                split_structure_counts(&model, &legs, (bound - dim).floor(), &sterile, HATTED_RANK)
                    .unwrap();
            let four: u64 = c.iter().map(|x| x.0).sum();
            let hat: u64 = c.iter().map(|x| x.1).sum();
            let (kb, ke) = if sterile.is_empty() {
                ("b", "e")
            } else {
                ("b_sterile", "e_sterile")
            };
            if four > 0 {
                *got.entry(kb).or_insert(0) += four;
            }
            if hat > 0 {
                *got.entry(ke).or_insert(0) += hat;
            }
        }
        assert_eq!(got, want, "ghost number {g}");
    }
}

/// Stable in the hatted rank: `r = 4` and `r = 5` agree on every ghost-1 class
/// and sterile variant.
#[test]
fn split_counts_are_stable_in_the_hatted_rank() {
    let model = Model::builtin("sm_one_family").unwrap();
    let bound = feynkit_renorm::classes::dimension_bound(&model, 1).unwrap();
    for (legs, sterile) in all_order_classes(&model, 1).unwrap() {
        let dim = legs.iter().fold(Q::int(0), |acc, n| {
            acc + Q::from_rational(&model.fields().get(n).unwrap().dimension)
        });
        let d = (bound - dim).floor();
        assert_eq!(
            split_structure_counts(&model, &legs, d, &sterile, 4).unwrap(),
            split_structure_counts(&model, &legs, d, &sterile, 5).unwrap(),
            "{legs:?} {sterile:?}"
        );
    }
}

#[test]
fn refusals_by_name() {
    let model = Model::builtin("sm_one_family").unwrap();
    let s = |v: &[&str]| v.iter().map(|x| (*x).to_owned()).collect::<Vec<_>>();
    assert!(matches!(
        split_structure_counts(&model, &s(&["G", "G"]), 2, &[], 3),
        Err(ClassError::HattedRank(3))
    ));
    assert!(matches!(
        split_structure_counts(&model, &s(&["gh_G", "Q", "Qbar"]), 1, &s(&["gh_G"]), 4),
        Err(ClassError::BadSterile(_))
    ));
    assert!(matches!(
        split_structure_counts(&model, &s(&["gh_G", "Q", "src_Q"]), 0, &s(&["src_Q"]), 4),
        Err(ClassError::BadSterile(_))
    ));
    assert_eq!(
        split_structure_counts(&model, &s(&["G", "G", "Q"]), 0, &[], 4).unwrap(),
        vec![(0, 0)]
    );
    assert!(matches!(
        feynkit_renorm::classes::kind_signature(&model, &s(&["b_G"])),
        Err(ClassError::NotALeg(..)) | Err(ClassError::UnknownField(_))
    ));
}

/// Independent checks of the character machinery: `dim s = 1`; the invariant
/// tensors of small SU(3) products; conjugate classes; sectors.
#[test]
fn characters_and_small_invariants() {
    let model = Model::builtin("sm_one_family").unwrap();
    assert_eq!(brst_dimension(&model).unwrap(), Q::int(1));
    let su3 = GaugeFactor::new("G", "SU(3)", "g_s").unwrap();
    // A x A: one invariant (delta); A^3: f and d (2); F x Fbar: 1; F^3: eps (1)
    assert_eq!(
        invariant_trace(&su3, &[(Rep::Adjoint, 1), (Rep::Adjoint, 1)]),
        1
    );
    assert_eq!(
        invariant_trace(
            &su3,
            &[(Rep::Adjoint, 1), (Rep::Adjoint, 1), (Rep::Adjoint, 1)]
        ),
        2
    );
    assert_eq!(
        invariant_trace(&su3, &[(Rep::Fundamental, 1), (Rep::Antifundamental, 1)]),
        1
    );
    assert_eq!(
        invariant_trace(
            &su3,
            &[
                (Rep::Fundamental, 1),
                (Rep::Fundamental, 1),
                (Rep::Fundamental, 1)
            ]
        ),
        1
    );
    // the swap of two adjoints on the delta: +1; the 3-cycle on {f, d}: trace 2 (both cyclic)
    assert_eq!(invariant_trace(&su3, &[(Rep::Adjoint, 2)]), 1);
    assert_eq!(invariant_trace(&su3, &[(Rep::Adjoint, 3)]), 2);
    let classes = leg_classes(&model, 0, None, true, None).unwrap();
    for c in &classes {
        let conj = conjugate_fields(&model, &c.fields).unwrap();
        assert!(classes.iter().any(|d| d.fields == conj), "{:?}", c.fields);
    }
    let sectors = by_sector(&classes);
    assert!(sectors.iter().all(|(k, _)| k.starts_with("g0_")));
    assert_eq!(
        sectors.iter().map(|(_, v)| v.len()).sum::<usize>(),
        classes.len()
    );
}

/// The support of the ghost-1 remainder at orders 1 and 2 (`F^1_1`, `F^1_2`:
/// ghost-1 classes with a graph at that order) against the classes with a
/// graph of an independent count (read from the fixture): a function of the
/// order, every counted class a leg class, the order-2 support containing the
/// order-1 one, and the classes it adds including the source classes.
#[test]
fn ghost_one_supports_at_orders_one_and_two_equal_the_dumps() {
    let model = Model::builtin("sm_one_family").unwrap();
    let doc = bases_support::bases_json("support_dumps.json");
    let rows = doc["rows"].as_array().unwrap();
    let mut supports = Vec::new();
    for order in [1u32, 2] {
        let set = ClassSet::at_order(&model, 1, order).unwrap();
        let dumped: Vec<(Vec<String>, u64)> = rows
            .iter()
            .filter(|r| r["ghost"] == 1 && r["order"] == order as u64)
            .map(|r| {
                assert_eq!(r["status"], "ok");
                let legs: Vec<String> = r["class"]
                    .as_str()
                    .unwrap()
                    .split(' ')
                    .map(str::to_owned)
                    .collect();
                (
                    feynkit_renorm::classes::canonical(&model, &legs),
                    r["graphs"].as_u64().unwrap(),
                )
            })
            .collect();
        // every ghost-1 leg class is dumped once, and nothing else
        assert_eq!(dumped.len(), set.classes.len(), "order {order}");
        for (c, _) in &dumped {
            assert!(set.find(&model, c).is_some(), "{c:?}");
        }
        let named: Vec<Vec<String>> = dumped
            .iter()
            .filter(|(_, g)| *g > 0)
            .map(|(c, _)| c.clone())
            .collect();
        let s = Support::from_named(&model, &set, order, &named).unwrap();
        assert_eq!(s.len(), named.len());
        supports.push(s);
    }
    let (one, two) = (&supports[0], &supports[1]);
    assert!(two.len() > one.len());
    assert!(one.classes.iter().all(|c| two.classes.contains(c)));
    let extra: Vec<&Vec<String>> = two
        .classes
        .iter()
        .filter(|c| !one.classes.contains(c))
        .collect();
    assert!(
        extra
            .iter()
            .any(|c| c.iter().any(|n| n.starts_with("src_"))),
        "{extra:?}"
    );
}

/// The exact reduction that selects independent flavour structures: a column
/// dependent on earlier ones is dropped, the first independent ones are kept
/// (no model at order 1 has dependent structures, so this is tested directly).
#[test]
fn independent_columns_drop_dependent_ones() {
    use feynkit_renorm::{exact::PrimeField, flavour::independent_columns};
    let f = PrimeField::new(101).unwrap();
    let cols = vec![
        vec![1, 2, 3],
        vec![2, 4, 6],
        vec![0, 1, 0],
        vec![1, 3, 3],
        vec![5, 0, 1],
    ];
    assert_eq!(independent_columns(&f, &cols), vec![0, 2, 4]);
}
