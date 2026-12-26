//! The checks of the stored B\* remainders: C4, C6 on stored data, C10 (a),
//! (a'), (b), (c), C11, C12 and the admission check of C10 (a'). The oracle's
//! store cases and C12 records are read from `tests/fixtures/bstar` (outcome,
//! error class and every item its message names); where the checks are stricter
//! than the oracle (they fail closed on a missing input), the inputs the oracle
//! does not have are given explicitly with the reason, never defaulted. The
//! points where the bookkeeping rules are stronger than the oracle, and
//! reproducers of defects found in it, are tested on variants of the same
//! stores; the admission check runs on the committed one-family and
//! three-family model files, against the scan template's counts
//! (`bstar/admission_reference.json`), and on planted violations of every row.

mod bstar_support;

use std::collections::BTreeMap;

use bstar_support::*;
use feynkit_renorm::store::{ClassRecord, ClassRecords, ClassStatus};
use feynkit_renorm::{
    checks::{
        AdmissionOptions, AdmissionRecord, CheckReport, ForestClasses, GraphTagRecord, Input,
        InsertOptions, Require, StructuralZero, TagWitness, TreeClasses, Trees, ZeroInputs,
        admission_check, check_class_coverage, check_insertable, check_prefix, check_tag_witness,
        model_fingerprint,
    },
    remainders::{
        BstarError, ClassKeys, Coords, Element, Form, INSERTION_FORM_W, PlainStore,
        computed_classes, coords_from_json, rational,
    },
};
use serde_json::{Value, json as j};

// ------------------------------------------------------------------------------------------ helpers

fn classes(v: &Value) -> Vec<Vec<String>> {
    v.as_array()
        .into_iter()
        .flatten()
        .map(|c| {
            c.as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_str().unwrap().to_owned())
                .collect()
        })
        .collect()
}

fn forest(v: &Value) -> ForestClasses {
    v.as_object()
        .into_iter()
        .flatten()
        .map(|(l, per)| {
            (
                l.parse().unwrap(),
                per.as_object()
                    .unwrap()
                    .iter()
                    .map(|(g, cs)| (g.parse().unwrap(), classes(cs)))
                    .collect(),
            )
        })
        .collect()
}

fn tree_classes(v: &Value) -> TreeClasses {
    v.as_object()
        .into_iter()
        .flatten()
        .map(|(l, cs)| (l.parse().unwrap(), classes(cs)))
        .collect()
}

fn trees(v: &Value) -> Trees {
    v.as_object()
        .into_iter()
        .flatten()
        .map(|(l, per)| {
            (
                l.parse().unwrap(),
                per.as_object()
                    .unwrap()
                    .iter()
                    .map(|(n, c)| (n.parse().unwrap(), coords_from_json(c).unwrap()))
                    .collect(),
            )
        })
        .collect()
}

/// The oracle's C12 records and witnesses lack fields that this port refuses
/// to default; they are filled here with the oracle's own defaults (a child
/// without `hatted` is not hatted, without `keys` has none; a record without
/// `order` or `children` has order 1 and none), and a witness without the
/// number of ordinary children gets 0 (vacuous: still valid for C10 (a')).
fn with_oracle_defaults(v: &Value) -> Value {
    let mut v = v.clone();
    fn walk(v: &mut Value) {
        match v {
            Value::Object(o) => {
                if o.contains_key("graphs")
                    && o.contains_key("violations")
                    && !o.contains_key("children")
                {
                    o.insert("children".into(), j!(0));
                }
                if o.contains_key("graph") {
                    o.entry("children").or_insert(j!([]));
                    o.entry("order").or_insert(j!(1));
                    o.entry("keys").or_insert(j!([]));
                }
                if o.contains_key("child") {
                    o.entry("keys").or_insert(j!([]));
                    o.entry("hatted").or_insert(j!(false));
                }
                for x in o.values_mut() {
                    walk(x);
                }
            }
            Value::Array(a) => a.iter_mut().for_each(walk),
            _ => {}
        }
    }
    walk(&mut v);
    v
}

fn structural(v: Option<&Value>) -> Vec<StructuralZero> {
    v.and_then(Value::as_array)
        .into_iter()
        .flatten()
        .map(|z| StructuralZero::from_json(&with_oracle_defaults(z)).unwrap())
        .collect()
}

fn witness(v: Option<&Value>) -> Option<TagWitness> {
    v.map(|w| TagWitness::from_json(&with_oracle_defaults(w)).unwrap())
}

const ORACLE_STORE: &str = "the oracle's plain store: no header, zero keys dropped";

/// The inputs an oracle case does not have, skipped explicitly with the reason.
fn oracle_zeros<'a>(z: &'a [StructuralZero], w: Option<&'a TagWitness>) -> ZeroInputs<'a> {
    ZeroInputs {
        structural: z,
        later_witness: w.map_or_else(
            || Input::Skipped("the oracle's case passes no later witness".into()),
            Input::Given,
        ),
        model_fingerprint: Input::Skipped(
            "the oracle's records hold a boolean admission (no model in the case)".into(),
        ),
    }
}

fn oracle_insert<'a>(z: &'a [StructuralZero], w: Option<&'a TagWitness>) -> InsertOptions<'a> {
    InsertOptions {
        zeros: oracle_zeros(z, w),
        class_records: Input::Skipped(ORACLE_STORE.into()),
        filled_windows: Require::Skip(ORACLE_STORE.into()),
        insertion_form: Require::Skip(ORACLE_STORE.into()),
    }
}

/// The inputs of a store written by this port (every check runs).
fn full_insert<'a>(fd: &'a ClassRecords) -> InsertOptions<'a> {
    InsertOptions {
        zeros: ZeroInputs::none(),
        class_records: Input::Given(fd),
        filled_windows: Require::Check,
        insertion_form: Require::Check,
    }
}

/// Runs one case of the oracle's `stores.json`.
fn run_case(c: &Value) -> Result<CheckReport, BstarError> {
    let store = PlainStore::from_json(&c["store"])?;
    let a = &c["args"];
    let z = structural(a.get("structural"));
    let w = witness(a.get("witness"));
    match c["call"].as_str().unwrap() {
        "check_insertable" => check_insertable(
            &store,
            a["target"].as_u64().unwrap() as u32,
            &oracle_insert(&z, w.as_ref()),
        ),
        "check_class_coverage" => {
            let t = a.get("trees").map(trees);
            check_class_coverage(
                &store,
                &forest(&a["forest_classes"]),
                &tree_classes(&a["tree_classes"]),
                t.as_ref().map_or_else(
                    || Input::Skipped("the oracle's case passes no tree side".into()),
                    Input::Given,
                ),
                &oracle_zeros(&z, w.as_ref()),
            )
        }
        "check_prefix" => check_prefix(&store, &PlainStore::from_json(&a["new"])?)
            .map(|()| CheckReport::default()),
        other => panic!("unknown call {other}"),
    }
}

fn base_case(name: &str) -> Value {
    let doc = json("bstar/stores.json");
    doc["cases"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == name)
        .unwrap()
        .clone()
}

fn coverage(
    c: &Value,
    store: &PlainStore,
    f: &ForestClasses,
    t: Option<&Trees>,
) -> Result<CheckReport, BstarError> {
    check_class_coverage(
        store,
        f,
        &tree_classes(&c["args"]["tree_classes"]),
        t.map_or_else(|| Input::Skipped("not under test".into()), Input::Given),
        &ZeroInputs::none(),
    )
}

/// The store of `GF@3` with every input this port needs: the window filled
/// (the oracle drops zero keys; written here with explicit zeros) and the
/// W-form recorded.
fn complete_gf3() -> PlainStore {
    let mut s = PlainStore::from_json(&base_case("GF@3 at 3")["store"]).unwrap();
    let t = s.target;
    for e in &mut s.entries {
        if let Some((l, vertex)) = feynkit_renorm::checks::bstar_name(&e.name) {
            let keys: Vec<(u32, i32)> = if vertex {
                (0..=t - l).map(|n| (n, 0)).collect()
            } else {
                feynkit_renorm::remainders::auxiliary_window(l, t)
                    .unwrap()
                    .into_iter()
                    .map(|(r, k)| (r, -(k as i32)))
                    .collect()
            };
            for k in keys {
                e.laurent.entry(k).or_default();
            }
        }
    }
    s.insertion_form = Some(INSERTION_FORM_W.into());
    s
}

/// A verified record with its rule-1 record, as the order-l fits write it.
fn verified(fit: &[u32], verify: u32) -> ClassRecord {
    ClassRecord {
        fit_dimensions: fit.to_vec(),
        verification_dimension: Some(verify),
        status: ClassStatus::Verified,
        rule1: Some(
            j!({"what": "test", "fit": fit, "verification": [verify], "h": 0, "t": 0,
            "decided": true, "status": "verified"}),
        ),
    }
}

/// A verified record of every recorded class of the store.
fn recs(store: &PlainStore) -> ClassRecords {
    records_with(store, |_, _| verified(&[6, 8], 10))
}

fn records_with(store: &PlainStore, f: impl Fn(&str, &[String]) -> ClassRecord) -> ClassRecords {
    store
        .remainder_classes
        .iter()
        .map(|(e, cs)| {
            let m: BTreeMap<Vec<String>, ClassRecord> = cs
                .iter()
                .map(|c| {
                    let mut c = c.clone();
                    c.sort();
                    let r = f(e, &c);
                    (c, r)
                })
                .collect();
            (e.clone(), m)
        })
        .collect()
}

// ------------------------------------------------------------------------------------------ the oracle's cases

/// Every store case of the oracle: the same outcome, error class and named
/// items; the inputs the oracle lacks are skipped by name and the skips are
/// reported.
#[test]
fn store_checks_equal_the_oracle() {
    let doc = json("bstar/stores.json");
    let cases = doc["cases"].as_array().unwrap();
    let mut refused = 0;
    for c in cases {
        let name = c["name"].as_str().unwrap();
        refused += usize::from(c["outcome"] != "accept");
        let got = run_case(c);
        if let Ok(r) = &got
            && c["call"] == "check_insertable"
        {
            assert!(!r.skipped.is_empty(), "{name}: the skips are reported");
        }
        same_outcome(name, &c["outcome"], got.map(|_| ()));
    }
    assert!(
        refused > 0 && refused < cases.len(),
        "{refused} of {}",
        cases.len()
    );
}

/// C12 on the oracle's records (with the oracle's defaults written out): the
/// clean witness, the violations, the malformed keys refused, and the
/// validity of every C10 (a') record.
#[test]
fn tag_witness_and_structural_zeros_equal_the_oracle() {
    let doc = json("bstar/witness.json");
    let w = &doc["cases"];
    for key in ["clean", "violated"] {
        let recs: Vec<GraphTagRecord> = w[key]["records"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| GraphTagRecord::from_json(&with_oracle_defaults(r)).unwrap())
            .collect();
        let got = check_tag_witness(&recs, false).unwrap();
        let want = TagWitness::from_json(&with_oracle_defaults(&w[key]["witness"])).unwrap();
        // the oracle's witness counts only graphs with an order
        let orders: Vec<u32> = got
            .orders
            .iter()
            .copied()
            .filter(|o| want.orders.contains(o))
            .collect();
        assert_eq!(
            (got.graphs, &orders, &got.violations),
            (want.graphs, &want.orders, &want.violations),
            "{key}"
        );
        assert_eq!(
            check_tag_witness(&recs, true).is_err(),
            !want.violations.is_empty(),
            "{key}: raise"
        );
    }
    for case in w["refused"].as_array().unwrap() {
        let got = case["records"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| GraphTagRecord::from_json(&with_oracle_defaults(r)))
            .collect::<Result<Vec<_>, _>>()
            .map(|_| ());
        same_outcome("refused C12 record", &case["outcome"], got);
    }
    for z in w["structural_zeros"].as_array().unwrap() {
        let rec = StructuralZero::from_json(&with_oracle_defaults(&z["record"])).unwrap();
        assert_eq!(rec.valid(), z["valid"].as_bool().unwrap(), "{}", z["name"]);
        if let Some(p) = z["problem"].as_str() {
            let mine = rec.problem().unwrap();
            let head = |s: &str| s.split([':', '(']).next().unwrap().trim().to_owned();
            assert_eq!(head(&mine), head(p), "{}", z["name"]);
        }
    }
}

// ------------------------------------------------------------------------------------------ fail closed

/// An order missing from the
/// forest classes, the tree classes or the trees is refused by name; an empty
/// support given explicitly is read as empty.
#[test]
fn a_missing_order_is_refused() {
    let c = base_case("coverage GF@3");
    let store = PlainStore::from_json(&c["store"]).unwrap();
    let f = forest(&c["args"]["forest_classes"]);
    let t = trees(&c["args"]["trees"]);
    coverage(&c, &store, &f, Some(&t)).unwrap();
    let mut only1 = f.clone();
    only1.remove(&2);
    let err = coverage(&c, &store, &only1, Some(&t)).unwrap_err();
    assert!(
        err.to_string().contains("order 2: F^0_2 is not given"),
        "{err}"
    );
    let mut no_g1 = f.clone();
    no_g1.get_mut(&2).unwrap().remove(&1);
    assert!(
        coverage(&c, &store, &no_g1, Some(&t))
            .unwrap_err()
            .to_string()
            .contains("F^1_2 is not given")
    );
    let err = check_class_coverage(
        &store,
        &f,
        &TreeClasses::new(),
        Input::Given(&t),
        &ZeroInputs::none(),
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("order 1: T_1 is not given"),
        "{err}"
    );
    let mut t1 = t.clone();
    t1.remove(&2);
    assert!(
        coverage(&c, &store, &f, Some(&t1))
            .unwrap_err()
            .to_string()
            .contains("order 2: the tree side is not given")
    );
    // the trees skipped: needs a reason, and is reported
    let r = coverage(&c, &store, &f, None).unwrap();
    assert!(r.skipped.iter().any(|s| s.contains("C10 (b)")), "{r:?}");
    let err = check_class_coverage(
        &store,
        &f,
        &tree_classes(&c["args"]["tree_classes"]),
        Input::Skipped(" ".into()),
        &ZeroInputs::none(),
    )
    .unwrap_err();
    assert!(err.to_string().contains("without a reason"), "{err}");
}

/// No ghost numbers, or an antighost not excluded, is
/// refused (C10 (c) is never vacuous).
#[test]
fn field_data_are_required() {
    let c = base_case("coverage GF@3");
    let f = forest(&c["args"]["forest_classes"]);
    let mut store = PlainStore::from_json(&c["store"]).unwrap();
    store.excluded_fields.clear();
    let err = coverage(&c, &store, &f, None).unwrap_err();
    assert!(
        err.to_string().contains("\"agh\" has ghost number -1"),
        "{err}"
    );
    let mut store = PlainStore::from_json(&c["store"]).unwrap();
    store.ghost_numbers.clear();
    assert!(
        coverage(&c, &store, &f, None)
            .unwrap_err()
            .to_string()
            .contains("no ghost numbers")
    );
    // the ghost numbers must cover every field: one named only by the excluded list, one
    // named only by the basis
    let mut store = PlainStore::from_json(&c["store"]).unwrap();
    store.ghost_numbers.remove("agh");
    let err = coverage(&c, &store, &f, None).unwrap_err();
    assert!(
        err.to_string().contains("\"agh\" has no ghost number"),
        "{err}"
    );
    let mut store = PlainStore::from_json(&c["store"]).unwrap();
    store.basis.insert(
        "zz_only_in_the_basis".into(),
        Element {
            class: vec!["phi".into(), "zz".into()],
            form: Form::Barred,
        },
    );
    let err = coverage(&c, &store, &f, None).unwrap_err();
    assert!(
        err.to_string().contains("\"zz\" has no ghost number"),
        "{err}"
    );
}

/// Records given with the skip reasons of `ZeroInputs::none()` (a struct
/// update over it) are refused: the canned reason never stands in for the
/// caller's.
#[test]
fn records_with_the_canned_skip_reasons_are_refused() {
    let c = base_case("no E2, structural zero: valid");
    let store = PlainStore::from_json(&c["store"]).unwrap();
    let z = structural(c["args"].get("structural"));
    assert!(!z.is_empty());
    let err = check_insertable(
        &store,
        3,
        &InsertOptions {
            zeros: ZeroInputs {
                structural: &z,
                ..ZeroInputs::none()
            },
            ..oracle_insert(&[], None)
        },
    )
    .unwrap_err();
    assert!(
        err.to_string()
            .contains("skipped with the reason of ZeroInputs::none()"),
        "{err}"
    );
}

/// A `hatDelta` value on a class the record does
/// not list, or on a ghost-0 class, is refused by name (it would be
/// inserted unchecked).
#[test]
fn a_value_on_an_unrecorded_or_wrong_ghost_class_is_refused() {
    let base = complete_gf3();
    check_insertable(&base, 3, &full_insert(&recs(&base))).unwrap();
    for (el, class, g, msg) in [
        (
            "gpp",
            vec!["gh", "psi", "psibar"],
            Form::Hatted,
            "does not list",
        ),
        (
            "phi_phi_e",
            vec!["phi", "phi"],
            Form::Hatted,
            "ghost number Some(0), the entry has 1",
        ),
    ] {
        let mut s = base.clone();
        s.basis.entry(el.into()).or_insert(Element {
            class: class.iter().map(|x| (*x).to_owned()).collect(),
            form: g,
        });
        let h = s
            .entries
            .iter_mut()
            .find(|e| e.name == "hatDelta1")
            .unwrap();
        h.laurent
            .get_mut(&(1, 0))
            .unwrap()
            .insert(el.into(), rational("1/9").unwrap());
        let err = check_insertable(&s, 3, &full_insert(&recs(&s))).unwrap_err();
        assert!(
            err.to_string().contains("entry 'hatDelta1', key (1, 0)")
                && err.to_string().contains(msg),
            "{err}"
        );
    }
}

/// A one-leg class recorded, a value left on a
/// one-leg element, a class both recorded and listed: refused by name.
#[test]
fn one_leg_classes_are_refused_as_records_and_values() {
    let base = complete_gf3();
    let mut s = base.clone();
    s.remainder_classes
        .get_mut("hatDelta1")
        .unwrap()
        .push(vec!["gh".into()]);
    assert!(
        check_insertable(&s, 3, &full_insert(&recs(&s)))
            .unwrap_err()
            .to_string()
            .contains("one-leg class ('gh',) is recorded")
    );
    let mut s = base.clone();
    s.basis.insert(
        "gh_one".into(),
        Element {
            class: vec!["gh".into()],
            form: Form::Hatted,
        },
    );
    s.entries
        .iter_mut()
        .find(|e| e.name == "hatDelta1")
        .unwrap()
        .laurent
        .get_mut(&(0, 0))
        .unwrap()
        .insert("gh_one".into(), rational("1/3").unwrap());
    let err = check_insertable(&s, 3, &full_insert(&recs(&s))).unwrap_err();
    assert!(err.to_string().contains("one-leg class"), "{err}");
    s.split_one_leg("hatDelta1").unwrap();
    check_insertable(&s, 3, &full_insert(&recs(&s))).unwrap();
    let mut s = base.clone();
    let c = s.remainder_classes["hatDelta1"][0].clone();
    s.not_insertable_one_leg
        .entry("hatDelta1".into())
        .or_default()
        .insert(c, BTreeMap::new());
    assert!(
        check_insertable(&s, 3, &full_insert(&recs(&s)))
            .unwrap_err()
            .to_string()
            .contains("both recorded and listed")
    );
}

/// A writer one key short of its window everywhere
/// (zero keys dropped) is refused by C4 on a store written by this port; the
/// header window is what was written.
#[test]
fn a_writer_short_of_its_window_is_refused() {
    let base = complete_gf3();
    check_insertable(&base, 3, &full_insert(&recs(&base))).unwrap();
    let w = base.windows();
    assert!(
        w.iter().any(|(n, k)| n == "hatDelta1" && k.r_max == 2),
        "{w:?}"
    );
    for name in ["hatDelta1", "Lambda1", "E2"] {
        let mut s = base.clone();
        let e = s.entries.iter_mut().find(|e| e.name == name).unwrap();
        let last = *e.laurent.keys().last().unwrap();
        e.laurent.remove(&last);
        let err = check_insertable(&s, 3, &full_insert(&recs(&s))).unwrap_err();
        assert!(
            err.to_string().contains(&format!("entry '{name}'"))
                && err.to_string().contains("not written"),
            "{err}"
        );
    }
    let mut s = base.clone();
    s.insertion_form = None;
    assert!(
        check_insertable(&s, 3, &full_insert(&recs(&s)))
            .unwrap_err()
            .to_string()
            .contains("insertion form")
    );
    let mut s = base.clone();
    s.insertion_form = Some("V".into());
    assert!(check_insertable(&s, 3, &full_insert(&recs(&s))).is_err());
}

/// C10 (a) can fail: the record of computed classes comes from the class data.
#[test]
fn c10a_fails_when_the_data_miss_a_class() {
    let c = base_case("coverage GF@3");
    run_case(&c).unwrap();
    let mut store = PlainStore::from_json(&c["store"]).unwrap();
    let f = forest(&c["args"]["forest_classes"]);
    let data: Vec<ClassKeys> = f[&1][&1]
        .iter()
        .skip(1)
        .map(|cl| ClassKeys {
            class: cl.clone(),
            ghost_number: 1,
            order: 1,
            keys: Default::default(),
            tree: Default::default(),
            tree_upto: Some(2),
        })
        .collect();
    store
        .remainder_classes
        .insert("hatDelta1".into(), computed_classes(&data, 1));
    // refused: its values on the missing class are on no recorded class, and C10 (a) names it too
    let err = coverage(&c, &store, &f, None).unwrap_err();
    let cls = f[&1][&1][0]
        .iter()
        .map(|x| format!("'{x}'"))
        .collect::<Vec<_>>()
        .join(", ");
    assert!(
        matches!(err, BstarError::Coverage(_)) && err.to_string().contains(&format!("({cls})")),
        "{err}"
    );
    // the same with the values removed: C10 (a) itself refuses, naming order and class
    let mut gone = f[&1][&1][0].clone();
    gone.sort();
    let names: Vec<String> = store
        .basis
        .iter()
        .filter(|(_, b)| b.class == gone)
        .map(|(n, _)| n.clone())
        .collect();
    for e in &mut store.entries {
        for v in e.laurent.values_mut() {
            v.retain(|n, _| !names.contains(n));
        }
    }
    let err = coverage(&c, &store, &f, None).unwrap_err();
    assert!(
        err.to_string().contains("order 1: the class") && err.to_string().contains("(C10 (a))"),
        "{err}"
    );
}

/// One-leg classes: a one-leg class of `F^1_L` needs no record but must be listed as not
/// insertable.
#[test]
fn one_leg_classes_are_listed_not_recorded() {
    let c = base_case("coverage GF@3");
    let mut store = PlainStore::from_json(&c["store"]).unwrap();
    let mut f = forest(&c["args"]["forest_classes"]);
    f.get_mut(&1)
        .unwrap()
        .get_mut(&1)
        .unwrap()
        .push(vec!["gh".into()]);
    let err = coverage(&c, &store, &f, None).unwrap_err();
    assert!(err.to_string().contains("one-leg class ('gh',)"), "{err}");
    store
        .not_insertable_one_leg
        .entry("hatDelta1".into())
        .or_default()
        .insert(vec!["gh".into()], BTreeMap::new());
    coverage(&c, &store, &f, None).unwrap();
}

/// C10 (b): a tree coefficient beyond the stored window is refused; at
/// `n = 0` only the hatted coordinates are compared (a barred tree part is
/// `X + b DeltaS`, not a remainder).
#[test]
fn tree_parts_window_and_hatted_projection() {
    let c = base_case("coverage GF@3");
    let store = PlainStore::from_json(&c["store"]).unwrap();
    let f = forest(&c["args"]["forest_classes"]);
    let t = trees(&c["args"]["trees"]);
    coverage(&c, &store, &f, Some(&t)).unwrap();
    let mut deep = t.clone();
    deep.get_mut(&2).unwrap().insert(
        2,
        [("gh_phi_b".to_owned(), rational("1/7").unwrap())]
            .into_iter()
            .collect(),
    );
    let err = coverage(&c, &store, &f, Some(&deep)).unwrap_err();
    assert!(
        err.to_string()
            .contains("order 2, tree coefficient at eps^2: outside"),
        "{err}"
    );
    let mut barred0 = t.clone();
    let slot = barred0.get_mut(&1).unwrap().entry(0).or_default();
    *slot = feynkit_renorm::remainders::add(
        slot,
        &[("gh_phi_b".to_owned(), rational("5/7").unwrap())]
            .into_iter()
            .collect(),
    );
    coverage(&c, &store, &f, Some(&barred0)).unwrap();
}

/// The support is a function of the order.
#[test]
fn the_support_of_each_order_is_checked_on_its_own() {
    let c = base_case("coverage GF@3");
    let store = PlainStore::from_json(&c["store"]).unwrap();
    let mut f = forest(&c["args"]["forest_classes"]);
    coverage(&c, &store, &f, None).unwrap();
    f.get_mut(&2).unwrap().get_mut(&1).unwrap().push(vec![
        "gh".to_owned(),
        "phi".to_owned(),
        "phi".to_owned(),
    ]);
    let err = coverage(&c, &store, &f, None).unwrap_err();
    assert!(
        err.to_string()
            .contains("order 2: the class ('gh', 'phi', 'phi') of F^1 (forest)_2"),
        "{err}"
    );
}

// ------------------------------------------------------------------------------------------ C10 (a')

/// With the model's fingerprint, a bare boolean or another model's record is
/// refused; a fingerprint skipped needs a reason and is reported; two records
/// of one order are refused; a record on a class of unknown field is refused.
#[test]
fn structural_zero_needs_the_admission_record_of_the_model_in_use() {
    let c = base_case("no E2, structural zero: valid");
    let store = PlainStore::from_json(&c["store"]).unwrap();
    let z = structural(c["args"].get("structural"));
    let model = json("golden/sm_one_family_bmhv.json.gz");
    let fp = model_fingerprint(&model);
    let w = TagWitness {
        graphs: 2,
        children: 1,
        violations: vec![],
        orders: vec![1, 2],
    };
    let opts = |z: &[StructuralZero], fp: Input<&str>| -> Result<CheckReport, BstarError> {
        let zi = ZeroInputs {
            structural: z,
            later_witness: Input::Given(&w),
            model_fingerprint: fp,
        };
        check_insertable(
            &store,
            3,
            &InsertOptions {
                zeros: zi,
                ..oracle_insert(&[], None)
            },
        )
    };
    let err = opts(&z, Input::Given(&fp)).unwrap_err();
    assert!(err.to_string().contains("bare boolean"), "{err}");
    let r = opts(&z, Input::Skipped("legacy fixture".into())).unwrap();
    assert!(r.skipped.iter().any(|s| s.contains("fingerprint")), "{r:?}");
    let record = admission_check(&model, &AdmissionOptions::default()).unwrap();
    assert!(record.passed());
    let mut good = z[0].clone();
    good.admission = Some(record);
    opts(std::slice::from_ref(&good), Input::Given(&fp)).unwrap();
    let other = model_fingerprint(&json("written/sm_bmhv.json.gz"));
    assert!(
        opts(std::slice::from_ref(&good), Input::Given(&other))
            .unwrap_err()
            .to_string()
            .contains("another model")
    );
    let mut failed = good.clone();
    failed.admission = Some(AdmissionRecord::legacy(false));
    assert!(opts(&[failed], Input::Skipped("legacy".into())).is_err());
    let err = opts(&[good.clone(), good.clone()], Input::Given(&fp)).unwrap_err();
    assert!(
        err.to_string().contains("two zero-by-structure records"),
        "{err}"
    );
    let mut unknown = good;
    unknown.classes = vec![vec!["phi".into(), "zz".into()]];
    assert!(
        opts(&[unknown], Input::Given(&fp))
            .unwrap_err()
            .to_string()
            .contains("unknown ghost number")
    );
}

/// A child without `ordinary`, a graph
/// without `keys`, a witness with a misspelt field are refused, never read as
/// clean; a witness without ordinary children is vacuous.
#[test]
fn c12_records_are_read_fail_closed() {
    let good = j!({"graph": "g", "ghost_number": 0, "order": 1, "keys": [[0, 1]],
        "children": [{"child": "c", "ordinary": true, "keys": [[1, 1]], "hatted": false}]});
    let rec = GraphTagRecord::from_json(&good).unwrap();
    assert!(
        check_tag_witness(std::slice::from_ref(&rec), true).is_err(),
        "a tagged ordinary child"
    );
    let mut no_ord = good.clone();
    no_ord["children"][0]
        .as_object_mut()
        .unwrap()
        .remove("ordinary");
    assert!(
        GraphTagRecord::from_json(&no_ord)
            .unwrap_err()
            .to_string()
            .contains("missing")
    );
    let mut no_keys = good.clone();
    no_keys.as_object_mut().unwrap().remove("keys");
    assert!(GraphTagRecord::from_json(&no_keys).is_err());
    let mut extra = good.clone();
    extra["hated"] = j!(true);
    assert!(
        GraphTagRecord::from_json(&extra)
            .unwrap_err()
            .to_string()
            .contains("unknown")
    );
    let w = j!({"graphs": 3, "children": 2, "violatons": ["x"], "orders": [1]});
    assert!(TagWitness::from_json(&w).is_err());
    let rec = GraphTagRecord::from_json(
        &j!({"graph": "g", "ghost_number": 0, "order": 1, "keys": [[0, 1]], "children": []}),
    )
    .unwrap();
    let w = check_tag_witness(&[rec], true).unwrap();
    assert!(w.clean() && w.vacuous() && w.graphs == 1);
}

// ------------------------------------------------------------------------------------------ C4, C11

/// C4: every class of a B* vertex entry carries an insertable record (the one
/// check of the store): a class without a record, fitted and not verified,
/// verified in a fit dimension, with fewer than two fit dimensions, without its
/// rule-1 record or with one that does not match is refused, naming the entry
/// and the class.
#[test]
fn every_class_carries_an_insertable_record() {
    let store = complete_gf3();
    check_insertable(&store, 3, &full_insert(&recs(&store))).unwrap();
    let (e0, c0) = store
        .remainder_classes
        .iter()
        .find_map(|(e, cs)| cs.first().map(|c| (e.clone(), c.clone())))
        .unwrap();
    let mut c0s = c0.clone();
    c0s.sort();
    let on_first = |r: ClassRecord| {
        let mut all = recs(&store);
        all.get_mut(&e0).unwrap().insert(c0s.clone(), r);
        all
    };
    let mut no_rule1 = verified(&[6, 8], 10);
    no_rule1.rule1 = None;
    let mut undecided = verified(&[6, 8], 10);
    undecided.rule1.as_mut().unwrap()["decided"] = j!(false);
    let mut other_fit = verified(&[6, 8], 10);
    other_fit.rule1.as_mut().unwrap()["fit"] = j!([6, 10]);
    let mut unverified = verified(&[6, 8], 10);
    unverified.status = ClassStatus::Unverified;
    let exact_bad = ClassRecord {
        fit_dimensions: vec![],
        verification_dimension: None,
        status: ClassStatus::Exact,
        rule1: Some(j!({"status": "verified", "decided": true})),
    };
    for (what, r) in [
        ("verified in a fit dimension", verified(&[6, 8, 10], 8)),
        ("fewer than two fit dimensions", verified(&[6], 8)),
        ("no rule-1 record", no_rule1),
        ("do not decide every term", undecided),
        ("fit dimensions", other_fit),
        ("fitted, not verified", unverified),
        ("rule 1: status Some(\"verified\")", exact_bad),
    ] {
        let err = check_insertable(&store, 3, &full_insert(&on_first(r))).unwrap_err();
        assert!(
            err.to_string().contains(what) && err.to_string().contains(&e0),
            "{what}: {err}"
        );
    }
    let mut missing = recs(&store);
    missing.get_mut(&e0).unwrap().remove(&c0s);
    let err = check_insertable(&store, 3, &full_insert(&missing)).unwrap_err();
    assert!(err.to_string().contains("not recorded"), "{err}");
    let exact = ClassRecord {
        fit_dimensions: vec![],
        verification_dimension: None,
        status: ClassStatus::Exact,
        rule1: Some(j!({"status": "exact (tree side, no loop fit)", "decided": true})),
    };
    check_insertable(&store, 3, &full_insert(&on_first(exact.clone()))).unwrap();
    // an exact class needs the decision too (every class carries rule 1)
    let undecided_exact = ClassRecord {
        rule1: Some(j!({"status": "exact (tree side, no loop fit)"})),
        ..exact
    };
    let err = check_insertable(&store, 3, &full_insert(&on_first(undecided_exact))).unwrap_err();
    assert!(err.to_string().contains("no decision recorded"), "{err}");
    // the same record refused by the store's own check of insertability (one check)
    assert_eq!(
        feynkit_renorm::store::class_record_problem(None).as_deref(),
        Some("not recorded")
    );
}

/// C4 on the inserted form: a full element in `hatDelta<L>[(0, 0)]`.
#[test]
fn hat00_on_a_full_element_is_refused() {
    let mut store = complete_gf3();
    store.basis.insert(
        "gh_phi_full".into(),
        Element {
            class: vec!["gh".into(), "phi".into()],
            form: Form::Full,
        },
    );
    store
        .entries
        .iter_mut()
        .find(|e| e.name == "hatDelta2")
        .unwrap()
        .laurent
        .entry((0, 0))
        .or_default()
        .insert("gh_phi_full".into(), rational("1/5").unwrap());
    let err = check_insertable(&store, 3, &full_insert(&recs(&store))).unwrap_err();
    assert!(
        err.to_string().contains("entry 'hatDelta2', key (0, 0)"),
        "{err}"
    );
}

/// An auxiliary key with `k = L + 1` is refused.
#[test]
fn an_auxiliary_key_beyond_the_loop_order_is_refused() {
    let mut store = complete_gf3();
    store
        .entries
        .iter_mut()
        .find(|e| e.name == "Lambda1")
        .unwrap()
        .laurent
        .insert((0, -2), Coords::new());
    let err = check_insertable(&store, 3, &full_insert(&recs(&store))).unwrap_err();
    assert!(
        err.to_string()
            .contains("entry 'Lambda1': auxiliary keys [(0, -2)]"),
        "{err}"
    );
}

/// C11: a new store of a lower target, and a key of the old window whose new
/// value is not zero while the old store wrote none, are refused.
#[test]
fn prefix_refusals() {
    let old = complete_gf3();
    let c = base_case("prefix GF@3 -> GF@4");
    let new = PlainStore::from_json(&c["args"]["new"]).unwrap();
    check_prefix(&PlainStore::from_json(&c["store"]).unwrap(), &new).unwrap();
    assert!(
        check_prefix(&new, &old)
            .unwrap_err()
            .to_string()
            .contains("target 3 < 4")
    );
    // the old store holds no (T - L, 0) key of hatDelta2; the new one a non-zero value there
    let mut o = PlainStore::from_json(&c["store"]).unwrap();
    o.entries
        .iter_mut()
        .find(|e| e.name == "hatDelta2")
        .unwrap()
        .laurent
        .remove(&(1, 0));
    let mut n = new.clone();
    n.entries
        .iter_mut()
        .find(|e| e.name == "hatDelta2")
        .unwrap()
        .laurent
        .insert(
            (1, 0),
            [("gh_phi_e".to_owned(), rational("1/11").unwrap())]
                .into_iter()
                .collect(),
        );
    let err = check_prefix(&o, &n).unwrap_err();
    assert!(
        err.to_string().contains("entry 'hatDelta2', key (1, 0)"),
        "{err}"
    );
}

// ------------------------------------------------------------------------------------------ admission

const MODELS: [&str; 3] = [
    "golden/sm_one_family_bmhv.json.gz",
    "written/sm_bmhv.json.gz",
    "written/sm_bmhv_mass_basis.json.gz",
];

/// Positive control: the committed files pass O1-O3, with the legs and the
/// chirality table of the scan template.
#[test]
fn committed_models_pass_the_admission_check() {
    let reference = json("bstar/admission_reference.json");
    for m in MODELS {
        let model = json(m);
        let rec = admission_check(&model, &AdmissionOptions::default()).unwrap();
        assert!(rec.passed(), "{m}: {:?}", rec.failures());
        let r = &reference["models"][m];
        let o1 = rec.rows.iter().find(|r| r.condition == "O1").unwrap();
        assert_eq!(o1.legs as u64, r["legs"].as_u64().unwrap(), "{m}: legs");
        let want: BTreeMap<String, String> = r["chirality"]
            .as_object()
            .unwrap()
            .iter()
            .map(|(f, c)| {
                (
                    f.clone(),
                    c.as_object()
                        .unwrap()
                        .keys()
                        .cloned()
                        .collect::<Vec<_>>()
                        .join(","),
                )
            })
            .collect();
        assert_eq!(rec.chirality, want, "{m}: chirality table");
        assert_eq!(
            rec.fingerprint.as_deref(),
            Some(model_fingerprint(&model).as_str())
        );
    }
}

fn with_rule(
    model: &Value,
    name: &str,
    parts: &[&str],
    role: &str,
    structure: &str,
    coupling: Option<&str>,
) -> Value {
    let mut m = model.clone();
    let lname = format!("Lneg{}", m["lorentz_structures"].as_array().unwrap().len());
    m["lorentz_structures"]
        .as_array_mut()
        .unwrap()
        .push(j!({"name": lname, "spins": [], "structure": structure}));
    let coupling = coupling
        .map(Value::from)
        .unwrap_or_else(|| m["couplings"][0]["name"].clone());
    m["vertex_rules"].as_array_mut().unwrap().push(j!({
        "name": name, "particles": parts, "color_structures": ["1"], "lorentz_structures": [lname],
        "couplings": [[coupling]], "loop_order": 1, "role": role, "operator": "DeltaS1", "grassmann_order": []
    }));
    m
}

fn edit_structure_of(model: &Value, rule: &str, f: impl Fn(&str) -> String) -> Value {
    let mut m = model.clone();
    let lname = m["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["name"] == rule)
        .unwrap()["lorentz_structures"][0]
        .as_str()
        .unwrap()
        .to_owned();
    let old = m["lorentz_structures"]
        .as_array()
        .unwrap()
        .iter()
        .find(|l| l["name"] == lname.as_str())
        .unwrap()["structure"]
        .as_str()
        .unwrap()
        .to_owned();
    let fresh = format!("{lname}_neg");
    m["lorentz_structures"]
        .as_array_mut()
        .unwrap()
        .push(j!({"name": fresh, "spins": [], "structure": f(&old)}));
    for v in m["vertex_rules"].as_array_mut().unwrap() {
        if v["name"] == rule {
            v["lorentz_structures"][0] = Value::from(fresh.clone());
        }
    }
    m
}

fn with_propagator(model: &Value, particle: &str, num: Option<&str>, den: Option<&str>) -> Value {
    let mut m = model.clone();
    for p in m["propagators"].as_array_mut().unwrap() {
        if p["particle"] == particle {
            if let Some(n) = num {
                p["numerator"] = Value::from(n);
            }
            if let Some(d) = den {
                p["denominator"] = Value::from(d);
            }
        }
    }
    m
}

/// Asserts that every row of `rows` fails (and the record fails).
fn fails(case: &str, model: &Value, rows: &[&str]) {
    let rec = admission_check(model, &AdmissionOptions::default()).unwrap();
    assert!(!rec.passed(), "{case}: passes");
    for row in rows {
        let r = rec.rows.iter().find(|r| r.condition == *row).unwrap();
        assert!(
            !r.passed(),
            "{case}: row {row} does not fire: {:?}",
            rec.failures()
        );
    }
}

/// Planted violations (A1-A12, every one with the row it must fail) and the negative controls
#[test]
fn planted_violations_fail_the_admission_check() {
    let m = json(MODELS[0]);
    let gp = "ProjP(dummy(1),idx(1,1))*Gamma(Bar(idx(1,3)),idx(1,2),dummy(1))";
    let cases: Vec<(&str, Value, &[&str])> = vec![
        (
            "A1 both chiralities on U",
            with_rule(
                &m,
                "n_A1",
                &["U", "U~", "B"],
                "tree",
                "ProjM(dummy(1),idx(1,1))*Gamma(Bar(idx(1,3)),idx(1,2),dummy(1))",
                None,
            ),
            &["O1"],
        ),
        (
            "A2 hatted gamma",
            with_rule(
                &m,
                "n_A2",
                &["U", "U~", "B"],
                "tree",
                "ProjP(dummy(1),idx(1,1))*Gamma(Hat(idx(1,3)),idx(1,2),dummy(1))",
                None,
            ),
            &["O2"],
        ),
        (
            "A2b hatted metric",
            with_rule(
                &m,
                "n_A2b",
                &["B", "B", "H1", "H1~"],
                "tree",
                "Metric(Hat(idx(1,1)),Hat(idx(1,2)))",
                None,
            ),
            &["O2"],
        ),
        (
            "A3a eta in a structure",
            with_rule(
                &m,
                "n_A3a",
                &["U", "U~", "B"],
                "tree",
                &format!("eta*{gp}"),
                None,
            ),
            &["O2"],
        ),
        (
            "A5a source leg with the wrong projector",
            edit_structure_of(&m, "S0_gh_G_U_src_Ubarbar", |s| s.replace("ProjP", "ProjM")),
            &["O1"],
        ),
        (
            "A5b source leg without projector",
            edit_structure_of(&m, "S0_gh_G_U_src_Ubarbar", |_| {
                "Identity(idx(1,3),idx(1,2))".into()
            }),
            &["O1"],
        ),
        (
            "A5c source leg with an unbarred gamma",
            edit_structure_of(&m, "S0_gh_G_U_src_Ubarbar", |s| {
                format!("{s}*Gamma(idx(-9,1),idx(-9,2),idx(-9,3))")
            }),
            &["O2"],
        ),
        (
            "A6a Dirac mass term in DeltaS",
            with_rule(
                &m,
                "n_A6a",
                &["U", "U~"],
                "ct_finite",
                "ProjP(idx(1,2),idx(1,1))",
                None,
            ),
            &["O1"],
        ),
        (
            "A6b eta in DeltaS",
            with_rule(
                &m,
                "n_A6b",
                &["U", "U~", "B"],
                "ct_finite",
                &format!("eta*{gp}"),
                None,
            ),
            &["O2"],
        ),
        (
            "A6c hatted gamma in DeltaS",
            with_rule(
                &m,
                "n_A6c",
                &["U", "U~", "B"],
                "ct_finite",
                "ProjP(dummy(1),idx(1,1))*Gamma(Hat(idx(1,3)),idx(1,2),dummy(1))",
                None,
            ),
            &["O2"],
        ),
        (
            "A8a two-point fermion tree rule",
            with_rule(
                &m,
                "n_A8a",
                &["U", "U~"],
                "tree",
                "ProjP(dummy(1),idx(1,1))*Gamma(Bar(idx(-1,1)),idx(1,2),dummy(1))*P(Bar(idx(-1,1)))",
                None,
            ),
            &["O3"],
        ),
        (
            "A8b vector-like barred current",
            with_rule(
                &m,
                "n_A8b",
                &["U", "U~", "B"],
                "tree",
                "Gamma(Bar(idx(1,3)),idx(1,2),idx(1,1))",
                None,
            ),
            &["O1"],
        ),
        (
            "A8c pseudoscalar Yukawa",
            with_rule(
                &m,
                "n_A8c",
                &["U", "U~", "H1"],
                "tree",
                "Gamma5(idx(1,2),idx(1,1))",
                None,
            ),
            &["O1"],
        ),
        (
            "A8d (1+g5)/2 written out",
            with_rule(
                &m,
                "n_A8d",
                &["U", "U~", "H1"],
                "tree",
                "(1/2)*Identity(idx(1,2),idx(1,1)) + (1/2)*Gamma5(idx(1,2),idx(1,1))",
                None,
            ),
            &["O1"],
        ),
        (
            "A8e Q1 coupled right",
            with_rule(
                &m,
                "n_A8e",
                &["Q1", "U~", "H1"],
                "tree",
                "ProjP(idx(1,2),idx(1,1))",
                None,
            ),
            &["O1"],
        ),
        (
            "vector-like full gamma",
            with_rule(
                &m,
                "n_vl",
                &["U~", "U", "B"],
                "tree",
                "Gamma(idx(1,3),idx(1,1),idx(1,2))",
                None,
            ),
            &["O1", "O2"],
        ),
        (
            "Dirac mass as a two-point vertex",
            with_rule(
                &m,
                "n_dm",
                &["U~", "U"],
                "tree",
                "Identity(idx(1,1),idx(1,2))",
                None,
            ),
            &["O1", "O3"],
        ),
        (
            "non-chiral Yukawa",
            with_rule(
                &m,
                "n_ny",
                &["U~", "U", "H1"],
                "tree",
                "ProjP(idx(1,1),idx(1,2)) + ProjM(idx(1,1),idx(1,2))",
                None,
            ),
            &["O1"],
        ),
        (
            "barred sterile term in DeltaS1",
            with_rule(
                &m,
                "n_st",
                &["U~", "U", "B"],
                "ct_finite",
                "Gamma(Bar(idx(1,3)),idx(1,1),idx(-1,1))*ProjM(idx(-1,1),idx(1,2))",
                None,
            ),
            &["O1"],
        ),
        (
            "A12 vector-like ghost-0 rule under the role breaking",
            with_rule(
                &m,
                "n_A12",
                &["U", "U~", "B"],
                "breaking",
                "Gamma(Bar(idx(1,3)),idx(1,2),idx(1,1))",
                None,
            ),
            &["O1"],
        ),
        (
            "A7a fermion rule without structure",
            {
                let mut x = with_rule(&m, "n_A7a", &["U", "U~", "B"], "tree", gp, None);
                x["vertex_rules"]
                    .as_array_mut()
                    .unwrap()
                    .last_mut()
                    .unwrap()["lorentz_structures"] = j!([]);
                x
            },
            &["O1"],
        ),
        (
            "A7b missing structure",
            {
                let mut x = with_rule(&m, "n_A7b", &["U", "U~", "B"], "tree", gp, None);
                x["vertex_rules"]
                    .as_array_mut()
                    .unwrap()
                    .last_mut()
                    .unwrap()["lorentz_structures"] = j!(["NoSuchStructure"]);
                x
            },
            &["O1"],
        ),
        (
            "a fermion leg on no chain",
            with_rule(
                &m,
                "n_nochain",
                &["U", "U~", "B"],
                "tree",
                "ProjP(dummy(1),idx(1,1))*Gamma(Bar(idx(1,3)),dummy(2),dummy(1))",
                None,
            ),
            &["O1"],
        ),
        (
            "A7c missing coupling",
            with_rule(
                &m,
                "n_A7c",
                &["U", "U~", "B"],
                "tree",
                gp,
                Some("GC_NO_SUCH"),
            ),
            &["O2"],
        ),
        // couplings: dh in the expression, eta in a Laurent term, a Laurent power, eta through a parameter
        (
            "A3b dh in a coupling",
            {
                let mut x = m.clone();
                x["couplings"].as_array_mut().unwrap().push(j!({"name": "GC_n_dh", "expression": "dh*g", "orders": [["GW", 1]], "value": null}));
                with_rule(&x, "n_A3b", &["U", "U~", "B"], "tree", gp, Some("GC_n_dh"))
            },
            &["O2"],
        ),
        (
            "A3c eta in a Laurent term",
            {
                let mut x = m.clone();
                x["couplings"].as_array_mut().unwrap().push(j!({"name": "GC_n_eta", "expression": "g", "orders": [["GW", 1]], "value": null, "laurent": {"variable": "eps", "terms": {"0": "eta*g"}}}));
                with_rule(&x, "n_A3c", &["U", "U~", "B"], "tree", gp, Some("GC_n_eta"))
            },
            &["O2"],
        ),
        (
            "a Laurent power other than 0",
            {
                let mut x = m.clone();
                x["couplings"].as_array_mut().unwrap().push(j!({"name": "GC_n_pow", "expression": "g", "orders": [["GW", 1]], "value": null, "laurent": {"variable": "eps", "terms": {"0": "g", "-1": "g"}}}));
                with_rule(&x, "n_pow", &["U", "U~", "B"], "tree", gp, Some("GC_n_pow"))
            },
            &["O2"],
        ),
        (
            "A3d eta through an internal parameter",
            {
                let mut x = m.clone();
                x["parameters"].as_array_mut().unwrap().push(j!({"name": "getan", "lhablock": null, "lhacode": null, "nature": "internal", "parameter_type": "real", "value": null, "expression": "eta*g"}));
                x["couplings"].as_array_mut().unwrap().push(j!({"name": "GC_n_par", "expression": "getan", "orders": [["GW", 1]], "value": null}));
                with_rule(&x, "n_A3d", &["U", "U~", "B"], "tree", gp, Some("GC_n_par"))
            },
            &["O2"],
        ),
        (
            "A9 tag renamed in the regularization block",
            {
                let mut x = m.clone();
                x["regularization"]["evanescent_tag"] = Value::from("tg");
                with_rule(
                    &x,
                    "n_A9",
                    &["U", "U~", "B"],
                    "tree",
                    &format!("tg*{gp}"),
                    None,
                )
            },
            &["O2"],
        ),
        // propagators
        (
            "A4a P^2 - MU^2",
            with_propagator(&m, "U", None, Some("((P(idx(1,1)))^2 - MU^2)")),
            &["O3"],
        ),
        (
            "A4b P^2 - yu^2 vev^2",
            with_propagator(&m, "U", None, Some("((P(idx(1,1)))^2 - yu^2*vev^2)")),
            &["O3"],
        ),
        (
            "A4c slash written as Gamma*P plus a mass",
            with_propagator(
                &m,
                "U",
                Some(
                    "(1)*1𝑖*(Gamma(idx(1,3),idx(1,2),idx(1,1))*P(idx(1,3)) + MU*Metric(idx(1,2),idx(1,1)))",
                ),
                None,
            ),
            &["O3"],
        ),
        (
            "A4d barred bosonic metric",
            with_propagator(
                &m,
                "B",
                Some("(-1)*1𝑖*Metric(Bar(idx(1,2)),Bar(idx(1,1)))"),
                None,
            ),
            &["O3"],
        ),
        (
            "A4e P^2 - (mU)^2",
            with_propagator(&m, "U", None, Some("((P(idx(1,1)))^2 - (mU)^2)")),
            &["O3"],
        ),
    ];
    for (name, model, rows) in &cases {
        fails(name, model, rows);
    }
    // An empty model is no result
    let mut e = m.clone();
    e["vertex_rules"] = j!([]);
    e["propagators"] = j!([]);
    assert!(matches!(
        admission_check(&e, &AdmissionOptions::default()),
        Err(BstarError::Admission(_))
    ));
    let mut r = m.clone();
    r.as_object_mut().unwrap().remove("regularization");
    assert!(admission_check(&r, &AdmissionOptions::default()).is_err());
}

/// A particle or parameter whose kind is not read from its structure is
/// refused, never left out of the scan: a fermion with its spin missing, given
/// as a text or a float, or with another spelling of its field kind (each with
/// a massive propagator, which O3 must never see as a boson's); a parameter of
/// an unknown nature through which a tag reaches a coupling.
#[test]
fn a_particle_or_parameter_of_unknown_kind_is_refused() {
    let m = json(MODELS[0]);
    type Edit = Box<dyn Fn(&mut Value)>;
    let cases: Vec<(&str, Edit)> = vec![
        ("spin given as a text", Box::new(|p| p["spin"] = j!("2"))),
        (
            "spin missing",
            Box::new(|p| {
                p.as_object_mut().unwrap().remove("spin");
            }),
        ),
        ("spin a float", Box::new(|p| p["spin"] = j!(2.0))),
        ("spin 5", Box::new(|p| p["spin"] = j!(5))),
        (
            "field kind spelt Field",
            Box::new(|p| p["field_kind"] = j!("Field")),
        ),
        (
            "field kind missing",
            Box::new(|p| {
                p.as_object_mut().unwrap().remove("field_kind");
            }),
        ),
    ];
    for (what, edit) in &cases {
        let mut mp = with_propagator(&m, "U", None, Some("((P(idx(1,1)))^2 - (mU)^2)"));
        for p in mp["particles"].as_array_mut().unwrap() {
            if p["name"] == "U" {
                edit(p);
            }
        }
        let err = admission_check(&mp, &AdmissionOptions::default()).unwrap_err();
        assert!(
            matches!(err, BstarError::Admission(_)) && err.to_string().contains("particle U:"),
            "{what}: {err}"
        );
    }
    // the same particle twice
    let mut twice = m.clone();
    let u = twice["particles"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == "U")
        .unwrap()
        .clone();
    twice["particles"].as_array_mut().unwrap().push(u);
    let err = admission_check(&twice, &AdmissionOptions::default()).unwrap_err();
    assert!(err.to_string().contains("given twice"), "{err}");
    // a tag through a parameter of nature "Internal": refused by name
    for (nature, expression) in [(j!("Internal"), j!("eta*g")), (Value::Null, j!("eta*g"))] {
        let mut mc = m.clone();
        mc["parameters"]
            .as_array_mut()
            .unwrap()
            .push(j!({"name": "getax", "lhablock": null,
            "lhacode": null, "nature": nature, "parameter_type": "real", "value": null,
            "expression": expression}));
        let err = admission_check(&mc, &AdmissionOptions::default()).unwrap_err();
        assert!(err.to_string().contains("parameter getax: nature"), "{err}");
    }
    // an internal parameter without an expression (and no value) is refused
    let mut mc = m.clone();
    mc["parameters"]
        .as_array_mut()
        .unwrap()
        .push(j!({"name": "getax", "lhablock": null,
        "lhacode": null, "nature": "internal", "parameter_type": "real", "value": null,
        "expression": null}));
    let err = admission_check(&mc, &AdmissionOptions::default()).unwrap_err();
    assert!(
        err.to_string().contains("internal parameter getax"),
        "{err}"
    );
    // control: the same tag in an internal parameter of the right spelling fails O2
    let mut mc = m.clone();
    mc["parameters"]
        .as_array_mut()
        .unwrap()
        .push(j!({"name": "getax", "lhablock": null,
        "lhacode": null, "nature": "internal", "parameter_type": "real", "value": null,
        "expression": "eta*g"}));
    mc["couplings"]
        .as_array_mut()
        .unwrap()
        .push(j!({"name": "GC_x", "expression": "getax", "orders": [["GW", 1]], "value": null}));
    let ruled = with_rule(
        &mc,
        "n_x",
        &["U", "U~", "B"],
        "tree",
        "ProjP(dummy(1),idx(1,1))*Gamma(Bar(idx(1,3)),idx(1,2),dummy(1))",
        Some("GC_x"),
    );
    fails("tag through an internal parameter", &ruled, &["O2"]);
}

/// The recommended rows O4 and E.
#[test]
fn recommended_rows_fire() {
    let model = json(MODELS[0]);
    let ok = AdmissionOptions {
        o4: Some((
            vec![
                "S0".into(),
                "DeltaS1".into(),
                "hatDelta1".into(),
                "E1".into(),
            ],
            "in_place".into(),
        )),
        e_store: None,
    };
    assert!(admission_check(&model, &ok).unwrap().passed());
    let bad = AdmissionOptions {
        o4: Some((vec!["S0".into(), "deltaS1".into()], "vertex".into())),
        e_store: None,
    };
    let rec = admission_check(&model, &bad).unwrap();
    assert!(
        !rec.passed() && rec.failures().len() == 2,
        "{:?}",
        rec.failures()
    );
    let store = PlainStore::from_json(&base_case("GF@3 at 3")["store"]).unwrap();
    let rec = admission_check(
        &model,
        &AdmissionOptions {
            o4: None,
            e_store: Some(store),
        },
    )
    .unwrap();
    assert!(
        !rec.passed() && rec.failures().iter().all(|f| f.starts_with("E: entry 'E")),
        "{:?}",
        rec.failures()
    );
}

/// S33 and the records (mutation survivors of the fixing pass): a missing
/// `hatDelta<L>` is refused as such; a recorded class of the wrong ghost
/// number or with an antighost leg, and a value on an antighost class, are
/// refused by name (C10 (c) is part of the record check).
#[test]
fn presence_and_record_refusals() {
    let base = complete_gf3();
    let mut s = base.clone();
    s.entries
        .retain(|e| e.name != "hatDelta2" && e.name != "Lambda2");
    let err = check_insertable(&s, 3, &full_insert(&recs(&s))).unwrap_err();
    assert!(err.to_string().contains("has no hatDelta2"), "{err}");
    let mut s = base.clone();
    s.entries
        .retain(|e| e.name != "E2" && e.name != "deltaS2_eta");
    let err = check_insertable(&s, 3, &full_insert(&recs(&s))).unwrap_err();
    assert!(
        err.to_string()
            .contains("has no E2 and no zero-by-structure record"),
        "{err}"
    );
    let mut s = base.clone();
    s.remainder_classes
        .get_mut("hatDelta1")
        .unwrap()
        .push(vec!["phi".into(), "phi".into()]);
    let err = check_insertable(&s, 3, &full_insert(&recs(&s))).unwrap_err();
    assert!(
        err.to_string()
            .contains("recorded class ('phi', 'phi') has ghost number Some(0), the entry 1"),
        "{err}"
    );
    let mut s = base.clone();
    s.remainder_classes
        .get_mut("E1")
        .unwrap()
        .push(vec!["agh".into(), "gh".into()]);
    let err = check_insertable(&s, 3, &full_insert(&recs(&s))).unwrap_err();
    assert!(
        err.to_string()
            .contains("antighost or auxiliary leg (C10 (c))"),
        "{err}"
    );
    let mut s = base.clone();
    s.basis.insert(
        "agh_gh_b".into(),
        Element {
            class: vec!["agh".into(), "gh".into()],
            form: Form::Barred,
        },
    );
    s.entries
        .iter_mut()
        .find(|e| e.name == "E1")
        .unwrap()
        .laurent
        .get_mut(&(0, 0))
        .unwrap()
        .insert("agh_gh_b".into(), rational("1/3").unwrap());
    // with its auxiliary key, so that C6 holds and C10 (c) is what refuses
    s.entries
        .iter_mut()
        .find(|e| e.name == "deltaS1_eta")
        .unwrap()
        .laurent
        .get_mut(&(1, -1))
        .unwrap()
        .insert("agh_gh_b".into(), rational("-1/3").unwrap());
    let err = check_insertable(&s, 3, &full_insert(&recs(&s))).unwrap_err();
    assert!(
        err.to_string()
            .contains("entry 'E1': the class ('agh', 'gh') has an antighost"),
        "{err}"
    );
}

// ------------------------------------------------------------------------------------------ admission by value

use feynkit_renorm::dirac_basis::{hatted_by_value, lorentz_terms};

/// The text rule of O2 on one structure (a `Hat(` or a Dirac matrix whose index is not barred).
fn text_flag(s: &str) -> bool {
    if s.contains("Hat(") {
        return true;
    }
    let mut i = 0;
    while let Some(k) = s[i..].find("Gamma(") {
        let at = i + k;
        if !s[at..].starts_with("Gamma(Bar(") {
            return true;
        }
        i = at + 6;
    }
    false
}

/// Every Lorentz structure of the committed models is read and reduced, and
/// the decision by value equals the text rule on every one of them (each file
/// has structures of both kinds: hatted ones in the ghost-number-1 and
/// evanescent rules); every structure of a ghost-number-0 rule other than a
/// singular counterterm is four-dimensional by value.
#[test]
fn every_structure_of_the_committed_models_is_decided_by_value() {
    for m in MODELS {
        let model = json(m);
        let mut hatted = 0;
        let mut four = 0;
        let mut by_name = BTreeMap::new();
        for l in model["lorentz_structures"].as_array().unwrap() {
            let (name, s) = (
                l["name"].as_str().unwrap(),
                l["structure"].as_str().unwrap(),
            );
            assert!(
                !lorentz_terms(s).unwrap().is_empty() || s.is_empty(),
                "{m} {name}: no term"
            );
            let v = hatted_by_value(s).unwrap_or_else(|e| panic!("{m} {name}: {e}"));
            assert_eq!(v, text_flag(s), "{m} {name}: value {v} vs text rule: {s}");
            if v {
                hatted += 1
            } else {
                four += 1
            }
            by_name.insert(name.to_owned(), v);
        }
        assert!(
            hatted > 0 && four > 0,
            "{m}: {hatted} hatted, {four} four-dimensional"
        );
        let gn: BTreeMap<String, i64> = model["particles"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| {
                (
                    p["name"].as_str().unwrap().to_owned(),
                    p["ghost_number"].as_i64().unwrap(),
                )
            })
            .collect();
        let mut rules0 = 0;
        for v in model["vertex_rules"].as_array().unwrap() {
            let g: i64 = v["particles"]
                .as_array()
                .unwrap()
                .iter()
                .map(|p| gn[p.as_str().unwrap()])
                .sum();
            if g != 0 || v["role"] == "ct_singular" {
                continue;
            }
            rules0 += 1;
            for s in v["lorentz_structures"].as_array().unwrap() {
                assert!(
                    !by_name[s.as_str().unwrap()],
                    "{m} {}: {s} hatted by value",
                    v["name"]
                );
            }
        }
        assert!(rules0 > 0, "{m}");
        eprintln!(
            "{m}: {} structures, {hatted} hatted and {four} four-dimensional by value; {rules0} ghost-0 rules",
            hatted + four
        );
    }
}

/// The reader on single structures: values, zeros by space, refusals by name.
#[test]
fn the_lorentz_reader_decides_and_refuses() {
    let four = [
        "ProjM(dummy(1),idx(1,2))*Gamma(Bar(idx(1,1)),idx(1,3),dummy(1))",
        "Gamma(dummy(2),idx(1,3),dummy(1))*Metric(Bar(dummy(2)),idx(1,1))*ProjP(dummy(1),idx(1,2))",
        "Gamma(Bar(dummy(2)),idx(1,3),idx(1,2))*P(dummy(2),1)",
        "P(idx(1,3),1)*Metric(idx(1,1),idx(1,2)) - 2*P(idx(1,3),2)*Metric(idx(1,1),idx(1,2))/3",
        "complex(0,1)*Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),dummy(1),dummy(2))*P(Bar(dummy(1)),1)*P(Bar(dummy(2)),2)",
    ];
    for s in four {
        assert!(!hatted_by_value(s).unwrap(), "{s}");
    }
    let hat = [
        "Gamma(idx(1,1),idx(1,2),idx(1,3))",
        "Gamma(dummy(2),idx(1,3),idx(1,2))*P(dummy(2),1)",
        "Metric(Hat(idx(1,1)),Hat(idx(1,2)))",
        "Gamma(Bar(idx(1,1)),idx(1,2),idx(1,3))*P(Hat(dummy(1)),1)*P(Hat(dummy(1)),2)",
    ];
    for s in hat {
        assert!(hatted_by_value(s).unwrap(), "{s}");
    }
    // a barred-hatted metric is zero; a cancellation is decided by value
    assert!(
        lorentz_terms("Metric(Bar(idx(1,1)),Hat(idx(1,2)))")
            .unwrap()
            .is_empty()
    );
    assert!(
        !hatted_by_value("Gamma(idx(1,1),idx(1,2),idx(1,3)) - Gamma(idx(1,1),idx(1,2),idx(1,3))")
            .unwrap()
    );
    // refused by name, never dropped
    for (s, why) in [
        ("Sigma(idx(1,1),idx(1,2),idx(1,3),idx(1,4))", "\"Sigma\""),
        ("eps*Metric(idx(1,1),idx(1,2))", "\"eps\""),
        ("0.5*Metric(idx(1,1),idx(1,2))", "decimal"),
        (
            "Gamma(Bar(idx(1,1)),dummy(1),dummy(2))*Gamma(Bar(idx(1,2)),dummy(2),dummy(1))",
            "trace",
        ),
        (
            "Gamma(Bar(idx(1,1)),dummy(1),idx(1,2))*Gamma5(dummy(1),idx(1,3))*Identity(dummy(1),idx(1,4))",
            "used twice",
        ),
        ("Metric(idx(1,1))", "arguments"),
        ("Metric(idx(1,1),idx(1,2))/P(idx(1,3),1)", "division"),
    ] {
        let err = hatted_by_value(s).unwrap_err().to_string();
        assert!(err.contains(why), "{s}: {err}");
    }
}

/// Planted violations of O2 by value in a committed model: a structure the
/// reader cannot read (the text rule is blind to its head), a full Dirac
/// matrix, and a structure the text rule flags but whose value is
/// four-dimensional (a disagreement is refused).
#[test]
fn planted_violations_by_value_fail_o2() {
    let base = json("golden/sm_one_family_bmhv.json.gz");
    let plant = |name: &str, s: &str| {
        let mut m = base.clone();
        let l = m["lorentz_structures"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|l| l["name"] == name)
            .unwrap();
        l["structure"] = Value::from(s);
        m
    };
    let o2 = |m: &Value| {
        let rec = admission_check(m, &AdmissionOptions::default()).unwrap();
        let r = rec
            .rows
            .iter()
            .find(|r| r.condition == "O2")
            .unwrap()
            .clone();
        (rec.passed(), r.failures.join("\n"))
    };
    let (ok, f) = o2(&base);
    assert!(ok, "{f}");
    for (s, why) in [
        (
            "ProjM(dummy(1),idx(1,2))*GammaB(Bar(idx(1,1)),idx(1,3),dummy(1))",
            "not decidable by value",
        ),
        (
            "ProjM(dummy(1),idx(1,2))*Gamma(idx(1,1),idx(1,3),dummy(1))",
            "a hatted part by value",
        ),
        (
            "ProjM(dummy(1),idx(1,2))*Gamma(dummy(2),idx(1,3),dummy(1))*Metric(Bar(dummy(2)),idx(1,1))",
            "disagreement",
        ),
    ] {
        let (ok, f) = o2(&plant("L13", s));
        assert!(!ok && f.contains(why), "{s}: {f}");
    }
}

/// Tags where the admission check did not look: `dh` in a bosonic propagator's
/// numerator and `eta` in a denominator, `eta` in a colour structure and a
/// coupling entry nested one level deeper than the format, whose coupling
/// carries `eta` through an internal parameter, each fail by name on the one-
/// and the three-family file; the same shapes without the tag (a clean colour
/// structure, a row with a null entry) pass.
#[test]
fn tags_in_propagators_colour_structures_and_nested_couplings_fail() {
    for (path, quark) in [(MODELS[0], "U"), (MODELS[1], "U_1")] {
        let m = json(path);
        let anti = format!("{quark}~");
        let gp = "ProjP(dummy(1),idx(1,1))*Gamma(Bar(idx(1,3)),idx(1,2),dummy(1))";
        let rule = |m: &Value, name: &str, colour: &str, couplings: Value| {
            let mut m = with_rule(m, name, &[quark, &anti, "G"], "ct_finite", gp, None);
            let v = m["vertex_rules"]
                .as_array_mut()
                .unwrap()
                .last_mut()
                .unwrap();
            v["color_structures"] = j!([colour]);
            v["couplings"] = couplings;
            m
        };
        let mut tagged = m.clone();
        tagged["parameters"].as_array_mut().unwrap().push(j!({
            "name": "n_hp", "nature": "internal", "parameter_type": "real", "value": null, "expression": "1+eta"
        }));
        tagged["couplings"].as_array_mut().unwrap().push(j!({
            "name": "GC_n", "expression": "g_s*n_hp", "orders": [["GG", 1]], "value": null
        }));
        let c0 = m["couplings"][0]["name"].clone();
        let cases: Vec<(&str, Value, &[&str])> = vec![
            (
                "dh in a bosonic propagator's numerator",
                with_propagator(
                    &m,
                    "B",
                    Some("(-1)*1𝑖*Metric(idx(1,2),idx(1,1))*(1+dh)"),
                    None,
                ),
                &["O3"],
            ),
            (
                "eta in a bosonic propagator's denominator",
                with_propagator(
                    &m,
                    "W1",
                    None,
                    Some("((P(idx(1,1)))^2+eta*((P(idx(1,1)))^2))"),
                ),
                &["O3"],
            ),
            (
                "eta in a colour structure",
                rule(&m, "n_col", "T(3,2,1)*eta", j!([[c0]])),
                &["O2"],
            ),
            (
                "a tagged coupling nested one level deeper",
                rule(&tagged, "n_nest", "T(3,2,1)", j!([[["GC_n"]]])),
                &["O2"],
            ),
            (
                "a coupling entry that is a number",
                rule(&m, "n_num", "T(3,2,1)", j!([[1]])),
                &["O2"],
            ),
        ];
        for (name, model, rows) in &cases {
            fails(&format!("{path}: {name}"), model, rows);
        }
        for (name, model) in [
            ("clean", rule(&m, "n_ok", "T(3,2,1)", j!([[c0, null]]))),
            (
                "the tagged coupling unused",
                rule(&tagged, "n_ok2", "T(3,2,1)", j!([[c0]])),
            ),
        ] {
            let rec = admission_check(&model, &AdmissionOptions::default()).unwrap();
            assert!(rec.passed(), "{path}: {name}: {:?}", rec.failures());
        }
    }
}

/// The admission check reads which field is an antiparticle from the
/// particles' structure, never from the spelling: the antiparticle of `U`
/// renamed without the tilde, and the names of `U` and `U~` exchanged
/// (physics unchanged), pass; an antiname that does not name its particle
/// back is refused.
#[test]
fn antiparticles_are_read_from_the_structure_not_the_spelling() {
    let m = json(MODELS[0]);
    let text = serde_json::to_string(&m).unwrap();
    let renamed: Value = serde_json::from_str(&text.replace("\"U~\"", "\"Ubar_x\"")).unwrap();
    let swapped: Value = serde_json::from_str(
        &text
            .replace("\"U~\"", "\"@@\"")
            .replace("\"U\"", "\"U~\"")
            .replace("\"@@\"", "\"U\""),
    )
    .unwrap();
    for (name, model) in [("renamed", &renamed), ("swapped", &swapped)] {
        assert_ne!(model, &m);
        let rec = admission_check(model, &AdmissionOptions::default()).unwrap();
        assert!(rec.passed(), "{name}: {:?}", rec.failures());
    }
    let mut broken = m.clone();
    for p in broken["particles"].as_array_mut().unwrap() {
        if p["name"] == "U~" {
            p["antiname"] = j!("D");
        }
    }
    let err = admission_check(&broken, &AdmissionOptions::default()).unwrap_err();
    assert!(err.to_string().contains("antiparticle relation"), "{err}");
}

/// A hatted object written as a full minus a barred bosonic object: a full and
/// a barred object of one head on the same labels fails by name, in one summand
/// or spread over two (`g(mu,nu) p(rho) - gbar(mu,nu) pbar(rho)`), also with
/// renamed summed labels, on the one- and the three-family file; a propagator
/// with such a pair fails O3. Clean controls (the same shapes all full, all
/// barred, or on other labels) pass.
#[test]
fn a_full_and_a_barred_bosonic_object_on_the_same_labels_fail() {
    for (path, quark) in [(MODELS[0], "U"), (MODELS[1], "U_1")] {
        let m = json(path);
        let anti = format!("{quark}~");
        let rule =
            |name: &str, parts: &[&str], s: &str| with_rule(&m, name, parts, "ct_finite", s, None);
        let gp = "ProjP(dummy(1),idx(1,1))*Gamma(Bar(idx(1,3)),idx(1,2),dummy(1))";
        let cases: Vec<(&str, Value, &[&str])> = vec![
            (
                "p06 g - gbar",
                rule(
                    "n_p06",
                    &["B", "B"],
                    "Metric(idx(1,1),idx(1,2))+(-1)*Metric(Bar(idx(1,1)),Bar(idx(1,2)))",
                ),
                &["O2"],
            ),
            (
                "p07 p - pbar",
                rule(
                    "n_p07",
                    &["B", "B"],
                    "P(idx(1,1),1)*P(idx(1,2),1)+(-1)*P(Bar(idx(1,1)),1)*P(idx(1,2),1)",
                ),
                &["O2"],
            ),
            (
                "spread g p - gbar pbar",
                rule(
                    "n_spread",
                    &["B", "B", "B"],
                    "Metric(idx(1,1),idx(1,2))*P(idx(1,3),1)+(-1)*Metric(Bar(idx(1,1)),Bar(idx(1,2)))*P(Bar(idx(1,3)),1)",
                ),
                &["O2"],
            ),
            (
                "spread with renamed summed labels",
                rule(
                    "n_dummy",
                    &[quark, &anti, "B"],
                    &format!(
                        "{gp}*Metric(dummy(2),idx(1,3))*P(dummy(2),1)+(-1)*{gp}*Metric(Bar(dummy(5)),Bar(idx(1,3)))*P(Bar(dummy(5)),1)"
                    ),
                ),
                &["O2"],
            ),
            (
                "q5 a bar on one slot",
                rule(
                    "n_q5",
                    &["B", "B"],
                    "Metric(idx(1,1),idx(1,2))+(-1)*Metric(Bar(idx(1,1)),idx(1,2))",
                ),
                &["O2"],
            ),
            (
                "q6 four bosons, g g - gbar gbar",
                rule(
                    "n_q6",
                    &["B", "B", "B", "B"],
                    "Metric(idx(1,1),idx(1,2))*Metric(idx(1,3),idx(1,4))+(-1)*Metric(Bar(idx(1,1)),Bar(idx(1,2)))*Metric(Bar(idx(1,3)),Bar(idx(1,4)))",
                ),
                &["O2"],
            ),
            (
                "a propagator with g - gbar",
                with_propagator(
                    &m,
                    "B",
                    Some(
                        "(-1)*1𝑖*Metric(idx(1,2),idx(1,1))+1𝑖*Metric(Bar(idx(1,2)),Bar(idx(1,1)))",
                    ),
                    None,
                ),
                &["O3"],
            ),
        ];
        for (name, model, rows) in &cases {
            fails(&format!("{path}: {name}"), model, rows);
            let rec = admission_check(model, &AdmissionOptions::default()).unwrap();
            assert!(
                rec.failures()
                    .iter()
                    .any(|f| f.contains("a hidden hatted object")),
                "{path}: {name}: not named: {:?}",
                rec.failures()
            );
        }
        for (name, model) in [
            (
                "all full",
                rule(
                    "n_c1",
                    &["B", "B"],
                    "Metric(idx(1,1),idx(1,2))+(-1)*P(idx(1,1),1)*P(idx(1,2),1)",
                ),
            ),
            (
                "all barred",
                rule(
                    "n_c2",
                    &["B", "B"],
                    "Metric(Bar(idx(1,1)),Bar(idx(1,2)))+(-1)*P(Bar(idx(1,1)),1)*P(Bar(idx(1,2)),1)",
                ),
            ),
            (
                "other labels",
                rule(
                    "n_c3",
                    &["B", "B"],
                    "P(idx(1,1),1)*P(idx(1,2),1)+(-1)*P(Bar(idx(1,1)),2)*P(Bar(idx(1,2)),2)",
                ),
            ),
            (
                "different summed labels in one summand",
                rule(
                    "n_c4",
                    &["B", "B"],
                    "P(Bar(dummy(1)),1)*Metric(Bar(dummy(1)),Bar(idx(1,1)))*P(dummy(2),1)*Metric(dummy(2),idx(1,2))",
                ),
            ),
        ] {
            let rec = admission_check(&model, &AdmissionOptions::default()).unwrap();
            assert!(rec.passed(), "{path}: {name}: {:?}", rec.failures());
        }
    }
}

/// A tag that reaches a propagator only through internal parameters (two
/// levels deep, in a mass of the denominator) fails O3 by name; the same
/// chain of parameters without the tag passes.
#[test]
fn a_tag_through_internal_parameters_in_a_propagator_fails() {
    for path in [MODELS[0], MODELS[1]] {
        let m = json(path);
        let with = |m: &Value, name: &str, expr: &str| {
            let mut m = m.clone();
            m["parameters"].as_array_mut().unwrap().push(j!({
                "name": name, "nature": "internal", "parameter_type": "real", "value": null, "expression": expr
            }));
            m
        };
        for (tag, expect_fail) in [("eta*2", true), ("2", false)] {
            let mm = with(&with(&m, "n_a", tag), "n_m", "1+n_a");
            let model = with_propagator(&mm, "W1", None, Some("((P(idx(1,1)))^2-n_m^2)"));
            let rec = admission_check(&model, &AdmissionOptions::default()).unwrap();
            let o3 = rec.rows.iter().find(|r| r.condition == "O3").unwrap();
            let named = o3
                .failures
                .iter()
                .any(|f| f.contains("a dimension symbol or the tag in the propagator"));
            assert_eq!(named, expect_fail, "{path}: {tag}: {:?}", o3.failures);
        }
    }
}

/// Row O2 compares labels after the canonical form of summed labels with metric chains contracted:
/// `g(mu, d) g(d, nu) - gbar(mu, nu)` and `g(d1, d2) p1(d1) p2(d2) - g(d3, d4) pbar1(d4) p2(d3)` (which
/// the renaming by first appearance missed) fail by name. Two Lorentz structures of ONE rule, one full
/// and one barred on the same labels, fail too (couplings `GC` and `-GC`); the same two structures in
/// two different rules pass (never compared across rules), and so does a rule with two full structures.
#[test]
fn hidden_hatted_objects_are_found_in_canonical_labels_and_across_the_structures_of_a_rule() {
    for path in [MODELS[0], MODELS[1]] {
        let m = json(path);
        let rule =
            |name: &str, parts: &[&str], s: &str| with_rule(&m, name, parts, "ct_finite", s, None);
        let named = |case: &str, model: &Value| {
            fails(&format!("{path}: {case}"), model, &["O2"]);
            let rec = admission_check(model, &AdmissionOptions::default()).unwrap();
            assert!(
                rec.failures()
                    .iter()
                    .any(|f| f.contains("a hidden hatted object")),
                "{path}: {case}: not named: {:?}",
                rec.failures()
            );
            rec
        };
        named(
            "a metric chain",
            &rule(
                "n_chain",
                &["B", "B"],
                "Metric(idx(1,1),dummy(1))*Metric(dummy(1),idx(1,2))+(-1)*Metric(Bar(idx(1,1)),Bar(idx(1,2)))",
            ),
        );
        named(
            "T8",
            &rule(
                "n_t8",
                &["B", "B"],
                "Metric(dummy(1),dummy(2))*P(dummy(1),1)*P(dummy(2),2)+(-1)*Metric(dummy(3),dummy(4))*P(Bar(dummy(4)),1)*P(dummy(3),2)",
            ),
        );
        // two structures of one rule with couplings GC and -GC
        let two = |m: &Value, rules: &[(&str, &[&str])], full_and_barred: bool| {
            let mut m = m.clone();
            let c0 = m["couplings"][0].clone();
            let mut neg = c0.clone();
            neg["name"] = j!("GC_neg");
            neg["expression"] = j!(format!("-({})", c0["expression"].as_str().unwrap()));
            m["couplings"].as_array_mut().unwrap().push(neg);
            let second = if full_and_barred {
                "Metric(Bar(idx(1,1)),Bar(idx(1,2)))"
            } else {
                "Metric(idx(1,2),idx(1,1))"
            };
            for (k, s) in ["Metric(idx(1,1),idx(1,2))", second].iter().enumerate() {
                m["lorentz_structures"]
                    .as_array_mut()
                    .unwrap()
                    .push(j!({"name": format!("Ltwo{k}"), "spins": [], "structure": s}));
            }
            for (name, ls) in rules {
                let couplings: Vec<Value> = ls
                    .iter()
                    .map(|l| {
                        if *l == "Ltwo0" {
                            c0["name"].clone()
                        } else {
                            j!("GC_neg")
                        }
                    })
                    .collect();
                m["vertex_rules"].as_array_mut().unwrap().push(j!({
                    "name": name, "particles": ["B", "B"], "color_structures": ["1"],
                    "lorentz_structures": ls, "couplings": [couplings], "loop_order": 1,
                    "role": "ct_finite", "operator": "DeltaS1", "grassmann_order": []
                }));
            }
            m
        };
        let rec = named(
            "two structures of one rule",
            &two(&m, &[("n_two", &["Ltwo0", "Ltwo1"])], true),
        );
        assert!(
            rec.failures()
                .iter()
                .any(|f| f.contains("n_two") && f.contains("across its Lorentz structures")),
            "{path}: {:?}",
            rec.failures()
        );
        for (case, model) in [
            (
                "the two structures in two rules",
                two(&m, &[("n_a", &["Ltwo0"]), ("n_b", &["Ltwo1"])], true),
            ),
            (
                "two full structures of one rule",
                two(&m, &[("n_two", &["Ltwo0", "Ltwo1"])], false),
            ),
        ] {
            let rec = admission_check(&model, &AdmissionOptions::default()).unwrap();
            assert!(
                !rec.failures().iter().any(|f| f.contains("hidden hatted")),
                "{path}: {case}: {:?}",
                rec.failures()
            );
        }
    }
}
