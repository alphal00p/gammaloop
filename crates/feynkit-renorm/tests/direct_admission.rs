//! The direct admission in `feynkit-renorm`: its closed vocabularies, the admission of a minimal raw record and of a
//! contracted line, the refusals of the vocabularies by name, the strict contracted reader's version rule, the join and
//! the fields. The admission on records written by the engine is tested in `gammaloop-api` (`direct_records.rs`,
//! `direct_replay.rs`), which calls this one.

use feynkit_renorm::direct_admission::{
    admit_direct_member, contracted_line_v1, d21_empty, join_direct_stamps, key_coordinate, C12NotComputed,
    DirectCertificate, DirectOptionLabel, FlaggedGroups, CONTRACTED_SCHEMA_V2, D21_FIELDS, DIRECT_FIELDS,
    DIRECT_LOOP_NORMALISATION,
};
use feynkit_renorm::networks::formats::{CONTRACTED_SCHEMA, DIRECT_VALUE_FORM, PARTIAL_CONSTANT};
use serde_json::{json, Value};

/// A raw direct record with every field the admission reads (no key: `complete` without `(0, 0)` means zero).
fn raw() -> Value {
    json!({
        "id": "g", "key_form": DIRECT_VALUE_FORM, "direct_option": "A", "constant": "complete", "keys": [],
        "insertion_roles": ["breaking"], "symbols": null, "regularization_sha256": "0".repeat(64),
        "loop_normalisation": {"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1"},
        "constant_flagged_groups": "no_flagged_group", "retained_constant_groups": [],
        "coloured_elements_clean": true, "record_level": "elements", "elements": [],
    })
}

fn with(document: &Value, changes: &[(&str, Value)]) -> Value {
    let mut document = document.clone();
    for (field, value) in changes {
        document[*field] = value.clone();
    }
    document
}

fn refusal(document: &Value, form_field: &str) -> String {
    admit_direct_member(document, form_field).expect_err("a refusal")
}

#[test]
fn the_vocabularies_are_closed() {
    let labels = |all: Vec<&'static str>| {
        let set: std::collections::BTreeSet<_> = all.iter().collect();
        assert_eq!(set.len(), all.len(), "distinct labels {all:?}");
        all
    };
    for option in DirectOptionLabel::ALL {
        assert_eq!(DirectOptionLabel::from_label(option.label()), Some(option));
    }
    assert_eq!(labels(DirectOptionLabel::ALL.map(DirectOptionLabel::label).to_vec()), ["A", "C"]);
    for certificate in DirectCertificate::ALL {
        assert_eq!(DirectCertificate::from_label(certificate.label()), Some(certificate));
    }
    assert_eq!(
        labels(DirectCertificate::ALL.map(DirectCertificate::label).to_vec()),
        ["complete", "zero_convergent_root", "not_requested", "incomplete", PARTIAL_CONSTANT]
    );
    for status in FlaggedGroups::ALL {
        assert_eq!(FlaggedGroups::from_label(status.label()), Some(status));
    }
    assert_eq!(
        labels(FlaggedGroups::ALL.map(FlaggedGroups::label).to_vec()),
        ["no_flagged_group", "flagged_all_resolved", "unresolved"]
    );
    assert_eq!(C12NotComputed::from_label("direct_scheme"), Some(C12NotComputed::DirectScheme));
    assert_eq!(C12NotComputed::ALL.len(), 1);
    for unknown in ["", "B", "Complete", "resolved", "tagged_scheme"] {
        assert_eq!(DirectOptionLabel::from_label(unknown), None);
        assert_eq!(DirectCertificate::from_label(unknown), None);
        assert_eq!(FlaggedGroups::from_label(unknown), None);
        assert_eq!(C12NotComputed::from_label(unknown), None);
    }
    // the fields are direct fields, and their empty state is the admitted one
    assert!(D21_FIELDS.iter().all(|field| DIRECT_FIELDS.contains(field)));
    assert_eq!(d21_empty().map(|(field, _)| field), D21_FIELDS);
}

#[test]
fn a_raw_record_and_its_stamp() {
    let stamp = admit_direct_member(&raw(), "key_form").unwrap().expect("a direct record");
    assert_eq!((stamp.option.as_str(), stamp.constant.as_str()), ("A", "complete"));
    assert!(!stamp.unresolved());
    assert_eq!(stamp.d21_fields(), d21_empty());
    let written: Vec<&str> = stamp.fields().iter().map(|(field, _)| *field).collect();
    assert!(DIRECT_FIELDS.iter().all(|field| written.contains(field)), "{written:?}");
    // a tagged document: no stamp; a direct field on it refused
    let tagged = json!({"id": "t", "key_form": "bmhv_blocks/2"});
    assert_eq!(admit_direct_member(&tagged, "key_form").unwrap(), None);
    let found = refusal(&with(&tagged, &[("constant", "complete".into())]), "key_form");
    assert!(found.starts_with("DirectFieldOnTaggedRecord"), "{found}");
    assert_eq!(key_coordinate(&json!({"r": 0, "k": 3})), Some((0, 3)));
    assert_eq!(key_coordinate(&json!({"r": 0, "k": u64::from(u32::MAX) + 1})), None);
}

#[test]
fn the_vocabularies_refuse_by_name() {
    let key = json!([{"r": 0, "k": 0, "value": "1"}]);
    for (what, changes, name) in [
        ("option Z", vec![("direct_option", json!("Z"))], "UnknownDirectOption"),
        ("incomplete", vec![("constant", json!("incomplete"))], "IncompleteConstant"),
        ("partial", vec![("constant", json!(PARTIAL_CONSTANT))], "PartialClassRecord"),
        ("an unknown certificate", vec![("constant", json!("certified"))], "UnknownCertificate"),
        (
            "a key under zero_convergent_root",
            vec![("constant", json!("zero_convergent_root")), ("keys", key.clone())],
            "ZeroConvergentRootWithKey",
        ),
        ("(0, 0) under not_requested", vec![("constant", json!("not_requested")), ("keys", key)], "ConstantWithoutCertificate"),
        ("an unknown flagged status", vec![("constant_flagged_groups", json!("resolved"))], "InconsistentFlaggedGroups"),
        (
            "flagged without a retained group",
            vec![("constant_flagged_groups", json!("flagged_all_resolved"))],
            "InconsistentFlaggedGroups",
        ),
        ("a symbols override", vec![("symbols", json!({"epsilon": "eps"}))], "DirectSymbolOverrideRefused"),
        ("record level none", vec![("record_level", json!("none"))], "UncheckedColouredElements"),
        ("elements null", vec![("elements", Value::Null)], "UncheckedColouredElements"),
    ] {
        let found = refusal(&with(&raw(), &changes), "key_form");
        assert!(found.starts_with(name), "{what}: {found}");
    }
}

#[test]
fn the_contracted_reader_and_the_join() {
    let mut line = raw();
    let object = line.as_object_mut().unwrap();
    object.remove("key_form");
    object.remove("elements");
    object.insert("value_form".into(), DIRECT_VALUE_FORM.into());
    object.insert("contraction".into(), json!({"schema": CONTRACTED_SCHEMA_V2}));
    let (plain, stamp) = contracted_line_v1(&line).unwrap();
    assert!(stamp.is_some());
    assert!(DIRECT_FIELDS.iter().all(|field| plain.get(field).is_none()), "{plain}");
    assert_eq!(plain["value_form"], "bmhv_blocks/2");
    assert_eq!(plain["contraction"]["schema"], CONTRACTED_SCHEMA);
    let mut v1 = line.clone();
    v1["contraction"]["schema"] = CONTRACTED_SCHEMA.into();
    assert!(contracted_line_v1(&v1).unwrap_err().starts_with("DirectStampInSchemaV1"));
    let tagged_v2 = json!({"id": "t", "value_form": "bmhv_blocks/2", "contraction": {"schema": CONTRACTED_SCHEMA_V2}});
    assert!(contracted_line_v1(&tagged_v2).unwrap_err().starts_with("SchemaV2WithoutDirectStamp"));
    let found = contracted_line_v1(&with(&line, &[("direct_option", json!("Z"))])).unwrap_err();
    assert!(found.starts_with("contracted line: UnknownDirectOption"), "{found}");
    // the join: one loop normalisation per sum
    let a = stamp.unwrap();
    let mut b = a.clone();
    assert_eq!(join_direct_stamps(&[a.clone(), b.clone()]).unwrap(), a);
    b.loop_normalisation = json!({"additional_normalization": "1", "loop_ratio": "1"});
    assert!(join_direct_stamps(&[a, b]).unwrap_err().starts_with("DirectLoopNormalisationMix"));
}

/// `join_direct_stamps` itself admits one loop normalisation, (`MSbar`, `-1`, `-1`). A direct call with a stamp of an
/// older build (no `normalization`: its FMFTandMATAD and MSbar runs wrote the same two texts, the legacy collision),
/// alone or two of them (before: joined, no mix), with `FMFTandMATAD`, or with another ratio or additional
/// normalisation, is refused by name (`DirectNormalisationRefused`); beside a genuine stamp the mix is refused first.
/// The admission refuses a fourth key or a `normalization` that is not a text by its shape (`InvalidDirectField`); a
/// legacy stamp and an `FMFTandMATAD` one are refused by the admission itself (the tests below).
#[test]
fn the_join_admits_one_loop_normalisation() {
    let genuine = admit_direct_member(&raw(), "key_form").unwrap().expect("a direct stamp");
    assert_eq!(
        genuine.loop_normalisation,
        json!({"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1"})
    );
    assert_eq!(DIRECT_LOOP_NORMALISATION.len(), 3);
    assert_eq!(join_direct_stamps(&[genuine.clone()]).unwrap(), genuine);
    let stamp = |loop_normalisation: Value| {
        let mut stamp = genuine.clone();
        stamp.loop_normalisation = loop_normalisation;
        stamp
    };
    let legacy = stamp(json!({"additional_normalization": "-1", "loop_ratio": "-1"}));
    for (what, members) in [
        ("one legacy stamp", vec![legacy.clone()]),
        (
            "two legacy stamps (an FMFTandMATAD and an MSbar run of an older build)",
            vec![legacy.clone(), legacy.clone()],
        ),
        (
            "FMFTandMATAD",
            vec![stamp(json!({"normalization": "FMFTandMATAD", "additional_normalization": "-1", "loop_ratio": "-1"}))],
        ),
        (
            "another ratio",
            vec![stamp(json!({"normalization": "MSbar", "additional_normalization": "1", "loop_ratio": "1"}))],
        ),
        (
            "not the exact text",
            vec![stamp(json!({"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1.0"}))],
        ),
        (
            "a fourth key",
            vec![stamp(json!({
                "normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1", "x": "1"
            }))],
        ),
        ("not an object", vec![stamp(json!("MSbar"))]),
    ] {
        let refused = join_direct_stamps(&members).expect_err(what);
        assert!(refused.starts_with("DirectNormalisationRefused"), "{what}: {refused}");
    }
    let mixed = join_direct_stamps(&[genuine.clone(), legacy]).expect_err("a genuine and a legacy stamp");
    assert!(mixed.starts_with("DirectLoopNormalisationMix"), "{mixed}");
    for (what, loop_normalisation) in [
        (
            "a fourth key",
            json!({"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1", "x": "1"}),
        ),
        (
            "a normalization that is not a text",
            json!({"normalization": 1, "additional_normalization": "-1", "loop_ratio": "-1"}),
        ),
    ] {
        let refused = refusal(&with(&raw(), &[("loop_normalisation", loop_normalisation)]), "key_form");
        assert!(refused.starts_with("InvalidDirectField"), "{what}: {refused}");
    }
}

/// `admit_direct_member` itself admits the ONE loop normalisation (`MSbar`, `-1`, `-1`): a raw record and a
/// contracted line of an `FMFTandMATAD` run are refused by name (`DirectNormalisationRefused`) at their own
/// admission, before any join.
#[test]
fn the_member_admission_refuses_an_fmftandmatad_stamp() {
    let fmft = json!({"normalization": "FMFTandMATAD", "additional_normalization": "-1", "loop_ratio": "-1"});
    let refused = refusal(&with(&raw(), &[("loop_normalisation", fmft.clone())]), "key_form");
    assert!(refused.starts_with("DirectNormalisationRefused") && refused.contains("FMFTandMATAD"), "{refused}");
    let mut line = with(&raw(), &[("loop_normalisation", fmft)]);
    line["value_form"] = line["key_form"].take();
    let refused = refusal(&line, "value_form");
    assert!(refused.starts_with("DirectNormalisationRefused"), "the contracted line: {refused}");
    assert!(admit_direct_member(&raw(), "key_form").unwrap().is_some(), "the genuine stamp is admitted");
}

/// A LEGACY stamp (an older build's: no `normalization`, so its FMFTandMATAD and MSbar runs wrote the same two texts)
/// is refused by `admit_direct_member` itself (`DirectNormalisationRefused`), no longer admitted and left to the join.
#[test]
fn the_member_admission_refuses_a_legacy_stamp() {
    let legacy = json!({"additional_normalization": "-1", "loop_ratio": "-1"});
    let refused = refusal(&with(&raw(), &[("loop_normalisation", legacy)]), "key_form");
    assert!(refused.starts_with("DirectNormalisationRefused"), "{refused}");
}

/// A clean element record of a direct record: `support`, ghost number, vertex roles and prescription; a
/// `ColouredPolePart` one carries its checks in both mass states and its retained groups.
fn element(prescription: Option<&str>, ghost_number: u64, roles: &[&str]) -> Value {
    let mut element =
        json!({"support": [1, 2], "ghost_number": ghost_number, "ct_identifier": {"vertex_roles": roles}});
    element["prescription"] = prescription.map_or(Value::Null, Value::from);
    if prescription == Some("ColouredPolePart") {
        let clean = json!({"auxiliary_mass": false, "logarithm": false, "master_constant": false, "float": false});
        element["checks"] = clean.clone();
        element["checks_before_mass_identification"] = clean;
        element["retained_constant_groups"] = json!([]);
    }
    element
}

/// Consistency as the writer writes, not tamper detection. Admitted: a clean coloured element, a `PolePart` element
/// of a support without a source, an explicit `prescription: null` (a convergent support, of a source-bearing
/// ghost-one support too), and a ghost-one element whose roles hold no insertion role (no further inference).
/// Refused by name: the disguised element (a source-bearing ghost-one support relabelled `PolePart`, its checks and
/// retained groups omitted: before, it passed the filter of the checked set), the same with `Unsubtracted`, and an
/// element without the key `prescription` (`UncheckedColouredElements`); element records beside a transported
/// stamp, on a record stamped `contracted` and on a contracted line (`ElementsBesideTransportedStamp`).
#[test]
fn the_element_records_are_consistent_with_the_writer() {
    let coloured = element(Some("ColouredPolePart"), 1, &["breaking"]);
    let admitted = [
        coloured.clone(),
        element(Some("PolePart"), 0, &["tree"]),
        element(None, 0, &["tree"]),
        element(None, 1, &["breaking"]),
        element(Some("PolePart"), 1, &["tree"]),
    ];
    for (index, one) in admitted.iter().enumerate() {
        let document = with(&raw(), &[("elements", json!([coloured.clone(), one.clone()]))]);
        admit_direct_member(&document, "key_form").unwrap_or_else(|refusal| panic!("element {index}: {refusal}"));
    }
    let mut disguised = coloured.clone();
    disguised["prescription"] = "PolePart".into();
    for field in ["checks", "checks_before_mass_identification", "retained_constant_groups"] {
        disguised.as_object_mut().unwrap().remove(field);
    }
    let mut unsubtracted = disguised.clone();
    unsubtracted["prescription"] = "Unsubtracted".into();
    let mut without = element(Some("PolePart"), 0, &["tree"]);
    without.as_object_mut().unwrap().remove("prescription");
    for (what, odd) in [
        ("a disguised coloured element", disguised),
        ("an unsubtracted label on a coloured support", unsubtracted),
        ("an element without its prescription", without),
    ] {
        let found = refusal(&with(&raw(), &[("elements", json!([coloured.clone(), odd]))]), "key_form");
        assert!(found.starts_with("UncheckedColouredElements"), "{what}: {found}");
    }
    let contracted_stamp = feynkit_renorm::record_admission::stamp(&"0".repeat(64), "contracted");
    let transported = with(&raw(), &[("index_model", contracted_stamp.clone())]);
    let found = refusal(&transported, "key_form");
    assert!(found.starts_with("ElementsBesideTransportedStamp"), "{found}");
    let mut without_elements = transported.clone();
    without_elements.as_object_mut().unwrap().remove("elements");
    admit_direct_member(&without_elements, "key_form").expect("a transported stamp without element records");
    let mut line = with(&raw(), &[("value_form", json!(DIRECT_VALUE_FORM))]);
    line.as_object_mut().unwrap().remove("key_form");
    let found = refusal(&line, "value_form");
    assert!(found.starts_with("ElementsBesideTransportedStamp"), "a contracted line with elements: {found}");
}
