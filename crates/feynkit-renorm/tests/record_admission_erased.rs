//! The one exception of THE admission (`feynkit_renorm::record_admission`): the text of a retained constant group of
//! a contracted record itself may hold a row label when the record states the group erased by both deciders. On an
//! engine's record at one loop with a planted numerator, whose groups are zero and hold row labels, and on the second
//! decider's verdicts for it; each planted defect alone.

use feynkit_renorm::direct_admission::{
    ERASED_GROUPS_FIELD, RECORD_LOCATION, RETAINED_GROUPS_FIELD, RetainedContent, erasure_coverage,
};
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::record_admission::{
    RecordRefusal, STAMP_FIELD, STATE_CONTRACTED, STATE_RAW, admit_record, label_head_in, stamp,
};
use serde_json::{Value, json};

const RECORD: &str = include_str!("../../zside/tests/vectors/record_rows.json");
/// The second decider's lines on the six groups of the record.
const VERDICTS: &str = include_str!("fixtures/record_admission_erased/verdicts.jsonl");
const LABEL: &str = "UFO::{}::lab(18,3)";
const VALUE: &str = "UFO::{}::g_s^6";

/// The entry of `erased_groups` that the contraction writes for a group with this verdict.
fn entry(engine: &Value, verdict: &Value) -> Value {
    // the contraction's own names stand for the tool and for the file of the verdicts
    let (contraction, answer) = ("1".repeat(40), sha256_hex(VERDICTS.as_bytes()));
    let text = |field: &str| verdict[field].as_str().expect("a text").to_owned();
    let content = RetainedContent {
        graph: text("graph"),
        location: text("location"),
        r: verdict["r"].as_u64().expect("r"),
        k: verdict["k"].as_u64().expect("k"),
        mass_state: text("mass_state"),
        terms_sha256: text("terms_sha256"),
    };
    json!({
        "group": content.name(), "terms_sha256": content.terms_sha256,
        "deciders": {"exact_reduction": "zero", "second_decider": verdict["outcome"]},
        "identity": {"engine_commit": engine, "contraction_tool_commit": contraction,
                     "second_decider_sha256": verdict["decider_sha256"], "side_file_sha256": answer},
    })
}

/// The record as the contraction hands it on, in the fields that the admission reads, with the fingerprint of its model.
fn contracted() -> (String, Value) {
    let raw: Value = serde_json::from_str(RECORD).expect("json");
    let model = raw[STAMP_FIELD]["sha256"].as_str().expect("a fingerprint").to_owned();
    let of = |verdict: &str| entry(&raw["gammaloop_id"], &serde_json::from_str(verdict).expect("json"));
    let line = json!({
        "id": raw["id"], "gammaloop_id": raw["gammaloop_id"], RETAINED_GROUPS_FIELD: raw[RETAINED_GROUPS_FIELD],
        ERASED_GROUPS_FIELD: VERDICTS.lines().map(of).collect::<Vec<Value>>(),
        STAMP_FIELD: stamp(&model, STATE_CONTRACTED), "constant_flagged_groups": "flagged_all_resolved",
        "keys": [{"r": 0, "k": 1, "by_invariant": [{"dimension_factor": {}, "j": 0, "value": VALUE}]}],
    });
    (model, line)
}

/// The field of the label for which `line` is refused.
fn label_of(model: &str, line: &Value, what: &str) -> String {
    match admit_record(Some(model), line) {
        Err(RecordRefusal::LabelHead { field, .. }) => field,
        other => panic!("{what}: {other:?}"),
    }
}

/// The places of the entries for the record's own groups; the others are for groups of its elements.
fn own(line: &Value) -> Vec<usize> {
    let entries = line[ERASED_GROUPS_FIELD].as_array().expect("the entries");
    let of_record = |e: &Value| e["group"].as_str().expect("a name").contains(&format!("/{RECORD_LOCATION}/"));
    (0..entries.len()).filter(|&n| of_record(&entries[n])).collect()
}

#[test]
fn a_label_in_a_group_that_both_deciders_erased_is_no_labelled_value() {
    let (model, line) = &contracted();
    let groups = line[RETAINED_GROUPS_FIELD].as_array().expect("the groups");
    assert_eq!((groups.len(), own(line).len(), line[ERASED_GROUPS_FIELD].as_array().map(Vec::len)), (2, 2, Some(6)));
    for (group, n) in groups.iter().zip(own(line)) {
        assert_eq!(label_head_in(&group["terms"]).as_deref(), Some(""), "a label in the text itself");
        let digest = sha256_hex(group["terms"].as_str().expect("a text").as_bytes());
        assert_eq!(line[ERASED_GROUPS_FIELD][n]["terms_sha256"], digest.as_str(), "the verdict is for this text");
    }
    assert_eq!(admit_record(Some(model), line), Ok(()));
    // the rule without the exception refuses it: it asks `label_head_in` of the whole record
    assert_eq!(label_head_in(line).as_deref(), Some(".retained_constant_groups[0].terms"));
    // the exception is for `contracted` with the reader's own fingerprint; every other stamp is refused as before
    let refused = |model: Option<&str>, line: &Value| admit_record(model, line).expect_err("refused").name();
    let mut raw = line.clone();
    raw[STAMP_FIELD] = stamp(model, STATE_RAW);
    assert_eq!(refused(Some(model), &raw), "RawRecord");
    assert_eq!(refused(Some(&"0".repeat(64)), line), "ForeignIndexModel");
    assert_eq!(refused(None, line), "StampedRecordWithoutIndexModel");
    let mut unstamped = line.clone();
    unstamped.as_object_mut().expect("an object").remove(STAMP_FIELD);
    assert_eq!(refused(Some(model), &unstamped), "UnstampedRecordOfIndexModel");
    assert_eq!(refused(None, &unstamped), "LabelHead", "a record of a model without the block has no exception");
}

#[test]
fn without_the_whole_erasure_the_text_is_read_as_before() {
    type Plant = fn(&mut Value);
    let defects: [(&str, Plant); 13] = [
        ("one character of the terms changed", |line| {
            let terms = &mut line[RETAINED_GROUPS_FIELD][0]["terms"];
            *terms = json!(terms.as_str().expect("a text").replacen("lab(18,", "lab(17,", 1));
        }),
        ("one of the two groups not named", |line| {
            let n = own(line)[1];
            line[ERASED_GROUPS_FIELD].as_array_mut().expect("the entries").remove(n);
        }),
        ("one decider only", |line| {
            let n = own(line)[0];
            line[ERASED_GROUPS_FIELD][n]["deciders"].as_object_mut().expect("the deciders").remove("second_decider");
        }),
        ("a decider that says nonzero", |line| {
            let n = own(line)[1];
            line[ERASED_GROUPS_FIELD][n]["deciders"]["second_decider"] = json!("nonzero");
        }),
        ("a decider that says nonzero of a group of an element", |line| {
            let n = (0..6).find(|n| !own(line).contains(n)).expect("an entry of an element");
            line[ERASED_GROUPS_FIELD][n]["deciders"]["second_decider"] = json!("nonzero");
        }),
        ("the exact reduction without its zero", |line| line[RETAINED_GROUPS_FIELD][1]["reader_outcome"] = json!("not_zero")),
        ("an entry without the identity", |line| {
            let n = own(line)[0];
            line[ERASED_GROUPS_FIELD][n].as_object_mut().expect("an entry").remove("identity");
        }),
        ("an entry too many", |line| {
            let mut more = line[ERASED_GROUPS_FIELD][own(line)[0]].clone();
            let (was, other) = (more["terms_sha256"].as_str().expect("a digest").to_owned(), sha256_hex(b"other"));
            more["group"] = json!(more["group"].as_str().expect("a name").replace(&was[..16], &other[..16]));
            more["terms_sha256"] = json!(other);
            line[ERASED_GROUPS_FIELD].as_array_mut().expect("the entries").push(more);
        }),
        ("an entry twice", |line| {
            let more = line[ERASED_GROUPS_FIELD][own(line)[0]].clone();
            line[ERASED_GROUPS_FIELD].as_array_mut().expect("the entries").push(more);
        }),
        ("a group twice", |line| {
            let more = line[RETAINED_GROUPS_FIELD][0].clone();
            line[RETAINED_GROUPS_FIELD].as_array_mut().expect("the groups").push(more);
        }),
        ("the entries of the elements only", |line| {
            let kept = own(line);
            let mut n = 0..;
            line[ERASED_GROUPS_FIELD].as_array_mut().expect("the entries").retain(|_| !kept.contains(&n.next().expect("a place")));
        }),
        ("no entry", |line| line[ERASED_GROUPS_FIELD] = json!([])),
        ("no list of entries", |line| drop(line.as_object_mut().expect("an object").remove(ERASED_GROUPS_FIELD))),
    ];
    let (model, line) = &contracted();
    for (what, plant) in &defects {
        let mut line = line.clone();
        plant(&mut line);
        assert_eq!(label_of(model, &line, what), ".retained_constant_groups[0].terms", "{what}");
    }
}

#[test]
fn beside_an_erased_group_every_other_field_is_read() {
    type Plant = fn(&mut Value);
    let places: [(&str, Plant); 9] = [
        (".keys[0].by_invariant[0].value", |line| {
            line["keys"][0]["by_invariant"][0]["value"] = json!(format!("{LABEL}*{VALUE}"));
        }),
        (".retained_constant_groups[1].factor", |line| {
            let factor = &mut line[RETAINED_GROUPS_FIELD][1]["factor"];
            *factor = json!(format!("{LABEL}*{}", factor.as_str().expect("a text")));
        }),
        (".retained_constant_groups[0].flags.logarithm", |line| {
            line[RETAINED_GROUPS_FIELD][0]["flags"] = json!({"logarithm": LABEL});
        }),
        (".retained_constant_groups[0].reason", |line| line[RETAINED_GROUPS_FIELD][0]["reason"] = json!(LABEL)),
        (".retained_constant_groups[0].other.terms", |line| {
            line[RETAINED_GROUPS_FIELD][0]["other"] = json!({"terms": LABEL});
        }),
        (".terms", |line| line["terms"] = json!(LABEL)),
        // the groups of an element, and those of a record inside the record: the exception is for the record's own list
        (".elements[0].retained_constant_groups[0].terms", |line| {
            line["elements"] = json!([{RETAINED_GROUPS_FIELD: line[RETAINED_GROUPS_FIELD]}]);
        }),
        (".header.retained_constant_groups[0].terms", |line| {
            line["header"] = json!({RETAINED_GROUPS_FIELD: line[RETAINED_GROUPS_FIELD],
                                    ERASED_GROUPS_FIELD: line[ERASED_GROUPS_FIELD]});
        }),
        (".note", |line| line["note"] = json!("lab(((")),
    ];
    let (model, line) = &contracted();
    for (field, plant) in &places {
        let mut line = line.clone();
        plant(&mut line);
        let list = |field: &str| line[field].as_array().cloned().expect("a list");
        erasure_coverage(&list(RETAINED_GROUPS_FIELD), &list(ERASED_GROUPS_FIELD)).expect("the groups are still covered");
        assert_eq!(label_of(model, &line, field), *field);
    }
}
