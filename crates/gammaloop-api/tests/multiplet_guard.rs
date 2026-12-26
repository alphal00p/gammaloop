//! The multiplet records at the engine's readers of records: `group_sum` (the code of `renormalize --group-record`
//! and of the comparison tool's group) and `relabel_record` (the relabelling tool) admit only an unstamped record
//! when the model has no index-model block and a record `contracted` with the model's own block; each other record
//! is refused BY NAME, and a record holding a label head whatever its stamp. Planted controls: the component records
//! are summed as before (the group record without a stamp field, the same document), and a contracted record of the
//! block is summed with its stamp carried into the group record.

use gammaloop_api::commands::compare_records::bmhv_settings;
use gammaloop_api::commands::renormalize::group_sum;
use gammalooprs::initialisation::test_initialise;
use gammalooprs::model::Model;
use gammalooprs::uv::multiplet_guard::{
    index_model_fingerprint, index_model_sha256, stamp, STAMP_FIELD, STATE_CONTRACTED, STATE_RAW,
};
use serde_json::{json, Value};

const MODEL: &str = include_str!(
    "../../gammalooprs/tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json"
);

fn block() -> Value {
    json!({
        "format": "gamma5-index-model/1", "conventions": {}, "index_spaces": [], "groups": [], "gradings": [],
        "tensors": [], "particles": {}, "rules": {},
    })
}

/// The model without and with an index-model block (the engine only hashes the block).
fn models() -> (Model, Model, String) {
    let without = Model::from_json(MODEL).unwrap();
    let mut value: Value = serde_json::from_str(MODEL).unwrap();
    value["extensions"]["hepkit_renorm"]["index_model"] = block();
    let with = Model::from_json(&value.to_string()).unwrap();
    let sha = index_model_fingerprint(&with).expect("the block is read");
    assert_eq!(sha, index_model_sha256(&block()));
    assert_eq!(index_model_fingerprint(&without), None);
    (without, with, sha)
}

fn record(id: &str, value: &str) -> Value {
    json!({
        "schema": "gammaloop.renormalize.record/1", "id": id, "status": "ok", "loops": 1,
        "legs": [{"momentum": 0, "particle": "B"}, {"momentum": 1, "particle": "B"}],
        "key_form": "bmhv_blocks/2",
        "keys": [{"k": 1, "r": 0, "value": value}],
    })
}

fn refusal(graphs: &[Value], model: &Model) -> String {
    let refs: Vec<&Value> = graphs.iter().collect();
    match group_sum(&refs, Some(1), &bmhv_settings(), model) {
        Ok(_) => "summed".to_owned(),
        Err(error) => format!("{error:#}"),
    }
}

#[test]
fn group_sum_admits_by_allow_list_and_refuses_by_name() {
    test_initialise().unwrap();
    let (without, with, sha) = models();
    let settings = bmhv_settings();
    let plain = vec![record("a", "UFO::gp^2"), record("b", "2*UFO::gp^2")];
    // PLANTED CONTROL: the component route sums as before, no stamp field in the group record
    let refs: Vec<&Value> = plain.iter().collect();
    let document = group_sum(&refs, Some(1), &settings, &without).unwrap().document();
    assert!(document.get(STAMP_FIELD).is_none());
    assert_eq!(document["keys"].as_array().unwrap().len(), 1);
    // a stamp-less record of a model WITH a block
    assert!(refusal(&plain, &with).contains("UnstampedRecordOfIndexModel"));
    // raw records, without labels (label-free graphs) and with them
    let raw: Vec<Value> = plain
        .iter()
        .map(|r| {
            let mut r = r.clone();
            r[STAMP_FIELD] = stamp(&sha, STATE_RAW);
            r
        })
        .collect();
    assert!(refusal(&raw, &with).contains("RawRecord"));
    // a contracted record of another block
    let mut foreign = plain.clone();
    foreign[1][STAMP_FIELD] = stamp(&"c".repeat(64), STATE_CONTRACTED);
    foreign[0][STAMP_FIELD] = stamp(&sha, STATE_CONTRACTED);
    assert!(refusal(&foreign, &with).contains("ForeignIndexModel"));
    // a stamped record read with a model without the block
    assert!(refusal(&raw, &without).contains("StampedRecordWithoutIndexModel"));
    // THE SECOND LINE: a label head and no stamp, model without the block (the probe's records)
    let labelled = vec![
        record("a", "UFO::lab(101,1)*UFO::gp^2+UFO::lab(102,1)*UFO::gp^2"),
        record("b", "2*UFO::gp^2"),
    ];
    assert!(refusal(&labelled, &without).contains("LabelHead"));
    // contracted with the model's own block: summed, the stamp carried into the group record
    let contracted: Vec<Value> = plain
        .iter()
        .map(|r| {
            let mut r = r.clone();
            r[STAMP_FIELD] = stamp(&sha, STATE_CONTRACTED);
            r
        })
        .collect();
    let refs: Vec<&Value> = contracted.iter().collect();
    let summed = group_sum(&refs, Some(1), &settings, &with).unwrap().document();
    assert_eq!(summed[STAMP_FIELD], stamp(&sha, STATE_CONTRACTED));
    // the same sum otherwise
    let mut without_stamp = summed.clone();
    without_stamp.as_object_mut().unwrap().remove(STAMP_FIELD);
    assert_eq!(without_stamp, document);
}

/// The sign of a graph with fewer loops than the order. In a sum of order 2 a contracted line of two loops counts with
/// `+1` and one of one loop, whose vertices hold the missing order, with `-1`: `(-1)^(order - loops)`. Two made-up
/// lines, `3 gp^2` at one loop and `5 gp^2` at two, sum to `2 gp^2`. A sum without the sign gives `8 gp^2`, the
/// opposite sign `-2 gp^2`. In the sum of order 1 the one-loop line counts with `+1`.
#[test]
fn a_contracted_line_one_loop_below_the_order_counts_with_minus_one() {
    test_initialise().unwrap();
    let (_, model, sha) = models();
    let line = |id: &str, loops: u32, value: &str| {
        let mut line = record(id, value);
        line["loops"] = json!(loops);
        line[STAMP_FIELD] = stamp(&sha, STATE_CONTRACTED);
        line
    };
    let sum = |order: i64, lines: &[Value]| -> Value {
        let refs: Vec<&Value> = lines.iter().collect();
        group_sum(&refs, Some(order), &bmhv_settings(), &model).unwrap().document()
    };
    let one = line("one", 1, "3*UFO::gp^2");
    let two = line("two", 2, "5*UFO::gp^2");
    let document = sum(2, &[one.clone(), two.clone()]);
    assert_eq!(
        document["graphs"],
        json!([{"id": "one", "loops": 1, "weight": -1}, {"id": "two", "loops": 2, "weight": 1}])
    );
    // the expected values are written by the same sum of one line, whose sign is +1
    let alone = |value: &str| sum(2, &[line("expected", 2, value)])["keys"].clone();
    assert_eq!(document["keys"], alone("2*UFO::gp^2"));
    for wrong in ["8*UFO::gp^2", "-2*UFO::gp^2"] {
        assert_ne!(document["keys"], alone(wrong), "{wrong}");
    }
    let first_order = sum(1, &[one]);
    assert_eq!(first_order["graphs"], json!([{"id": "one", "loops": 1, "weight": 1}]));
    assert_eq!(first_order["keys"], alone("3*UFO::gp^2"));
}

/// The relabelling (`relabel_record`, the library function of `gammaloop-relabel`): the same allow-list before
/// anything else ("the relabelling tool refuses every stamped state but `contracted`").
#[test]
fn relabel_record_admits_by_allow_list() {
    use gammalooprs::uv::relabel::{relabel_record, Relabelling};
    test_initialise().unwrap();
    let (without, with, sha) = models();
    let r = Relabelling {
        class: vec!["B".into(), "B".into()],
        representative: vec!["B".into(), "B".into()],
        member: vec!["B".into(), "B".into()],
        permutation: vec![0, 1],
        odd: vec![false, false],
        representative_id: "B_B".into(),
        member_id: "B_B".into(),
        particles: std::collections::BTreeMap::new(),
    };
    let settings = bmhv_settings();
    let refused = |model: &Model, record: &Value| match relabel_record(&settings, model, record, &r, 1) {
        Ok(_) => "relabelled".to_owned(),
        Err(error) => format!("{error:#}"),
    };
    let plain = record("a", "UFO::gp^2");
    assert!(refused(&with, &plain).contains("UnstampedRecordOfIndexModel"));
    let mut raw = plain.clone();
    raw[STAMP_FIELD] = stamp(&sha, STATE_RAW);
    assert!(refused(&with, &raw).contains("RawRecord"));
    let mut foreign = plain.clone();
    foreign[STAMP_FIELD] = stamp(&"d".repeat(64), STATE_CONTRACTED);
    assert!(refused(&with, &foreign).contains("ForeignIndexModel"));
    assert!(refused(&without, &raw).contains("StampedRecordWithoutIndexModel"));
    let labelled = record("a", "UFO::lab(101,1)*UFO::gp^2");
    assert!(refused(&without, &labelled).contains("LabelHead"));
    // PLANTED CONTROL: the admitted records pass the admission (and fail, if at all, later and by another reason)
    for (model, admitted) in [(&without, plain.clone()), (&with, {
        let mut c = plain.clone();
        c[STAMP_FIELD] = stamp(&sha, STATE_CONTRACTED);
        c
    })] {
        let outcome = refused(model, &admitted);
        assert!(!outcome.contains("not relabelled"), "{outcome}");
    }
}
