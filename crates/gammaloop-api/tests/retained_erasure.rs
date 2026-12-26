//! THE two-decider erasure of retained constant groups in the contraction
//! (`gammaloop_api::commands::contract_networks::erasure`), on the raw direct record of a one-loop graph of B_gh_B_E_Ebar
//! with a planted numerator (`crates/zside/tests/vectors/PROVENANCE.md`) and the second decider's side file of it (both
//! sha256 checked before reading).
//!
//! The key (0, 0) goes from 7 to 1 top-level terms; six erased groups, each with both deciders `zero`
//! and the complete identity; `flagged_all_resolved` and the elements clean; the copy's transported reading is admitted
//! RESOLVED by THE admission, the original stays unresolved, and without verdicts the refusal is the one before.
//! Four controls: a verdict missing, a verdict of other terms, a verdict `nonzero`, a reader's outcome not zero.
//!
//! The copy's record-level `checks` are recomputed by THE engine's rule on the erased keys and are clean (the
//! original's are not); `key_terms` (0, 0) goes from 7 to 1; the display form of the key (0, 0) loses the same groups.
//! The engine's context needs the model as the engine loads it: The test loads the SM one-family model of
//! `gammalooprs/tests/resources/uv_bmhv/sm_slice`, whose regularization block is the record's (`regularization_sha256`,
//! checked by the erasure) and whose colour group is SU(3), the two things the rule reads of a model. Two controls: a
//! key with a logarithm left is `record_unclean_after_erasure`, a record of another regularization is
//! `engine_context_refused`.
//!
//! The model is loaded as the engine loads it (`erasure::engine_model`: `from_json`, then `with_restriction(None)`),
//! bound by the sha256 of the run's engine model. One control: another sha256, or a `restrict_*.json` beside the model,
//! is `engine_context_refused`.
//!
//! A record whose retained groups are on a coloured ELEMENT only (`no_flagged_group` with `coloured_elements_clean`
//! false; [`element_record`] makes it of the first one; four groups of its element 0, the reader's outcome `zero`): both
//! deciders resolve it, its keys stay as they are, and it is refused when a verdict is missing, not `zero`, or a group is left
//! out.
//!
//! A record whose element groups hold an EXTERNAL momentum (a graph of gh_B_E_Ebar, planted as the first): the engine writes the element's
//! value in edge momenta and its groups in the graph's external momenta; the names of the legs are put in before the
//! exact subtraction, and what does not read is refused by name.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use feynkit_renorm::direct_admission::{RetainedContent, admit_direct_member};
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::mu_ladder::binding::{ErasedGroup, ErasureIdentity};
use gammaloop_api::commands::compare_records::parse_value;
use gammaloop_api::commands::contract_networks::direct_flagged_constant;
use gammaloop_api::commands::contract_networks::erasure::{
    SecondVerdicts, engine_model as engine_model_of, erase_retained, erase_terms, second_decider_sha256,
    transported_reading,
};
use serde_json::{Value, json};
use symbolica::atom::AtomView;

/// The sha256 of the record vector `crates/zside/tests/vectors/record_zero.json`.
const RECORD_SHA256: &str = "57df0e2388ce42947473af1639ec8a29907ce6a8ca140431a88b3cfe3299e160";
/// The sha256 of the side file.
const SIDE_SHA256: &str = "a62f68d64b685a4dda68ddede0957b802e4392c03748e8edbac49bc43f37d47a";
/// The sha256 of `crates/zside/src/second_decider.rs` the side file states.
const DECIDER_SHA256: &str = "739849044b5b3e030262af98b0dd130890370e3c359e197275c8645495f7f6f8";
/// The sha256 of an earlier text of the decider, before its rule for the momentum in a slot of the epsilon.
const FORMER_DECIDER_SHA256: &str = "25ef4dda90e43ec2be5128ed7c2844005b0f4edcec1cf834fe5584b9cb1547a1";
/// The record's engine build (`gammaloop_id`).
const ENGINE_COMMIT: &str = "05d5ec66daeebc010b611cad722f52fb9494cd76";
/// A full commit as the contraction tool's.
const TOOL_COMMIT: &str = "3889d58e7c2f4edc5f21749c8b4d06528adc3f81";

/// The SM one-family model of the repository (module documentation).
fn model_path() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../gammalooprs/tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json")
}

/// The model the engine's context is built with (module documentation), loaded by THE loader of the contraction
/// (`erasure::engine_model`) with its own sha256 as the engine's.
fn engine_model() -> gammalooprs::model::Model {
    let path = model_path();
    let text = std::fs::read_to_string(&path).expect("the SM one-family model");
    engine_model_of(&path, &text, &sha256_hex(text.as_bytes())).expect("the model loads")
}

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/retained_erasure").join(name)
}

/// A record of the test vectors of `zside`.
fn vector(name: &str) -> Vec<u8> {
    std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("../zside/tests/vectors").join(name)).expect("the record vector")
}

fn record() -> Value {
    let bytes = vector("record_zero.json");
    assert_eq!(sha256_hex(&bytes), RECORD_SHA256, "the record vector of the provenance");
    serde_json::from_slice(&bytes).expect("the record is JSON")
}

fn side_bytes() -> Vec<u8> {
    let bytes = std::fs::read(fixture("verdicts_zero.jsonl")).expect("the side file");
    assert_eq!(sha256_hex(&bytes), SIDE_SHA256, "the side file of the provenance");
    bytes
}

/// The side file with its verdict lines (lines 2 to 7) passed through `edit`: `None` drops the line, `Some` writes it.
fn side_edited(edit: impl Fn(usize, Value) -> Option<Value>) -> Vec<u8> {
    let text = String::from_utf8(side_bytes()).expect("UTF-8");
    let mut out = String::new();
    for (i, line) in text.lines().enumerate() {
        if i == 0 {
            out.push_str(line);
        } else if let Some(v) = edit(i, serde_json::from_str(line).expect("a verdict line")) {
            out.push_str(&serde_json::to_string(&v).expect("JSON"));
        } else {
            continue;
        }
        out.push('\n');
    }
    out.into_bytes()
}

/// The verdicts of `bytes`, read with their own sha256.
fn verdicts_of(bytes: &[u8]) -> SecondVerdicts {
    SecondVerdicts::from_bytes(bytes, &sha256_hex(bytes)).expect("the side file reads")
}

/// The number of top-level terms of the key `(r, k)` of `record`'s `keys`.
fn top_level_terms(record: &Value, r: u64, k: u64) -> usize {
    let key = record["keys"]
        .as_array()
        .expect("keys")
        .iter()
        .find(|key| key["r"] == r && key["k"] == k)
        .expect("the key");
    let value = parse_value(key["value"].as_str().expect("a value")).expect("parses");
    match value.as_view() {
        AtomView::Add(add) => add.get_nargs(),
        _ => 1,
    }
}

#[test]
fn the_two_deciders_erase_the_six_retained_groups() {
    let record = record();
    let model = engine_model();
    let verdicts = verdicts_of(&side_bytes());
    assert_eq!(verdicts.file_sha256, SIDE_SHA256);
    assert_eq!(verdicts.decider_sha256, DECIDER_SHA256);
    assert_eq!(second_decider_sha256(), DECIDER_SHA256, "the decider compiled into this build is the side file's");
    assert_eq!(verdicts.len(), 6);
    // the original: admitted and unresolved
    let original = admit_direct_member(&record, "key_form").expect("admitted").expect("a direct record");
    assert!(original.unresolved());
    assert_eq!(top_level_terms(&record, 0, 0), 7);
    // without verdicts: the refusal of before, byte for byte
    assert_eq!(
        direct_flagged_constant(&record, &original, None, TOOL_COMMIT),
        Err("constant_flagged_groups unresolved, coloured_elements_clean false, 2 retained groups: not \
             contracted"
            .to_owned())
    );
    // with them: THE erasure's copy
    let copy = erase_retained(&record, &verdicts, TOOL_COMMIT, &model).expect("both deciders erase every group");
    assert_eq!(
        direct_flagged_constant(&record, &original, Some(((&verdicts).into(), &model)), TOOL_COMMIT),
        Ok(Some(copy.clone()))
    );
    assert_eq!(top_level_terms(&copy, 0, 0), 1);
    // The record-level checks, recomputed by THE engine's rule, are clean (the original's are not)
    let clean = json!({"auxiliary_mass": false, "float": false, "logarithm": false, "master_constant": false});
    assert_ne!(record["checks"], clean);
    assert_eq!(copy["checks"], clean);
    // key_terms follows the keys ((0, 0): 7 -> 1; (0, 1) untouched), and the display form of (0, 0) loses the groups
    assert_eq!(record["key_terms"], json!([{"k": 0, "r": 0, "terms": 7}, {"k": 1, "r": 0, "terms": 4}]));
    assert_eq!(copy["key_terms"], json!([{"k": 0, "r": 0, "terms": 1}, {"k": 1, "r": 0, "terms": 4}]));
    assert_ne!(
        copy["keys"][0]["value_symbolic_colour"],
        record["keys"][0]["value_symbolic_colour"],
        "the display form of the key (0, 0) loses the erased groups"
    );
    assert_eq!(copy["keys"][1], record["keys"][1], "the key (0, 1) holds no group and is unchanged");
    assert_eq!(copy["constant_flagged_groups"], "flagged_all_resolved");
    assert_eq!(copy["coloured_elements_clean"], true);
    assert_eq!(copy["retained_constant_groups"], record["retained_constant_groups"]);
    let erased = copy["erased_groups"].as_array().expect("erased_groups");
    assert_eq!(erased.len(), 6);
    let both_zero: BTreeMap<String, String> =
        BTreeMap::from([("exact_reduction".into(), "zero".into()), ("second_decider".into(), "zero".into())]);
    let identity = ErasureIdentity {
        engine_commit: ENGINE_COMMIT.into(),
        contraction_tool_commit: TOOL_COMMIT.into(),
        second_decider_sha256: DECIDER_SHA256.into(),
        side_file_sha256: SIDE_SHA256.into(),
    };
    let mut locations = BTreeMap::<String, usize>::new();
    for (i, entry) in erased.iter().enumerate() {
        let group = ErasedGroup::read(entry, &format!("erased_groups[{i}]")).expect("the binding's reader");
        group.complete_erasure().expect("a complete two-decider erasure");
        assert_eq!(group.deciders, both_zero);
        assert_eq!(group.identity.as_ref(), Some(&identity));
        let content = RetainedContent::of_erased(&group).expect("its name states its content");
        assert_eq!(content.graph, "B_gh_B_E_Ebar-916b30fbf2e31d6b");
        assert_eq!((content.r, content.k), (0, 0));
        *locations.entry(content.location).or_default() += 1;
    }
    assert_eq!(locations, BTreeMap::from([("element:0".to_owned(), 4), ("record".to_owned(), 2)]));
    // the copy's transported reading is admitted RESOLVED by THE admission (the one flagged-group rule); the copy
    // as a raw record is refused by name (only the contraction writes erased_groups, on a contracted line)
    let stamp = admit_direct_member(&transported_reading(&copy), "value_form").expect("admitted").expect("direct");
    assert!(!stamp.unresolved());
    assert_eq!(stamp.erased.as_ref().map(Vec::len), Some(6));
    let raw = admit_direct_member(&copy, "key_form").expect_err("a raw record with erased_groups");
    assert!(raw.starts_with("ErasedGroupsOnRawRecord"), "{raw}");
    // the original is untouched and stays unresolved
    assert!(record.get("erased_groups").is_none());
    assert!(admit_direct_member(&record, "key_form").expect("admitted").expect("direct").unresolved());
}

#[test]
fn control_1_a_group_without_a_verdict_is_verdict_missing() {
    // drop the last verdict (element 0, before the mass identification)
    let bytes = side_edited(|i, v| (i != 6).then_some(v));
    let verdicts = verdicts_of(&bytes);
    assert_eq!(verdicts.len(), 5);
    let model = engine_model();
    let reason = erase_retained(&record(), &verdicts, TOOL_COMMIT, &model).expect_err("a group without a verdict");
    assert!(reason.starts_with("verdict_missing"), "{reason}");
    // and the contraction's refusal carries it after the detail of before
    let record = record();
    let stamp = admit_direct_member(&record, "key_form").expect("admitted").expect("direct");
    let detail =
        direct_flagged_constant(&record, &stamp, Some(((&verdicts).into(), &model)), TOOL_COMMIT).expect_err("refused");
    assert!(detail.contains("retained groups: not contracted; verdict_missing"), "{detail}");
}

#[test]
fn control_2_a_verdict_of_other_terms_is_verdict_mismatch_or_missing() {
    let bytes = side_edited(|i, mut v| {
        if i == 1 {
            v["terms_sha256"] = json!("0".repeat(64));
        }
        Some(v)
    });
    let reason = erase_retained(&record(), &verdicts_of(&bytes), TOOL_COMMIT, &engine_model()).expect_err("other terms");
    assert!(reason.starts_with("verdict_mismatch") || reason.starts_with("verdict_missing"), "{reason}");
}

#[test]
fn control_3_a_verdict_nonzero_is_second_nonzero() {
    let bytes = side_edited(|i, mut v| {
        if i == 3 {
            v["outcome"] = json!("nonzero");
            v["detail"] = json!("control 3");
        }
        Some(v)
    });
    let reason = erase_retained(&record(), &verdicts_of(&bytes), TOOL_COMMIT, &engine_model()).expect_err("nonzero");
    assert!(reason.starts_with("second_nonzero"), "{reason}");
}

#[test]
fn control_4_a_reader_outcome_not_zero_is_reader_not_zero() {
    let mut record = record();
    record["retained_constant_groups"][0]["reader_outcome"] = json!("not_zero");
    let reason =
        erase_retained(&record, &verdicts_of(&side_bytes()), TOOL_COMMIT, &engine_model()).expect_err("not zero");
    assert!(reason.starts_with("reader_not_zero"), "{reason}");
}

/// A key that keeps a flag once the groups are erased (here a logarithm added to the pole key (0, 1), which
/// holds no group) fails THE engine's record-level rule: `record_unclean_after_erasure`.
#[test]
fn control_5_a_flag_left_after_the_erasure_is_record_unclean_after_erasure() {
    let mut record = record();
    let value = record["keys"][1]["value"].as_str().expect("the key (0, 1)").to_owned();
    record["keys"][1]["value"] = json!(format!("{value}+log(control_five)"));
    let reason = erase_retained(&record, &verdicts_of(&side_bytes()), TOOL_COMMIT, &engine_model())
        .expect_err("a logarithm left");
    assert!(reason.starts_with("record_unclean_after_erasure"), "{reason}");
}

/// The engine's context is the record's: a model whose regularization digest is not the record's refuses
/// (`engine_context_refused`), never another rule.
#[test]
fn control_6_another_regularization_is_engine_context_refused() {
    let mut record = record();
    record["regularization_sha256"] = json!("0".repeat(64));
    let reason = erase_retained(&record, &verdicts_of(&side_bytes()), TOOL_COMMIT, &engine_model())
        .expect_err("another regularization");
    assert!(reason.starts_with("engine_context_refused"), "{reason}");
}

/// The model is the engine's: a model file of another sha256 than the run's engine model, or one with a
/// `restrict_*.json` beside it, is `engine_context_refused`; the same bytes alone load.
#[test]
fn control_7_another_model_file_or_a_restriction_beside_it_is_engine_context_refused() {
    let text = std::fs::read_to_string(model_path()).expect("the SM one-family model");
    let sha = sha256_hex(text.as_bytes());
    let dir = tempfile::tempdir().expect("a temporary directory");
    let path = dir.path().join("model.json");
    std::fs::write(&path, &text).expect("the model copy");
    engine_model_of(&path, &text, &sha).expect("the engine's model, alone in its directory, loads");
    // another sha256 than the run's engine model
    let reason = engine_model_of(&path, &text, &"0".repeat(64)).expect_err("another model file");
    assert!(reason.starts_with("engine_context_refused"), "{reason}");
    assert!(reason.contains(&sha), "{reason}");
    // a restriction file beside the model
    std::fs::write(dir.path().join("restrict_default.json"), "{}").expect("a restriction file");
    let reason = engine_model_of(&path, &text, &sha).expect_err("a restriction beside the model");
    assert!(reason.starts_with("engine_context_refused"), "{reason}");
    assert!(reason.contains("restrict_default.json"), "{reason}");
}

#[test]
fn the_side_file_is_read_with_its_sha256_its_header_and_one_verdict_per_key() {
    let bytes = side_bytes();
    // another sha256 than the file's
    let other = SecondVerdicts::from_bytes(&bytes, &"0".repeat(64)).expect_err("another sha256");
    assert!(other.contains("not the given"), "{other}");
    // a header of another decider source
    let text = String::from_utf8(bytes.clone()).expect("UTF-8");
    let foreign = text.replacen(DECIDER_SHA256, &"1".repeat(64), 1).into_bytes();
    let refused = SecondVerdicts::from_bytes(&foreign, &sha256_hex(&foreign)).expect_err("a foreign decider");
    assert!(refused.contains("this build compiled"), "{refused}");
    // a verdict line twice
    let second_line = text.lines().nth(1).expect("a verdict").to_owned();
    let doubled = format!("{text}{second_line}\n").into_bytes();
    let refused = SecondVerdicts::from_bytes(&doubled, &sha256_hex(&doubled)).expect_err("a key twice");
    assert!(refused.contains("a second verdict of the key"), "{refused}");
}

/// A side file of the decider's FORMER text is refused, by the reader the contraction calls, for its header and for
/// each line; nothing else is wrong with it: it reads once every digest is this build's.
#[test]
fn a_side_file_of_the_deciders_former_text_is_refused() {
    let dir = tempfile::tempdir().expect("a temporary directory");
    let path = dir.path().join("verdicts.jsonl");
    // that text wrote the same lines with its own digest
    let bytes = String::from_utf8(side_bytes()).expect("UTF-8").replace(DECIDER_SHA256, FORMER_DECIDER_SHA256).into_bytes();
    std::fs::write(&path, &bytes).expect("the side file of the former text");
    let refused = format!("{:?}", SecondVerdicts::read(&path, &sha256_hex(&bytes)).expect_err("the former text"));
    for part in [
        "REFUSED [second_verdicts]",
        &format!("the header states the decider_sha256 \"{FORMER_DECIDER_SHA256}\""),
        &format!("this build compiled the second decider {DECIDER_SHA256}"),
    ] {
        assert!(refused.contains(part), "{part}: {refused}");
    }
    let text = String::from_utf8(bytes).expect("UTF-8");
    let header_only = text.replacen(FORMER_DECIDER_SHA256, DECIDER_SHA256, 1).into_bytes();
    let refused = SecondVerdicts::from_bytes(&header_only, &sha256_hex(&header_only)).expect_err("lines of the former text");
    assert!(refused.starts_with(&format!("line 2 states the decider_sha256 {FORMER_DECIDER_SHA256}")), "{refused}");
    let renamed = text.replace(FORMER_DECIDER_SHA256, DECIDER_SHA256);
    assert_eq!(verdicts_of(renamed.as_bytes()).len(), 6);
}

/// A coloured element with retained groups whose `ghost_number` or `loops` is missing or `null` is refused by the
/// replay (`engine_context_refused`), its loops read first. Only rational leftovers (nothing planted), so C1 alone
/// would pass: in an earlier version a missing or null ghost number gave no context (`Ok(None)`), and an element
/// of four loops in a three-loop record escaped `ElementLoops`.
#[test]
fn a_coloured_element_states_its_loops_and_ghost_number() {
    let model = engine_model();
    let verdicts = verdicts_of(&side_bytes());
    let mut three = record();
    three["loops"] = json!(3);
    assert_eq!(three["elements"][0]["prescription"], "ColouredPolePart", "the vector's element 0 is coloured");
    // (case, the element's loops and ghost number: None removes the field; the refusal; None: erased)
    let four_in_three = "an element of 4 loops in a record of 3 loops";
    let cases: [(&str, Option<Value>, Option<Value>, Option<&str>); 7] = [
        ("control", Some(json!(2)), Some(json!(1)), None),
        ("ghost missing, four loops", Some(json!(4)), None, Some(four_in_three)),
        ("ghost null, four loops", Some(json!(4)), Some(Value::Null), Some(four_in_three)),
        ("ghost missing", Some(json!(2)), None, Some("element ghost_number null")),
        ("ghost null", Some(json!(2)), Some(Value::Null), Some("element ghost_number null")),
        ("loops missing", None, Some(json!(1)), Some("element loops null")),
        ("loops null", Some(Value::Null), Some(json!(1)), Some("element loops null")),
    ];
    for (case, loops, ghost, want) in cases {
        let mut rec = three.clone();
        let element = rec["elements"][0].as_object_mut().expect("element 0");
        for (field, v) in [("loops", loops), ("ghost_number", ghost)] {
            match v {
                Some(v) => {
                    element.insert(field.to_owned(), v);
                }
                None => {
                    element.remove(field);
                }
            }
        }
        let got = erase_retained(&rec, &verdicts, TOOL_COMMIT, &model);
        match want {
            None => assert!(got.is_ok(), "{case}: {:?}", got.err()),
            Some(w) => {
                let reason = got.expect_err(case);
                assert!(reason.starts_with("engine_context_refused") && reason.contains(w), "{case}: {reason}");
            }
        }
    }
}

/// The erasure's element re-check admits a declared constant only by the element's replayed context
/// (`AdmissionContext::replay_element`: its `loops`, at most the record's, its `ghost_number`, the record's scheme).
/// The record vector made three-loop (`loops` 3, its coloured ghost-one element 0 three-loop) with an admitted
/// `zeta(3)` planted at the element's projected constant `(0, 0)` in both mass states: the erasure passes
/// (`elements_unclean_after_erasure` does NOT fire). The same element at two loops: the constant is not admitted and
/// the re-check flags it. At four loops (above the record's three): `engine_context_refused`, naming both counts.
#[test]
fn the_element_recheck_admits_by_the_replayed_context() {
    let model = engine_model();
    let verdicts = verdicts_of(&side_bytes());
    let mut three = record();
    three["loops"] = json!(3);
    let element = &mut three["elements"][0];
    assert_eq!((element["loops"].as_u64(), element["ghost_number"].as_u64()), (Some(1), Some(1)), "the vector's element 0");
    assert!(element["retained_constant_groups"].as_array().is_some_and(|groups| !groups.is_empty()));
    element["loops"] = json!(3);
    let planted = "symbolica::{}::zeta(3)*UFO::{}::g_s^3";
    for field in ["value", "value_before_mass_identification"] {
        let entries = element[field].as_array_mut().expect("the element's keys");
        let constant = entries
            .iter_mut()
            .find(|entry| entry["r"] == 0 && entry["k"] == 0)
            .expect("the projected constant (0, 0)");
        let value = constant["value"].as_str().expect("its value").to_owned();
        constant["value"] = json!(format!("{value}+{planted}"));
    }
    erase_retained(&three, &verdicts, TOOL_COMMIT, &model).expect("zeta(3) admitted at the three-loop ghost-one (0, 0)");
    let mut two = three.clone();
    two["elements"][0]["loops"] = json!(2);
    let reason = erase_retained(&two, &verdicts, TOOL_COMMIT, &model).expect_err("not admitted at two loops");
    assert!(reason.starts_with("elements_unclean_after_erasure") && reason.contains("element:0"), "{reason}");
    let mut four = three.clone();
    four["elements"][0]["loops"] = json!(4);
    let reason = erase_retained(&four, &verdicts, TOOL_COMMIT, &model).expect_err("more loops than the record");
    assert!(
        reason.starts_with("engine_context_refused") && reason.contains("an element of 4 loops in a record of 3 loops"),
        "{reason}"
    );
}

// Retained groups on an element only

/// The record of this file as the engine writes one whose own constant holds no flagged group: its own groups are
/// taken out of its keys and of its list, and what the engine says of them goes with them. Its element keeps its four
/// groups. One loop has one element; a second coloured one without a group, as a graph of more loops has it, is put
/// behind it.
fn element_record() -> Value {
    let copy = erase_retained(&record(), &verdicts_of(&side_bytes()), TOOL_COMMIT, &engine_model()).expect("both deciders");
    let mut r = copy.clone();
    r.as_object_mut().expect("an object").remove("erased_groups");
    r["retained_constant_groups"] = json!([]);
    r["constant_flagged_groups"] = json!("no_flagged_group");
    r["coloured_elements_clean"] = json!(false);
    let clean = copy["checks"].clone();
    let mut second = r["elements"][0].clone();
    second["retained_constant_groups"] = json!([]);
    for (field, checks) in [("value", "checks"), ("value_before_mass_identification", "checks_before_mass_identification")] {
        // the pole alone, which holds no group
        second[field].as_array_mut().expect("the element's keys").retain(|key| key["k"] == 1);
        second[checks] = clean.clone();
    }
    r["elements"].as_array_mut().expect("the elements").push(second);
    r
}

/// The second decider's side file of [`element_record`]: the lines of the element.
fn element_side() -> String {
    let bytes = side_edited(|_, v| (v["location"] != "record").then_some(v));
    String::from_utf8(bytes).expect("UTF-8")
}

/// The refusal of the erasure of `record` with the side file `side`; the graph's refusal carries it.
fn element_refusal(record: &Value, side: &str) -> String {
    let (verdicts, model) = (verdicts_of(side.as_bytes()), engine_model());
    let reason = erase_retained(record, &verdicts, TOOL_COMMIT, &model).expect_err("refused");
    if let Ok(Some(stamp)) = admit_direct_member(record, "key_form") {
        assert!(stamp.unresolved());
        let detail = direct_flagged_constant(record, &stamp, Some(((&verdicts).into(), &model)), TOOL_COMMIT)
            .expect_err("the graph is refused");
        assert!(detail.ends_with(&format!("; {reason}")), "{detail}");
    }
    reason
}

#[test]
fn groups_on_an_element_only_are_erased_by_both_deciders_and_the_keys_stay() {
    let (record, model) = (element_record(), engine_model());
    let side = element_side();
    let verdicts = verdicts_of(side.as_bytes());
    assert_eq!(verdicts.decider_sha256, DECIDER_SHA256);
    assert_eq!(verdicts.len(), 4);
    let original = admit_direct_member(&record, "key_form").expect("admitted").expect("a direct record");
    assert!(original.unresolved());
    // without verdicts: refused as before
    assert_eq!(
        direct_flagged_constant(&record, &original, None, TOOL_COMMIT),
        Err("constant_flagged_groups no_flagged_group, coloured_elements_clean false, 0 retained groups: \
             not contracted"
            .to_owned())
    );
    let copy = erase_retained(&record, &verdicts, TOOL_COMMIT, &model).expect("both deciders erase every group");
    assert_eq!(
        direct_flagged_constant(&record, &original, Some(((&verdicts).into(), &model)), TOOL_COMMIT),
        Ok(Some(copy.clone()))
    );
    // the record's own constant had no flagged group and has none; only the two fields below differ, no key does
    assert_eq!(copy["constant_flagged_groups"], "no_flagged_group");
    assert_eq!(copy["coloured_elements_clean"], true);
    let mut back = copy.clone();
    back["coloured_elements_clean"] = json!(false);
    back.as_object_mut().expect("an object").remove("erased_groups");
    assert_eq!(back, record, "every other field, the keys and the record-level checks included");
    let mut locations = BTreeMap::<(String, String), usize>::new();
    for (i, entry) in copy["erased_groups"].as_array().expect("erased_groups").iter().enumerate() {
        let group = ErasedGroup::read(entry, &format!("erased_groups[{i}]")).expect("the binding's reader");
        group.complete_erasure().expect("a complete two-decider erasure");
        assert_eq!(group.identity.as_ref().expect("an identity").side_file_sha256, sha256_hex(side.as_bytes()));
        let content = RetainedContent::of_erased(&group).expect("its name states its content");
        *locations.entry((content.location, content.mass_state)).or_default() += 1;
    }
    let at = |state: &str| ("element:0".to_owned(), state.to_owned());
    assert_eq!(locations, BTreeMap::from([(at("before_mass_identification"), 2), (at("identified"), 2)]));
    // the reading of its contracted line is admitted resolved; as a raw record the copy is refused
    let stamp = admit_direct_member(&transported_reading(&copy), "value_form").expect("admitted").expect("direct");
    assert!(!stamp.unresolved());
    assert_eq!((stamp.flagged.as_str(), stamp.erased.as_ref().map(Vec::len)), ("no_flagged_group", Some(4)));
    let raw = admit_direct_member(&copy, "key_form").expect_err("a raw record with erased_groups");
    assert!(raw.starts_with("ErasedGroupsOnRawRecord"), "{raw}");
}

#[test]
fn an_element_group_without_the_second_deciders_zero_is_refused() {
    let (record, side) = (element_record(), element_side());
    let lines: Vec<&str> = side.lines().collect();
    assert_eq!(lines.len(), 5, "the header and four verdicts");
    let with = |i: usize, line: Option<String>| -> String {
        let mut out: Vec<String> = lines.iter().map(|l| (*l).to_owned()).collect();
        match line {
            Some(l) => out[i] = l,
            None => {
                out.remove(i);
            }
        }
        out.join("\n") + "\n"
    };
    for i in 1..lines.len() {
        // each verdict in turn: missing; not zero; refused by the decider; of other terms
        let reason = element_refusal(&record, &with(i, None));
        assert!(reason.starts_with("verdict_missing"), "{reason}");
        for (outcome, name) in [("nonzero", "second_nonzero"), ("refused", "second_refused")] {
            let mut v: Value = serde_json::from_str(lines[i]).expect("a verdict");
            v["outcome"] = json!(outcome);
            let reason = element_refusal(&record, &with(i, Some(v.to_string())));
            assert!(reason.starts_with(name), "{reason}");
        }
        let mut v: Value = serde_json::from_str(lines[i]).expect("a verdict");
        v["terms_sha256"] = json!("0".repeat(64));
        let reason = element_refusal(&record, &with(i, Some(v.to_string())));
        assert!(reason.starts_with("verdict_mismatch"), "{reason}");
    }
    // no verdict at all
    let reason = element_refusal(&record, &format!("{}\n", lines[0]));
    assert!(reason.starts_with("verdict_missing"), "{reason}");
}

#[test]
fn an_element_unclean_for_another_reason_is_refused() {
    let (record, side) = (element_record(), element_side());
    let groups = |r: &mut Value| r["elements"][0]["retained_constant_groups"].take();
    // the reader's outcome not zero, whatever the second decider says
    for i in 0..4 {
        let mut r = record.clone();
        r["elements"][0]["retained_constant_groups"][i]["reader_outcome"] = json!("not_zero");
        let reason = element_refusal(&r, &side);
        assert!(reason.starts_with("reader_not_zero"), "{reason}");
    }
    // a group that is not listed stays in the element's value: its logarithm is still there
    for i in 0..4 {
        let mut r = record.clone();
        let Value::Array(mut left) = groups(&mut r) else { panic!("an array") };
        left.remove(i);
        r["elements"][0]["retained_constant_groups"] = Value::Array(left);
        let reason = element_refusal(&r, &side);
        assert!(reason.starts_with("elements_unclean_after_erasure"), "{reason}");
    }
    // no group listed anywhere: nothing an erasure could resolve
    let mut r = record.clone();
    groups(&mut r);
    r["elements"][0]["retained_constant_groups"] = json!([]);
    let reason = element_refusal(&r, &side);
    assert!(reason.starts_with("retained_groups_absent"), "{reason}");
    // another element unclean without a group of its own
    let mut r = record.clone();
    let other = (0..r["elements"].as_array().map_or(0, Vec::len))
        .find(|i| *i != 0 && r["elements"][*i]["prescription"] == "ColouredPolePart")
        .expect("a second coloured element");
    r["elements"][other]["checks"]["logarithm"] = json!(true);
    let reason = element_refusal(&r, &side);
    assert!(reason.starts_with("elements_unclean_after_erasure"), "{reason}");
    // a status that does not go with it
    let mut r = record.clone();
    r["constant_flagged_groups"] = json!("unresolved");
    let reason = element_refusal(&r, &side);
    assert!(reason.starts_with("retained_group_malformed"), "{reason}");
}

// ------------------------------------------------------------------ an element's groups with an external momentum

/// The sha256 of the record vector `record_momentum.json`, a graph of `gh_B_E_Ebar`: two retained groups of the record
/// and four of its element 0, the whole graph, each group with an external momentum, in one term in the epsilon.
const MOMENTUM_RECORD_SHA256: &str = "ccf40498d0d4b1816cc3e5a297bc99256e10b1d0410400a0c0b0e1805d2426f6";
/// The sha256 of its side file.
const MOMENTUM_SIDE_SHA256: &str = "0fa1fafca40437c65fa23e65f1b6fcb79bc0e637c7971aeb09087999ba189cac";

fn momentum_record() -> Value {
    let bytes = vector("record_momentum.json");
    assert_eq!(sha256_hex(&bytes), MOMENTUM_RECORD_SHA256, "the record vector of the provenance");
    serde_json::from_slice(&bytes).expect("the record is JSON")
}

fn momentum_verdicts() -> SecondVerdicts {
    let bytes = std::fs::read(fixture("verdicts_momentum.jsonl")).expect("the side file");
    assert_eq!(sha256_hex(&bytes), MOMENTUM_SIDE_SHA256, "the side file of the provenance");
    verdicts_of(&bytes)
}

/// The engine writes an element's value in edge momenta and its groups in the graph's external momenta. If the
/// contraction did not read the value in the groups' momenta, every graph of this kind would be refused
/// (`erasure_terms_absent`).
#[test]
fn groups_with_an_external_momentum_leave_the_element_that_names_the_edges() {
    let (record, model, verdicts) = (momentum_record(), engine_model(), momentum_verdicts());
    assert_eq!(verdicts.len(), 6);
    let element = &record["elements"][0];
    let groups = element["retained_constant_groups"].as_array().expect("groups");
    assert_eq!(groups.len(), 4);
    for group in groups {
        let field = if group["mass_state"] == "identified" { "value" } else { "value_before_mass_identification" };
        let at = |key: &&Value| key["r"] == group["r"] && key["k"] == group["k"];
        let key = element[field].as_array().expect("keys").iter().find(at).expect("the group's key");
        let text = |value: &Value| value.as_str().expect("a text").to_owned();
        let reason = erase_terms(&text(&key["value"]), &text(&group["terms"])).expect_err("other names");
        assert!(reason.starts_with("erasure_terms_absent"), "the recorded text names the edges: {reason}");
    }
    let original = admit_direct_member(&record, "key_form").expect("admitted").expect("a direct record");
    assert!(original.unresolved());
    let copy = erase_retained(&record, &verdicts, TOOL_COMMIT, &model).expect("both deciders erase every group");
    assert_eq!(
        direct_flagged_constant(&record, &original, Some(((&verdicts).into(), &model)), TOOL_COMMIT),
        Ok(Some(copy.clone()))
    );
    // the record's own two groups of three terms leave its key (0, 0); the element's are of no key and change none
    assert_eq!((top_level_terms(&record, 0, 0), top_level_terms(&copy, 0, 0)), (7, 1));
    assert_eq!(copy["keys"][1], record["keys"][1]);
    assert_eq!(copy["elements"], record["elements"], "the element records stay as the engine wrote them");
    let clean = json!({"auxiliary_mass": false, "float": false, "logarithm": false, "master_constant": false});
    assert_ne!(record["checks"], clean);
    assert_eq!(copy["checks"], clean);
    let stamp = admit_direct_member(&transported_reading(&copy), "value_form").expect("admitted").expect("direct");
    assert!(!stamp.unresolved());
    assert_eq!((stamp.flagged.as_str(), stamp.erased.as_ref().map(Vec::len)), ("flagged_all_resolved", Some(6)));
}

/// The names come from the record's legs and are proved by the exact subtraction: legs exchanged, another leg eliminated
/// (its momentum is then the sum of the others), legs that do not read, and a logarithm beside the groups are refused,
/// each by its name.
#[test]
fn an_element_whose_external_momenta_do_not_read_is_refused() {
    let (model, verdicts) = (engine_model(), momentum_verdicts());
    let refused = |what: &str, edit: &dyn Fn(&mut Value)| -> String {
        let mut record = momentum_record();
        edit(&mut record);
        erase_retained(&record, &verdicts, TOOL_COMMIT, &model).expect_err(what)
    };
    let cases: [(&str, &str, &str, &dyn Fn(&mut Value)); 7] = [
        ("the edges of two legs exchanged", "erasure_terms_absent", "element:0.value", &|record| {
            record["legs"][0]["edge"] = json!(1);
            record["legs"][1]["edge"] = json!(0);
        }),
        ("the momentum of another leg eliminated", "erasure_terms_absent", "element:0.value", &|record| {
            record["momentum_eliminated"] = json!(0);
        }),
        ("no statement of the eliminated momentum", "element_momenta_refused", "does not state", &|record| {
            record.as_object_mut().expect("an object").remove("momentum_eliminated");
        }),
        ("an eliminated momentum of no leg", "element_momenta_refused", "momentum_eliminated 3 of 3 legs", &|record| {
            record["momentum_eliminated"] = json!(3);
        }),
        ("two legs on one edge", "element_momenta_refused", "on one edge each", &|record| {
            record["legs"][2]["edge"] = json!(1);
        }),
        ("a leg without a half-edge", "element_momenta_refused", "a leg without a half-edge", &|record| {
            record["legs"][2]["hedge"] = Value::Null;
        }),
        ("a logarithm beside the groups", "elements_unclean_after_erasure", "element:0", &|record| {
            let value = &mut record["elements"][0]["value"][0]["value"];
            *value = json!(format!("{}+log(gammalooprs::{{}}::mUV^(-2))", value.as_str().expect("a value")));
        }),
    ];
    for (what, name, part, edit) in cases {
        let reason = refused(what, edit);
        assert!(reason.starts_with(name) && reason.contains(part), "{what}: {reason}");
    }
}
