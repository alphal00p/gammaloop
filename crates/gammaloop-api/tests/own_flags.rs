//! A direct record's OWN flags and flagged terms at the contraction
//! (`gammaloop_api::commands::contract_networks::own_flags`), on records of the engine at one loop (every sha256 checked
//! before reading).
//!
//! Accepted: a graph of B_gh_B_E_Ebar with a planted numerator (flags raised by the key (0, 0) only, every flagged term
//! in a retained group of the record; its keys are contracted on the erasure's copy, where nothing flagged is left) and
//! a graph of E_Ebar (no flag). Refused, one test each: the graph of E_Ebar with a logarithm in its pole, as an engine
//! writes it that does not check its poles; a logarithm in a pole key beside retained groups, and under clear flags; a
//! raised flag without a retained group, with a group that does not cover it, and one that no key shows; flags that do
//! not read.

use std::path::{Path, PathBuf};

use feynkit_renorm::direct_admission::admit_direct_member;
use feynkit_renorm::group_graphs::sha256_hex;
use gammaloop_api::commands::compare_records::parse_value;
use gammaloop_api::commands::contract_networks::direct_flagged_constant;
use gammaloop_api::commands::contract_networks::erasure::{SecondVerdicts, engine_model as engine_model_of};
use gammaloop_api::commands::contract_networks::own_flags::{
    FLAGGED_POLE_KEY, FLAGS_MALFORMED, UNEXPLAINED_FLAG, Unclean, key_flags, own_flags,
};
use gammalooprs::model::Model;
use gammalooprs::uv::admission::AdmissionContext;
use serde_json::{Value, json};

/// The record of a graph of E_Ebar: the file below `tests` and the sha256 of its bytes.
const CLEAN_POLES: (&str, &str) =
    ("fixtures/own_flags/record.jsonl", "476c3a3b4715e008d62de433d403cc3dc1fc10c12c0eb4961842d296466a6339");
/// The record whose flags its own retained groups explain, and the second decider's side file of it.
const RETAINED: (&str, &str) =
    ("../../zside/tests/vectors/record_zero.json", "57df0e2388ce42947473af1639ec8a29907ce6a8ca140431a88b3cfe3299e160");
const RETAINED_SIDE: (&str, &str) = (
    "fixtures/retained_erasure/verdicts_zero.jsonl",
    "a62f68d64b685a4dda68ddede0957b802e4392c03748e8edbac49bc43f37d47a",
);
/// A full commit as the contraction tool's.
const TOOL_COMMIT: &str = "3889d58e7c2f4edc5f21749c8b4d06528adc3f81";

fn bytes((name, sha256): (&str, &str)) -> Vec<u8> {
    let out = std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join(name)).expect("the fixture");
    assert_eq!(sha256_hex(&out), sha256, "{name}: the bytes of the provenance");
    out
}

fn record(fixture: (&str, &str)) -> Value {
    serde_json::from_slice(&bytes(fixture)).expect("the record is JSON")
}

/// The record of [`CLEAN_POLES`] with its pole times `1 + log(mUV^(-2))`, and with the flags that say so.
fn flagged_poles() -> Value {
    edited(&record(CLEAN_POLES), |copy| {
        let value = value_mut(copy, 0, 1);
        let pole = value.as_str().expect("a value").to_owned();
        *value = json!(format!("{pole}+({pole})*log(gammalooprs::{{}}::mUV^(-2))"));
        copy["checks"]["logarithm"] = json!(true);
        copy["checks"]["auxiliary_mass"] = json!(true);
    })
}

/// The SM one-family model of the repository: its regularization block and its colour group are the records' (the two
/// things the engine's rule reads of a model), as in `tests/retained_erasure.rs`.
fn model() -> Model {
    let path: PathBuf = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../gammalooprs/tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json");
    let text = std::fs::read_to_string(&path).expect("the SM one-family model");
    engine_model_of(&path, &text, &sha256_hex(text.as_bytes())).expect("the model loads")
}

/// [`own_flags`] of `record` as the contraction calls it: admitted, then its own flags.
fn own(record: &Value, model: &Model) -> Result<(), Unclean> {
    let stamp = admit_direct_member(record, "key_form").expect("admitted").expect("a direct record");
    own_flags(record, &stamp, || AdmissionContext::replay_record(record, model).map_err(|e| e.to_string()))
}

/// [`key_flags`] of every key of `record`: what the contraction asks of the record it contracts.
fn keys(record: &Value, model: &Model) -> Result<usize, Unclean> {
    let keys = record["keys"].as_array().expect("keys");
    for key in keys {
        let at = |name: &str| u32::try_from(key[name].as_u64().expect("a coordinate")).expect("u32");
        let value = parse_value(key["value"].as_str().expect("a value")).expect("parses");
        let context = || AdmissionContext::replay_record(record, model).map_err(|e| e.to_string());
        key_flags(&value, (at("r"), at("k")), context)?;
    }
    Ok(keys.len())
}

/// A copy of `record` with `change` made to it.
fn edited(record: &Value, change: impl FnOnce(&mut Value)) -> Value {
    let mut copy = record.clone();
    change(&mut copy);
    copy
}

/// The value of the key `(r, k)` of `record`.
fn value_mut(record: &mut Value, r: u64, k: u64) -> &mut Value {
    let keys = record["keys"].as_array_mut().expect("keys");
    &mut keys.iter_mut().find(|key| key["r"] == r && key["k"] == k).expect("the key")["value"]
}

/// Asserts the refusal `name`, with `detail` in its words.
fn refused<T: std::fmt::Debug>(outcome: Result<T, Unclean>, name: &str, detail: &str) {
    match outcome {
        Err((stated, words)) => assert!(stated == name && words.contains(detail), "{stated}: {words}"),
        Ok(value) => panic!("not refused by {name}: {value:?}"),
    }
}

#[test]
fn flags_of_the_constant_alone_in_retained_groups_go_to_the_two_deciders() {
    let (record, model) = (record(RETAINED), model());
    assert!(record["checks"]["logarithm"] == true && record["checks"]["auxiliary_mass"] == true);
    assert_eq!(own(&record, &model), Ok(()));
    // the flagged-group rule is the one before: refused without verdicts, the erasure's copy with them
    let stamp = admit_direct_member(&record, "key_form").expect("admitted").expect("a direct record");
    let without = direct_flagged_constant(&record, &stamp, None, TOOL_COMMIT);
    assert!(without.as_ref().is_err_and(|e| e.contains("2 retained groups")), "{without:?}");
    let verdicts = SecondVerdicts::from_bytes(&bytes(RETAINED_SIDE), RETAINED_SIDE.1).expect("the side file reads");
    let copy = direct_flagged_constant(&record, &stamp, Some(((&verdicts).into(), &model)), TOOL_COMMIT)
        .expect("both deciders: zero")
        .expect("the erasure's copy");
    // what is contracted holds nothing flagged; the raw record's constant does, and is never contracted
    assert_eq!(keys(&copy, &model), Ok(record["keys"].as_array().expect("keys").len()));
    refused(keys(&record, &model), UNEXPLAINED_FLAG, "(0, 0)");
}

#[test]
fn a_record_without_a_flag_is_accepted() {
    let (record, model) = (record(CLEAN_POLES), model());
    assert_eq!(own(&record, &model), Ok(()));
    assert_eq!(keys(&record, &model), Ok(1));
}

/// A contraction that does not look at the poles accepts this record.
#[test]
fn a_logarithm_in_the_poles_is_refused() {
    let (record, model) = (flagged_poles(), model());
    // the admission reads nothing of it: no retained group, clean elements
    let stamp = admit_direct_member(&record, "key_form").expect("admitted").expect("a direct record");
    assert!(!stamp.unresolved() && stamp.elements_clean && stamp.retained.is_empty());
    assert_eq!(direct_flagged_constant(&record, &stamp, None, TOOL_COMMIT), Ok(None));
    refused(own(&record, &model), FLAGGED_POLE_KEY, "(0, 1)");
    refused(keys(&record, &model), FLAGGED_POLE_KEY, "(0, 1)");
}

#[test]
fn a_flagged_pole_key_is_refused_whatever_the_groups_and_the_flags_say() {
    let model = model();
    // beside retained groups that explain the constant: the logarithm of one of them, and the auxiliary mass alone
    let retained = record(RETAINED);
    let factor = retained["retained_constant_groups"][0]["factor"].as_str().expect("a factor").to_owned();
    for term in [factor.as_str(), "gammalooprs::{}::mUV^2"] {
        let odd = edited(&retained, |copy| {
            let value = value_mut(copy, 0, 1);
            *value = json!(format!("{}+{term}", value.as_str().expect("a value")));
        });
        refused(own(&odd, &model), FLAGGED_POLE_KEY, "(0, 1)");
    }
    // under clear flags: the record's flags say nothing, the key itself is read before it is contracted
    let clear = edited(&flagged_poles(), |copy| {
        copy["checks"]["logarithm"] = json!(false);
        copy["checks"]["auxiliary_mass"] = json!(false);
    });
    assert_eq!(own(&clear, &model), Ok(()));
    refused(keys(&clear, &model), FLAGGED_POLE_KEY, "(0, 1)");
}

#[test]
fn a_raised_flag_without_a_retained_group_that_explains_it_is_refused() {
    let model = model();
    // no key shows it, and no group either
    for flag in ["auxiliary_mass", "float", "logarithm", "master_constant"] {
        let odd = edited(&record(CLEAN_POLES), |copy| copy["checks"][flag] = json!(true));
        refused(own(&odd, &model), UNEXPLAINED_FLAG, flag);
    }
    // the constant shows it: its own groups are left out (the elements' stay, and explain nothing of the graph's key)
    let retained = record(RETAINED);
    let stamp = admit_direct_member(&retained, "key_form").expect("admitted").expect("a direct record");
    let groupless = feynkit_renorm::direct_admission::DirectStamp { retained: Vec::new(), ..stamp.clone() };
    let context = || AdmissionContext::replay_record(&retained, &model).map_err(|e| e.to_string());
    refused(own_flags(&retained, &groupless, context), UNEXPLAINED_FLAG, "no retained group of the key (0, 0)");
    // one of the two groups: the other's terms are left
    for kept in 0..2 {
        let one = feynkit_renorm::direct_admission::DirectStamp { retained: vec![stamp.retained[kept].clone()], ..stamp.clone() };
        refused(own_flags(&retained, &one, context), UNEXPLAINED_FLAG, "(0, 0)");
    }
    // a group of the other mass state, or of another key, explains nothing of the key (0, 0)
    for (field, value) in [("mass_state", json!("before_mass_identification")), ("k", json!(1))] {
        let mut other = stamp.clone();
        other.retained.iter_mut().for_each(|group| group[field] = value.clone());
        refused(own_flags(&retained, &other, context), UNEXPLAINED_FLAG, "no retained group of the key (0, 0)");
    }
    // a flag beside those the groups explain, which no key shows
    let float = edited(&retained, |copy| copy["checks"]["float"] = json!(true));
    refused(own(&float, &model), UNEXPLAINED_FLAG, "no key shows the flag float");
}

#[test]
fn flags_that_do_not_read_are_refused() {
    let model = model();
    let clean = record(CLEAN_POLES);
    let stamp = admit_direct_member(&clean, "key_form").expect("admitted").expect("a direct record");
    let mut missing = clean["checks"].clone();
    missing.as_object_mut().expect("checks").remove("logarithm");
    let mut extra = clean["checks"].clone();
    extra["another"] = json!(true);
    let mut text = clean["checks"].clone();
    text["logarithm"] = json!("false");
    for (checks, detail) in [(Value::Null, "checks null"), (missing, "logarithm"), (extra, "another"), (text, "logarithm")] {
        let odd = edited(&clean, |copy| copy["checks"] = checks);
        let context = || AdmissionContext::replay_record(&odd, &model).map_err(|e| e.to_string());
        refused(own_flags(&odd, &stamp, context), FLAGS_MALFORMED, detail);
    }
}
