//! THE ADMISSION of a record by every tool that sums, compares, relabels or reads records as class data (ONE admission
//! rule, ONE function). It lives here, in the port's crate, so that the engine (`group_sum`, the comparison tool, the
//! relabelling tool, which depend on this crate) and the port's reader call the same function.
//!
//! A record of a run whose model file has the block `extensions.hepkit_renorm.index_model` carries the STAMP
//! [`STAMP_FIELD`] `{"sha256": <the block's fingerprint>, "state": "raw" | "contracted"}`; a record of a model without
//! the block carries none. [`admit_record`] works on the JSON of the record and the fingerprint of the reader's model
//! (`None`: the model has no block): an ALLOW-LIST (an unstamped record only without the block, a record `contracted`
//! only with the model's own fingerprint; everything else refused by name, [`RecordRefusal`]) and, as a second line of
//! defence, a record holding the label head [`LABEL_HEAD`] in ANY field is refused whatever its stamp, with
//! ONE exception: the text `terms` of the retained constant groups of a contracted record itself, when the record's
//! `erased_groups` cover them ([`erasure_coverage`]). The value of such a record has the groups no more; their text
//! travels to be held against the digest that both deciders found zero, and enters no sum. The fingerprint itself is
//! computed by the caller (the index model's one fingerprint function).

use serde_json::{json, Value};
use symbolica::atom::{Atom, AtomCore, AtomView};

use crate::direct_admission::{erasure_coverage, ERASED_GROUPS_FIELD, RETAINED_GROUPS_FIELD};

/// The record field of the stamp: `{"sha256": <the block's fingerprint>, "state": "raw" | "contracted"}`.
pub const STAMP_FIELD: &str = "index_model";
/// The state of a record the engine writes for a model with an index-model block.
pub const STATE_RAW: &str = "raw";
/// The state of a record the contraction tool writes after its integrity check.
pub const STATE_CONTRACTED: &str = "contracted";
/// The name of the label head (`lab(<row id>, <occurrence integer>)` after the DOT rewrite).
pub const LABEL_HEAD: &str = "UFO::lab";

/// The stamp a record carries in [`STAMP_FIELD`].
///
/// ```
/// use feynkit_renorm::record_admission::{stamp, STATE_RAW};
///
/// assert_eq!(stamp("ab", STATE_RAW), serde_json::json!({"sha256": "ab", "state": "raw"}));
/// ```
pub fn stamp(sha256: &str, state: &str) -> Value {
    json!({"sha256": sha256, "state": state})
}

// ---------------------------------------------------------------------------------------------------------------
// The admission of a record by a reader that sums, compares or relabels records.
// ---------------------------------------------------------------------------------------------------------------

/// Why a record is not admitted ([`admit_record`]). Each variant is a name; the message starts with it.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum RecordRefusal {
    /// A raw record of a model with an index-model block: it needs its network (the contraction tool), with or
    /// without labels.
    #[error(
        "RawRecord: the record '{id}' is in state raw (a raw record of a model with an index-model block means \
         nothing without its network: only the contraction tool reads it)"
    )]
    RawRecord { id: String },
    /// A record without the stamp, read with a model that has an index-model block.
    #[error(
        "UnstampedRecordOfIndexModel: the record '{id}' carries no stamp, but the model has an index-model block \
         (sha256 {model})"
    )]
    UnstampedRecordOfIndexModel { id: String, model: String },
    /// A `contracted` record of another block.
    #[error(
        "ForeignIndexModel: the record '{id}' is contracted for the index model {record}, the model's block is \
         {model}"
    )]
    ForeignIndexModel {
        id: String,
        record: String,
        model: String,
    },
    /// A stamped record read with a model without an index-model block.
    #[error(
        "StampedRecordWithoutIndexModel: the record '{id}' carries the stamp state '{state}', but the model has \
         no index-model block"
    )]
    StampedRecordWithoutIndexModel { id: String, state: String },
    /// A stamp that is not `{"sha256": <64 hex>, "state": "raw" | "contracted"}`.
    #[error("MalformedStamp: the record '{id}': {detail}")]
    MalformedStamp { id: String, detail: String },
    /// The second line of defence: a `lab` head in a field of the record (every field is read).
    #[error(
        "LabelHead: the record '{id}' holds a label head ({LABEL_HEAD}) in {field}: a labelled record is never \
         summed, compared or relabelled"
    )]
    LabelHead { id: String, field: String },
}

impl RecordRefusal {
    /// The name of the refusal (the variant).
    pub fn name(&self) -> &'static str {
        match self {
            Self::RawRecord { .. } => "RawRecord",
            Self::UnstampedRecordOfIndexModel { .. } => "UnstampedRecordOfIndexModel",
            Self::ForeignIndexModel { .. } => "ForeignIndexModel",
            Self::StampedRecordWithoutIndexModel { .. } => "StampedRecordWithoutIndexModel",
            Self::MalformedStamp { .. } => "MalformedStamp",
            Self::LabelHead { .. } => "LabelHead",
        }
    }
}

fn record_id(record: &Value) -> String {
    match &record["id"] {
        Value::String(id) => id.clone(),
        Value::Null => "(no id)".to_owned(),
        other => other.to_string(),
    }
}

/// The stamp of `record`: `None` without the field; `(sha256, state)` otherwise, refused when malformed.
pub fn read_stamp(record: &Value) -> Result<Option<(String, String)>, RecordRefusal> {
    let Some(field) = record.get(STAMP_FIELD) else {
        return Ok(None);
    };
    let malformed = |detail: String| RecordRefusal::MalformedStamp {
        id: record_id(record),
        detail,
    };
    let Value::Object(map) = field else {
        return Err(malformed(format!("the field {STAMP_FIELD} is {field}, not an object")));
    };
    if map.len() != 2 {
        return Err(malformed(format!(
            "the stamp {field} does not have exactly the keys sha256 and state"
        )));
    }
    let (Some(Value::String(sha)), Some(Value::String(state))) = (map.get("sha256"), map.get("state")) else {
        return Err(malformed(format!(
            "the stamp {field} does not have the string keys sha256 and state"
        )));
    };
    if sha.len() != 64 || !sha.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b)) {
        return Err(malformed(format!(
            "the stamp's sha256 '{sha}' is not 64 lowercase hex digits"
        )));
    }
    if state != STATE_RAW && state != STATE_CONTRACTED {
        return Err(malformed(format!(
            "the stamp's state '{state}' is neither {STATE_RAW} nor {STATE_CONTRACTED}"
        )));
    }
    Ok(Some((sha.clone(), state.clone())))
}

/// The ADMISSION of a record by a reader that sums, compares or relabels records: with the fingerprint of the reader's
/// model `model` (`None`: the model has no index-model block), a record is admitted only (i) without a stamp when
/// `model` is `None`, or (ii) stamped `contracted` with exactly `model`'s fingerprint; and in both cases only when no
/// field of it holds a `lab` head ([`label_head_in`]); in case (ii) the text of a retained constant group that the
/// record itself states erased is no such field ([`label_head_beside_erased`]). Everything else is refused by name.
///
/// ```
/// use feynkit_renorm::record_admission::{admit_record, stamp, STATE_CONTRACTED, STATE_RAW};
///
/// let sha = "0".repeat(64);
/// let component = serde_json::json!({"id": "g", "keys": [{"k": 1, "r": 0, "value": "x"}]});
/// assert!(admit_record(None, &component).is_ok());
/// assert!(admit_record(Some(&sha), &component).is_err());
/// let mut raw = component.clone();
/// raw["index_model"] = stamp(&sha, STATE_RAW);
/// assert_eq!(admit_record(Some(&sha), &raw).unwrap_err().name(), "RawRecord");
/// let mut contracted = component.clone();
/// contracted["index_model"] = stamp(&sha, STATE_CONTRACTED);
/// assert!(admit_record(Some(&sha), &contracted).is_ok());
/// assert_eq!(admit_record(Some(&"1".repeat(64)), &contracted).unwrap_err().name(), "ForeignIndexModel");
/// ```
pub fn admit_record(model: Option<&str>, record: &Value) -> Result<(), RecordRefusal> {
    let id = record_id(record);
    match (model, read_stamp(record)?) {
        (None, None) => {}
        (None, Some((_, state))) => {
            return Err(RecordRefusal::StampedRecordWithoutIndexModel { id, state });
        }
        (Some(model), None) => {
            return Err(RecordRefusal::UnstampedRecordOfIndexModel {
                id,
                model: model.to_owned(),
            });
        }
        (Some(_), Some((_, state))) if state == STATE_RAW => {
            return Err(RecordRefusal::RawRecord { id });
        }
        (Some(model), Some((sha, _))) if sha != model => {
            return Err(RecordRefusal::ForeignIndexModel {
                id,
                record: sha,
                model: model.to_owned(),
            });
        }
        (Some(_), Some(_)) => {}
    }
    let label = match model {
        // `contracted` with the model's own fingerprint: every other stamp has been refused above
        Some(_) => label_head_beside_erased(record),
        None => label_head_in(record),
    };
    if let Some(field) = label {
        return Err(RecordRefusal::LabelHead { id, field });
    }
    Ok(())
}

/// [`label_head_in`] of a record stamped `contracted`, but for the text `terms` of the record's OWN retained constant
/// groups (the entries of its top-level [`RETAINED_GROUPS_FIELD`]) when its [`ERASED_GROUPS_FIELD`] cover them
/// ([`erasure_coverage`]: every group named with the sha256 of exactly this text, zero by both deciders, and no entry of
/// the record too many). Every other field is read as in any record, the other fields of these groups included; without
/// the coverage every field is.
fn label_head_beside_erased(record: &Value) -> Option<String> {
    let found = label_head_in(record)?;
    let list = |field: &str| record.get(field).and_then(Value::as_array);
    let covered = list(RETAINED_GROUPS_FIELD)
        .zip(list(ERASED_GROUPS_FIELD))
        .is_some_and(|(retained, erased)| erasure_coverage(retained, erased).is_ok());
    if !covered {
        return Some(found);
    }
    let mut rest = record.clone();
    for group in rest[RETAINED_GROUPS_FIELD].as_array_mut().into_iter().flatten() {
        group["terms"] = Value::Null;
    }
    label_head_in(&rest)
}

/// The path of the first field of `record` (every field, not only the keys) whose text holds a label
/// head: a string containing `lab(` that parses to an expression with the head [`LABEL_HEAD`], or that does not
/// parse at all (fail closed); `None` if there is none.
pub fn label_head_in(record: &Value) -> Option<String> {
    fn walk(value: &Value, path: &mut Vec<String>) -> Option<String> {
        match value {
            Value::String(text) if text.contains("lab(") => {
                let found = match symbolica::try_parse!(text) {
                    Ok(atom) => holds_label_head(&atom),
                    Err(_) => true,
                };
                found.then(|| path.join(""))
            }
            Value::Array(items) => items.iter().enumerate().find_map(|(n, item)| {
                path.push(format!("[{n}]"));
                let found = walk(item, path);
                path.pop();
                found
            }),
            Value::Object(map) => map.iter().find_map(|(key, item)| {
                path.push(format!(".{key}"));
                let found = walk(item, path);
                path.pop();
                found
            }),
            _ => None,
        }
    }
    walk(record, &mut Vec::new())
}

/// Whether `value` holds a function with the head [`LABEL_HEAD`].
pub fn holds_label_head(value: &Atom) -> bool {
    let mut found = false;
    value.as_view().visitor(&mut |part| {
        if let AtomView::Fun(f) = part
            && f.get_symbol().get_name() == LABEL_HEAD
        {
            found = true;
        }
        !found
    });
    found
}

#[cfg(test)]
mod tests {
    //! The admission with its planted controls.

    use super::*;

    fn record(stamp_value: Option<Value>) -> Value {
        let mut record = json!({
            "id": "g",
            "status": "ok",
            "keys": [{"k": 1, "r": 0, "value": "UFO::x*UFO::y"}],
            "elements": [{"value": [{"k": 1, "r": 0, "value": "UFO::x"}],
                          "value_before_mass_identification": [{"k": 1, "r": 0, "value": "UFO::x"}]}],
        });
        if let Some(stamp_value) = stamp_value {
            record[STAMP_FIELD] = stamp_value;
        }
        record
    }

    /// THE ALLOW-LIST and its refusals by name, one planted record per refusal.
    #[test]
    fn the_admission_is_an_allow_list() {
        let ours = "a".repeat(64);
        let other = "b".repeat(64);
        // admitted: unstamped without a block; contracted with the model's own block
        assert_eq!(admit_record(None, &record(None)), Ok(()));
        assert_eq!(
            admit_record(Some(&ours), &record(Some(stamp(&ours, STATE_CONTRACTED)))),
            Ok(())
        );
        let name = |model: Option<&str>, stamped: Option<Value>| {
            admit_record(model, &record(stamped)).unwrap_err().name()
        };
        assert_eq!(name(Some(&ours), None), "UnstampedRecordOfIndexModel");
        assert_eq!(name(Some(&ours), Some(stamp(&ours, STATE_RAW))), "RawRecord");
        assert_eq!(
            name(Some(&ours), Some(stamp(&other, STATE_CONTRACTED))),
            "ForeignIndexModel"
        );
        assert_eq!(name(None, Some(stamp(&ours, STATE_RAW))), "StampedRecordWithoutIndexModel");
        assert_eq!(
            name(None, Some(stamp(&ours, STATE_CONTRACTED))),
            "StampedRecordWithoutIndexModel"
        );
        assert_eq!(name(Some(&ours), Some(stamp(&ours, "precontracted"))), "MalformedStamp");
        assert_eq!(name(Some(&ours), Some(stamp("abc", STATE_RAW))), "MalformedStamp");
        assert_eq!(name(Some(&ours), Some(json!("raw"))), "MalformedStamp");
        let mut extra = stamp(&ours, STATE_CONTRACTED);
        extra["n"] = 1.into();
        assert_eq!(name(Some(&ours), Some(extra)), "MalformedStamp");
    }

    /// THE SECOND LINE: a `lab` head in ANY field is refused, whatever the stamp; PLANTED CONTROL: the same
    /// record with the label set to 1 is admitted (the refusal rests on the head).
    #[test]
    fn a_label_head_in_any_field_is_refused() {
        let ours = "a".repeat(64);
        let mut in_keys = record(None);
        in_keys["keys"][0]["value"] = "UFO::lab(101,3)*UFO::x".into();
        let refusal = admit_record(None, &in_keys).unwrap_err();
        assert_eq!(refusal.name(), "LabelHead");
        assert!(refusal.to_string().contains(".keys[0].value"), "{refusal}");
        // a label only in the values before the mass identification
        let mut elsewhere = record(None);
        elsewhere["elements"][0]["value_before_mass_identification"][0]["value"] =
            "UFO::lab(102,1)*UFO::x".into();
        let refusal = admit_record(None, &elsewhere).unwrap_err();
        assert!(
            refusal
                .to_string()
                .contains(".elements[0].value_before_mass_identification[0].value"),
            "{refusal}"
        );
        // whatever the stamp: a contracted record holds no label
        let mut contracted = in_keys.clone();
        contracted[STAMP_FIELD] = stamp(&ours, STATE_CONTRACTED);
        assert_eq!(admit_record(Some(&ours), &contracted).unwrap_err().name(), "LabelHead");
        // text that looks like a label and does not parse: refused (fail closed)
        let mut unreadable = record(None);
        unreadable["note"] = "lab(((".into();
        assert_eq!(admit_record(None, &unreadable).unwrap_err().name(), "LabelHead");
        // PLANTED CONTROL: the label set to 1
        let mut one = in_keys.clone();
        one["keys"][0]["value"] = "UFO::x".into();
        assert_eq!(admit_record(None, &one), Ok(()));
        // a head whose name only ends like the label's is no label
        let mut slab = record(None);
        slab["keys"][0]["value"] = "UFO::slab(1,2)*UFO::x".into();
        assert_eq!(admit_record(None, &slab), Ok(()));
    }

}
