//! A whole raw record of the direct method. Two lines that are equal byte for byte say nothing if neither is a record, so
//! whoever compares two runs of a graph, or takes a record out of a pack, asks this of every line first, before anything
//! is cut out of it:
//! - [`whole_record`]: one JSON object in which no object repeats a member name; every list of values ([`KEY_LISTS`],
//!   [`VALUE_LISTS`]) is a list, and each entry of it has the members of [`ENTRY`] and no other: its place `(r, k)`, two
//!   unsigned numbers, once in its list, and its texts;
//! - [`admit_raw`]: the record is raw. One with a value (`ok`) has the key form of the direct method and passes the
//!   admission of that form ([`admit_direct_member`]). A contracted record is refused by name: the readers of raw records
//!   do not know its form.
//!
//! A refusal is a text that starts with its name.

use std::collections::BTreeSet;

use serde_json::Value;

use crate::direct_admission::{admit_direct_member, key_coordinate};
use crate::record_admission::{STATE_CONTRACTED, STATE_RAW, read_stamp};

/// The lists of final keys of a record: after and before the masses are identified.
pub const KEY_LISTS: [&str; 2] = ["keys", "keys_before_mass_identification"];
/// The lists of an element's values.
pub const VALUE_LISTS: [&str; 2] = ["value", "value_before_mass_identification"];
/// The members of an entry of such a list; the last one may be missing.
pub const ENTRY: [&str; 4] = ["r", "k", "value", "value_symbolic_colour"];

/// One list of values at the place `at`; none where the record has none (`null` or no such member).
fn check_list(at: &str, list: Option<&Value>) -> Result<(), String> {
    let entries = match list {
        None | Some(Value::Null) => return Ok(()),
        Some(Value::Array(entries)) => entries,
        Some(other) => return Err(format!("NotAList: {at}: {}", other.to_string().chars().take(80).collect::<String>())),
    };
    let mut places = BTreeSet::new();
    for entry in entries {
        let place = key_coordinate(entry).ok_or_else(|| format!("EntryWithoutValue: {at}: {entry} has no place (r, k)"))?;
        if !entry["value"].is_string() || !entry.get(ENTRY[3]).is_none_or(Value::is_string) {
            return Err(format!("EntryWithoutValue: {at}: {entry}"));
        }
        if let Some(name) = entry.as_object().into_iter().flatten().map(|(name, _)| name).find(|name| !ENTRY.contains(&name.as_str())) {
            return Err(format!("UnknownMember: {at}: the entry {place:?} has the member {name}"));
        }
        if !places.insert(place) {
            return Err(format!("EntryTwice: {at}: {place:?}"));
        }
    }
    Ok(())
}

/// The record in `line`, whatever its scheme and state (module documentation).
///
/// # Errors
///
/// The refusal of the strict reader; `NotAnObject`, `NotAList`, `EntryWithoutValue`, `UnknownMember`, `EntryTwice`.
pub fn whole_record(line: &str) -> Result<Value, String> {
    let record = json_strict::parse(line).map_err(|refusal| refusal.to_string())?;
    if !record.is_object() {
        return Err("NotAnObject: a line that is no object".to_owned());
    }
    for name in KEY_LISTS {
        check_list(name, record.get(name))?;
    }
    let elements = match record.get("elements") {
        None | Some(Value::Null) => &[][..],
        Some(Value::Array(elements)) => elements,
        Some(_) => return Err("NotAList: elements".to_owned()),
    };
    for (i, element) in elements.iter().enumerate() {
        if !element.is_object() {
            return Err(format!("NotAnObject: elements[{i}]"));
        }
        for name in VALUE_LISTS {
            check_list(&format!("elements[{i}].{name}"), element.get(name))?;
        }
    }
    Ok(record)
}

/// Admits a record as a raw one of the direct method and gives the sha256 of the index model it states.
///
/// # Errors
///
/// `ContractedRecord`, `UnstampedRecord`; of a record with a value `NotOfTheDirectForm` and the refusals of
/// [`admit_direct_member`].
pub fn admit_raw(record: &Value) -> Result<String, String> {
    let id = &record["id"];
    let sha256 = match read_stamp(record).map_err(|e| e.to_string())? {
        Some((sha256, state)) if state == STATE_RAW => sha256,
        Some((_, state)) if state == STATE_CONTRACTED => return Err(format!("ContractedRecord: {id}: only raw records are read here")),
        stamp => return Err(format!("UnstampedRecord: {id}: {stamp:?}")),
    };
    if record["status"] == "ok" && admit_direct_member(record, "key_form")?.is_none() {
        return Err(format!("NotOfTheDirectForm: {id} has the key form {}", record["key_form"]));
    }
    Ok(sha256)
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    fn record() -> Value {
        json!({"id": "g", "status": "ok", "keys": [{"r": 0, "k": 1, "value": "x"}],
            "keys_before_mass_identification": [{"r": 0, "k": 1, "value": "x"}],
            "elements": [{"value": [{"r": 0, "k": 1, "value": "y", "value_symbolic_colour": "z"}], "value_before_mass_identification": null}]})
    }

    #[test]
    fn every_list_of_values_is_a_list_of_whole_entries() {
        let text = record().to_string();
        assert_eq!(whole_record(&text).unwrap(), record());
        let entry = |v: Value| json!([{"r": 0, "k": 1, "value": "x"}, v]);
        for (name, list) in [
            ("EntryWithoutValue", entry(json!({"r": 0, "k": 2}))),
            ("EntryWithoutValue", entry(json!({"r": 0, "k": 2, "value": 0}))),
            ("EntryWithoutValue", entry(json!({"r": 0, "k": 2, "value": "0", "value_symbolic_colour": 0}))),
            ("EntryWithoutValue", entry(json!({"k": 2, "value": "0"}))),
            ("EntryWithoutValue", entry(json!({"r": 0, "k": -2, "value": "0"}))),
            ("EntryWithoutValue", entry(json!({"r": 0, "k": u64::from(u32::MAX) + 1, "value": "0"}))),
            ("UnknownMember", entry(json!({"r": 0, "k": 2, "value": "0", "more": 1}))),
            ("EntryTwice", entry(json!({"r": 0, "k": 1, "value": "0"}))),
            ("NotAList", json!(42)),
            ("NotAList", json!({})),
        ] {
            for at in ["/keys", "/keys_before_mass_identification", "/elements/0/value", "/elements/0/value_before_mass_identification"] {
                let mut r = record();
                *r.pointer_mut(at).unwrap() = list.clone();
                let refused = whole_record(&r.to_string()).unwrap_err();
                assert!(refused.starts_with(&format!("{name}: ")), "{at} {list}: {refused}");
            }
        }
        for (from, to) in [("\"id\":\"g\"", "\"id\":\"h\",\"id\":\"g\""), ("\"value\":\"y\"", "\"value\":\"w\",\"value\":\"y\"")] {
            assert!(text.contains(from));
            assert!(whole_record(&text.replacen(from, to, 1)).unwrap_err().contains("duplicate_member"));
        }
        assert!(whole_record("[]").is_err() && whole_record("{\"elements\":{}}").is_err() && whole_record("{\"elements\":[1]}").is_err());
    }

    #[test]
    fn a_contracted_or_unstamped_record_is_refused_by_name() {
        let with = |state: &str| json!({"id": "g", "status": "refused", "index_model": crate::record_admission::stamp(&"0".repeat(64), state)});
        assert_eq!(admit_raw(&with(STATE_RAW)).unwrap(), "0".repeat(64));
        assert!(admit_raw(&with(STATE_CONTRACTED)).unwrap_err().starts_with("ContractedRecord: "));
        assert!(admit_raw(&json!({"id": "g", "status": "refused"})).unwrap_err().starts_with("UnstampedRecord: "));
        // with a value it must be of the direct form
        let mut ok = with(STATE_RAW);
        (ok["status"], ok["key_form"]) = (json!("ok"), json!("bmhv/3"));
        assert!(admit_raw(&ok).unwrap_err().starts_with("NotOfTheDirectForm: "));
        ok["key_form"] = json!("bmhv_direct/1");
        assert!(admit_raw(&ok).unwrap_err().starts_with("MissingDirectField: "), "the admission of the form is asked");
    }
}
