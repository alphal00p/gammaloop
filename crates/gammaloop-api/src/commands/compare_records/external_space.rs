//! The parity of a `four_dimensional` run with a FULL run of the same graphs (`gammaloop-compare-records
//! external-space`). Both runs are of one engine, one model and one method (direct or tagged); the four-dimensional
//! run is `renormalize --external-space four-dimensional`.
//!
//! Per graph (paired by id; both `ok`, their `legs` equal):
//! - the full record's keys go through `P_ext`, THE engine's projector
//!   ([`gammalooprs::uv::external_space::projector_of_legs`] on the record's legs, then
//!   [`gammalooprs::uv::external_space::ExternalProjector::project_keys`]: every term holding a hatted external
//!   object dropped);
//! - every key of the four-dimensional record is compared BY VALUE with the projected full key
//!   ([`super::compare_keys`], the tool's one rule chain): the barred parts must be equal;
//! - the constant `(0, 0)` must also be equal BY BYTES to the full record's own `(0, 0)` text (the direct constant is
//!   the projected one already);
//! - the keys where the two RAW records differ (by value, before the projection) are reported, with the terms `P_ext`
//!   drops per key: the hatted parts the four-dimensional run does not carry.
//!
//! Element decisions, SEPARATELY from the graph-key parity: per paired graph, each side's `coloured_elements_clean`,
//! `constant_flagged_groups` and retained constant groups, and per element (by support) the C1 flags raised after and
//! before the mass identification and the element's retained groups; every difference is named ([`element_checks`]). A
//! graph-key pass never hides an element-check difference: the graph's `status` is its graph-key parity,
//! `element_checks.status` its own verdict, each counted apart, and the document passes only when both do.
//!
//! Spaces: every full record states no `external_space` (or `d_dimensional`), every four-dimensional one
//! `four_dimensional`; anything else is refused before a key is read. Exit 0: every graph paired, its graph keys
//! passing and its element decisions equal; 1: a difference of either kind, an unpaired graph or a graph not compared;
//! 2: an error.

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use eyre::{Result, eyre};
use feynkit_renorm::direct::{D_DIMENSIONAL, EXTERNAL_SPACE_FIELD, FOUR_DIMENSIONAL};
use serde_json::{Value, json};

use super::{bmhv_settings, compare_keys, load_model, load_records, record_keys};

/// The schema of `external_space.json`.
pub const SCHEMA: &str = "gammaloop.compare_records.external_space/2";

/// The inputs of [`compare_spaces`].
#[derive(Clone, Debug)]
pub struct Inputs {
    /// The full run's records (a records file or a directory of them).
    pub full: PathBuf,
    /// The four-dimensional run's records.
    pub four: PathBuf,
    /// The model both runs were made with.
    pub model: PathBuf,
    /// The commit of the tool, checked against the build's.
    pub tool_commit: String,
}

/// The document and the verdict.
#[derive(Clone, Debug)]
pub struct Outcome {
    /// `external_space.json`.
    pub document: Value,
    /// Every graph paired, its graph keys passing and its element decisions equal.
    pub pass: bool,
}

/// The names of the C1 flags an element's checks raise in one mass state (`checks`: after the mass identification;
/// `checks_before_mass_identification`: before), sorted; `null` when the element carries no checks (an element that
/// is not coloured).
fn raised_flags(checks: &Value) -> Value {
    match checks.as_object() {
        None => Value::Null,
        Some(flags) => Value::from(
            flags
                .iter()
                .filter(|(_, raised)| **raised == Value::Bool(true))
                .map(|(name, _)| name.clone())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect::<Vec<_>>(),
        ),
    }
}

/// The retained constant groups of a record or an element, each as its position, mass state and factor; `null` when
/// the field is absent.
fn retained_groups(groups: &Value) -> Value {
    match groups.as_array() {
        None => Value::Null,
        Some(groups) => Value::from(
            groups
                .iter()
                .map(|g| json!({"r": g["r"], "k": g["k"], "mass_state": g["mass_state"], "factor": g["factor"]}))
                .collect::<Vec<_>>(),
        ),
    }
}

/// One side's element decisions: the record's `coloured_elements_clean`, `constant_flagged_groups` and retained
/// constant groups, and per element (keyed by its support) its prescription, the flags raised after and before the
/// mass identification and its retained groups.
pub fn element_decisions(record: &Value) -> Value {
    let elements: BTreeMap<String, Value> = record["elements"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|element| {
            (
                element["support"].to_string(),
                json!({
                    "prescription": element["prescription"],
                    "after_identification": raised_flags(&element["checks"]),
                    "before_identification": raised_flags(&element["checks_before_mass_identification"]),
                    "retained_constant_groups": retained_groups(&element["retained_constant_groups"]),
                }),
            )
        })
        .collect();
    json!({
        "coloured_elements_clean": record["coloured_elements_clean"],
        "constant_flagged_groups": record["constant_flagged_groups"],
        "retained_constant_groups": retained_groups(&record["retained_constant_groups"]),
        "elements": elements,
    })
}

/// The element decisions of both sides and every difference between them, named (`<field>: full <x>, four <y>`, or
/// `element <support> <field>: ...`, or `element <support>: only in the <side> record`); `status` `equal` or
/// `differ`.
pub fn element_checks(full: &Value, four: &Value) -> Value {
    let (f, g) = (element_decisions(full), element_decisions(four));
    let mut differences = Vec::new();
    for field in ["coloured_elements_clean", "constant_flagged_groups", "retained_constant_groups"] {
        if f[field] != g[field] {
            differences.push(format!("{field}: full {}, four {}", f[field], g[field]));
        }
    }
    let empty = serde_json::Map::new();
    let (fe, ge) = (f["elements"].as_object().unwrap_or(&empty), g["elements"].as_object().unwrap_or(&empty));
    let supports: BTreeSet<&String> = fe.keys().chain(ge.keys()).collect();
    for support in supports {
        match (fe.get(support), ge.get(support)) {
            (Some(a), Some(b)) => {
                for field in ["prescription", "after_identification", "before_identification", "retained_constant_groups"] {
                    if a[field] != b[field] {
                        differences.push(format!("element {support} {field}: full {}, four {}", a[field], b[field]));
                    }
                }
            }
            (a, _) => differences.push(format!(
                "element {support}: only in the {} record",
                if a.is_some() { "full" } else { "four" }
            )),
        }
    }
    json!({
        "status": if differences.is_empty() { "equal" } else { "differ" },
        "differences": differences,
        "full": f,
        "four": g,
    })
}

/// The space a record states: `d_dimensional` when it states none.
///
/// # Errors
///
/// A value other than the two spellings.
pub fn stated_space(record: &Value) -> Result<&'static str> {
    match record.get(EXTERNAL_SPACE_FIELD) {
        None => Ok(D_DIMENSIONAL),
        Some(v) => feynkit_renorm::direct::ExternalSpace::from_json(v)
            .map(feynkit_renorm::direct::ExternalSpace::as_str)
            .map_err(|e| eyre!("graph {}: {e}", record["id"])),
    }
}

/// The edge and half-edge ids of a record's `legs`.
///
/// # Errors
///
/// A leg without an integer `edge` or `hedge`.
pub fn leg_ids(record: &Value) -> Result<(BTreeSet<i64>, BTreeSet<i64>)> {
    let (mut edges, mut hedges) = (BTreeSet::new(), BTreeSet::new());
    for leg in record["legs"].as_array().into_iter().flatten() {
        let (Some(e), Some(h)) = (leg["edge"].as_i64(), leg["hedge"].as_i64()) else {
            return Err(eyre!("graph {}: a leg without an integer edge and hedge: {leg}", record["id"]));
        };
        edges.insert(e);
        hedges.insert(h);
    }
    if edges.is_empty() {
        return Err(eyre!("graph {}: no legs", record["id"]));
    }
    Ok((edges, hedges))
}

fn raw_key_text(record: &Value, r: u64, k: u64) -> Option<&str> {
    record["keys"]
        .as_array()
        .into_iter()
        .flatten()
        .find(|key| key["r"].as_u64() == Some(r) && key["k"].as_u64() == Some(k))
        .and_then(|key| key["value"].as_str())
}

fn compare_graph(
    settings: &gammalooprs::uv::UVgenerationSettings,
    model: &gammalooprs::model::Model,
    id: &str,
    full: &Value,
    four: &Value,
) -> Result<Value> {
    // the element decisions first, for every paired graph (also one whose keys are not compared)
    let elements = element_checks(full, four);
    let (sf, s4) = (full["status"].as_str().unwrap_or("?"), four["status"].as_str().unwrap_or("?"));
    if sf != "ok" || s4 != "ok" {
        return Ok(json!({"id": id, "status": "not_compared", "reason": "a record is not ok",
            "full_status": sf, "four_status": s4, "element_checks": elements}));
    }
    if full["legs"] != four["legs"] {
        return Ok(json!({"id": id, "status": "not_compared", "reason": "the legs differ", "element_checks": elements}));
    }
    let (edges, hedges) = leg_ids(full)?;
    let projector = gammalooprs::uv::external_space::projector_of_legs(settings, model, edges, hedges)?;
    let full_keys = record_keys(full)?;
    let four_keys = record_keys(four)?;
    let (projected, dropped_total) = match projector.project_keys(&full_keys) {
        Ok(p) => p,
        Err(e) => {
            return Ok(json!({"id": id, "status": "not_compared", "reason": "P_ext refuses the full keys",
                "error": format!("{e:#}"), "element_checks": elements}));
        }
    };
    let mut dropped: BTreeMap<String, Value> = BTreeMap::new();
    for ((r, k), value) in &full_keys {
        let (_, momentum, index) = projector.project_value_parts(value)?;
        if momentum + index > 0 {
            dropped.insert(format!("({r},{k})"), json!({"hatted_momentum": momentum, "hatted_index": index}));
        }
    }
    // the barred parts: every key of the four-dimensional record against the projected full key, by value
    let barred = compare_keys(settings, model, &four_keys, &projected)?;
    let barred_equal = barred.iter().all(|k| k["status"] == "equal");
    // the raw records: which keys differ before the projection (the hatted parts, reported only)
    let raw = compare_keys(settings, model, &four_keys, &full_keys)?;
    let raw_differ: Vec<String> = raw
        .iter()
        .filter(|k| k["status"] != "equal")
        .map(|k| format!("({},{})", k["r"], k["k"]))
        .collect();
    // the constant (0, 0): equal by bytes to the full record's own text (absent on both sides: equal)
    let constant_bytes_equal = raw_key_text(four, 0, 0) == raw_key_text(full, 0, 0);
    let constant_value_equal = barred
        .iter()
        .find(|k| k["r"] == 0 && k["k"] == 0)
        .is_none_or(|k| k["status"] == "equal");
    let pass = barred_equal && constant_bytes_equal && constant_value_equal;
    Ok(json!({
        "id": id,
        "status": if pass { "pass" } else { "different" },
        "loops": full["loops"],
        "constant_0_0": {"bytes_equal": constant_bytes_equal, "value_equal": constant_value_equal,
            "present_full": raw_key_text(full, 0, 0).is_some(), "present_four": raw_key_text(four, 0, 0).is_some()},
        "barred_parts_equal": barred_equal,
        "keys_differing_raw": raw_differ,
        "terms_dropped_by_p_ext": dropped_total,
        "terms_dropped_per_key": dropped,
        "checks_equal": full["checks"] == four["checks"],
        "element_checks": elements,
        "barred": barred,
    }))
}

/// The parity (see the module).
///
/// # Errors
///
/// The tool commit, the models, a load (`DirectRunNotFinished`, ...), two methods, a record of the wrong space; a key
/// that does not parse.
pub fn compare_spaces(inputs: &Inputs) -> Result<Outcome> {
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(&inputs.tool_commit).map_err(|e| eyre!(e))?;
    let settings = bmhv_settings();
    let model = load_model(&inputs.model)?;
    let full = load_records(&inputs.full)?;
    let four = load_records(&inputs.four)?;
    if full.scheme != four.scheme {
        return Err(eyre!("REFUSED MixedSchemes: the full run and the four-dimensional run are of two methods of subtraction"));
    }
    for (side, records, want) in [("full", &full.records, D_DIMENSIONAL), ("four", &four.records, FOUR_DIMENSIONAL)] {
        for record in records.values() {
            let space = stated_space(record)?;
            if space != want {
                return Err(eyre!(
                    "REFUSED [MixedExternalSpace] the {side} run's graph {} states {space}; this side is {want}",
                    record["id"]
                ));
            }
        }
    }
    let ids: BTreeSet<&String> = full.records.keys().chain(four.records.keys()).collect();
    let mut graphs = Vec::new();
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    let mut element_counts: BTreeMap<&str, usize> = BTreeMap::new();
    for id in ids {
        let entry = match (full.records.get(id), four.records.get(id)) {
            (Some(f), Some(g)) => compare_graph(&settings, &model, id, f, g)?,
            (f, _) => json!({"id": id, "status": "unpaired", "side": if f.is_some() { "full" } else { "four" }}),
        };
        *counts
            .entry(match entry["status"].as_str() {
                Some("pass") => "pass",
                Some("different") => "different",
                Some("unpaired") => "unpaired",
                _ => "not_compared",
            })
            .or_default() += 1;
        *element_counts
            .entry(match entry["element_checks"]["status"].as_str() {
                Some("equal") => "equal",
                Some("differ") => "differ",
                _ => "unpaired",
            })
            .or_default() += 1;
        graphs.push(entry);
    }
    let keys_pass = !graphs.is_empty() && graphs.iter().all(|g| g["status"] == "pass");
    let elements_equal = !graphs.is_empty() && graphs.iter().all(|g| g["element_checks"]["status"] == "equal");
    let pass = keys_pass && elements_equal;
    let model_bytes = std::fs::read(&inputs.model)?;
    Ok(Outcome {
        document: json!({
            "schema": SCHEMA,
            "status": if pass { "pass" } else { "fail" },
            "tool_commit": tool_commit,
            "model_file_sha256": feynkit_renorm::group_graphs::sha256_hex(&model_bytes),
            "scheme": full.scheme.name(),
            "graph_keys": {"status": if keys_pass { "pass" } else { "fail" }, "counts": counts},
            "element_checks": {"status": if elements_equal { "equal" } else { "differ" }, "counts": element_counts},
            "graphs": graphs,
        }),
        pass,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_record_stating_no_space_is_d_dimensional_and_an_unknown_spelling_is_refused() {
        assert_eq!(stated_space(&json!({"id": "g"})).unwrap(), D_DIMENSIONAL);
        assert_eq!(stated_space(&json!({"id": "g", "external_space": "four_dimensional"})).unwrap(), FOUR_DIMENSIONAL);
        let e = stated_space(&json!({"id": "g", "external_space": "four-dimensional"})).unwrap_err();
        assert!(format!("{e}").contains("UnknownExternalSpace"), "{e}");
    }

    fn flags(raised: &[&str]) -> Value {
        let mut out = serde_json::Map::new();
        for flag in ["auxiliary_mass", "float", "logarithm", "master_constant"] {
            out.insert(flag.into(), Value::Bool(raised.contains(&flag)));
        }
        Value::Object(out)
    }

    fn record(clean: bool, flagged: &str, after: &[&str], before: &[&str], retained: Value) -> Value {
        json!({"id": "g", "coloured_elements_clean": clean, "constant_flagged_groups": flagged,
            "retained_constant_groups": retained.clone(),
            "elements": [
                {"support": [4, 5, 6], "prescription": "PolePart", "checks": null,
                 "checks_before_mass_identification": null, "retained_constant_groups": []},
                {"support": [2, 3, 4, 5, 6], "prescription": "ColouredPolePart", "checks": flags(after),
                 "checks_before_mass_identification": flags(before), "retained_constant_groups": retained},
            ]})
    }

    #[test]
    fn element_decisions_are_compared_apart_and_every_difference_is_named() {
        // the full side clean, the four-dimensional side flagged on unprojected keys
        let full = record(true, "no_flagged_group", &[], &[], json!([]));
        let four = record(false, "no_flagged_group", &["auxiliary_mass", "logarithm"], &["logarithm"], json!([]));
        let c = element_checks(&full, &four);
        assert_eq!(c["status"], "differ");
        assert_eq!(
            c["differences"],
            json!([
                "coloured_elements_clean: full true, four false",
                "element [2,3,4,5,6] after_identification: full [], four [\"auxiliary_mass\",\"logarithm\"]",
                "element [2,3,4,5,6] before_identification: full [], four [\"logarithm\"]",
            ])
        );
        assert_eq!(c["four"]["elements"]["[4,5,6]"]["after_identification"], Value::Null);
        // equal decisions: equal, with both sides shown
        let c = element_checks(&full, &full);
        assert_eq!((c["status"].clone(), c["differences"].clone()), (json!("equal"), json!([])));
        assert_eq!(c["full"]["coloured_elements_clean"], true);
        // a shared unclean condition (master_constant in both states, one retained group, unresolved) is equal and
        // stays visible on both sides
        let group = json!([{"r": 0, "k": 0, "mass_state": "identified", "factor": "zeta(3)", "terms": 2}]);
        let e4 = record(false, "unresolved", &["master_constant"], &["master_constant"], group);
        let c = element_checks(&e4, &e4);
        assert_eq!(c["status"], "equal");
        for side in ["full", "four"] {
            assert_eq!(c[side]["constant_flagged_groups"], "unresolved");
            assert_eq!(c[side]["retained_constant_groups"][0]["factor"], "zeta(3)");
            assert_eq!(c[side]["elements"]["[2,3,4,5,6]"]["before_identification"], json!(["master_constant"]));
        }
        // a changed retained group and an element on one side only are named
        let mut other = e4.clone();
        other["retained_constant_groups"][0]["mass_state"] = json!("before_identification");
        other["elements"].as_array_mut().unwrap().remove(0);
        let d = element_checks(&e4, &other)["differences"].clone();
        let d: Vec<&str> = d.as_array().unwrap().iter().map(|v| v.as_str().unwrap()).collect();
        assert!(d.iter().any(|t| t.starts_with("retained_constant_groups: full ")), "{d:?}");
        assert!(d.contains(&"element [4,5,6]: only in the full record"), "{d:?}");
    }

    #[test]
    fn the_legs_give_the_projectors_edges_and_half_edges() {
        let r = json!({"id": "g", "legs": [{"edge": 4, "hedge": 8}, {"edge": 5, "hedge": 10}]});
        assert_eq!(leg_ids(&r).unwrap(), (BTreeSet::from([4, 5]), BTreeSet::from([8, 10])));
        assert!(leg_ids(&json!({"id": "g", "legs": [{"edge": 4, "hedge": null}]})).is_err());
        assert!(leg_ids(&json!({"id": "g", "legs": []})).is_err());
    }
}
