//! Two direct runs of the same graphs on one model file (`gammaloop-compare-records same-graph`).
//!
//! The bytes of a record can depend on the graphs its process computed before it: the names of summed indices and the
//! order of factors in `elements`. So per graph, paired by id:
//! - EQUAL BYTES: the two lines, each without the build's identity and without the clock of the exact reduction
//!   ([`crate::commands::replay_bytes::normalized`]);
//! - else EQUAL BY VALUE: every field outside the elements' values equal as it stands (status, degrees, flags, counts,
//!   the final keys before and after the masses are identified, the certificates, and of each element everything but its
//!   values), the elements the same in number and order, and each value that is written differently (`value` and
//!   `value_symbolic_colour`, in both mass states) equal by the tool's one rule chain
//!   ([`super::values_equal_explained`], the exact reduction last). An entry `(r, k)` of one side only is compared with
//!   zero, as [`super::compare_keys`] does. Each such value is named with the rule that decided;
//! - else EQUAL VALUES, OTHER ACCOUNT: every value equal in the same way, the final keys' too, but the text of a final
//!   key differs, or a field that tells how a value was reached: [`RECORD_ACCOUNT`] and [`ELEMENT_ACCOUNT`], the degree
//!   and the flags of an element among them. Each is named. It does not pass: whether such a difference is meant is not
//!   this tool's to say;
//! - else UNDECIDED: no difference found, but a value could not be compared (a text that does not parse, a refusal of the
//!   exact reduction). It is not equal and not different;
//! - else DIFFERENT, every difference named: another value, or any other field.
//!
//! WHICH GRAPHS: the caller gives the list of the planned graphs ([`Inputs::planned`]), and the graphs of the two sides
//! together must be exactly these (`NotThePlannedGraphs`): one that both sides lack is not passed over in silence. That
//! the two sides are two different runs, and with which engine, settings and on which host they were made, is not this
//! tool's to say: the caller binds them to their runs.
//!
//! Both sides are read with their journals (`DirectRunNotFinished` and the other refusals of [`super::load_records`]).
//! Then every line of both sides, paired or not, must be a whole raw record of the direct method
//! ([`feynkit_renorm::whole_record`]) of the model's index model (`ForeignIndexModel`), before anything is cut out of a
//! line or compared: two lines with the same bytes are equal only as records, and a value that is not there is never taken
//! from another field. Contracted records are refused by name (`ContractedRecord`). A graph on one side only is
//! `unpaired`. The builds of both sides are reported; they may differ.
//!
//! A NEW FIELD: a build may write a top-level field an older one does not know. Such a field is left out of the
//! comparison only if the caller names it ([`Inputs::new_fields`]) and it is one of [`NEW_FIELDS`]
//! (`NewFieldNotOnTheList`), only of the `own` side, only between different builds (`NewFieldOfOneBuild`: a field that one
//! build writes in one record and not in the other is a difference), and only if no record of the reference has it
//! (`NewFieldOfBothSides`); a named field that no record has is refused (`NewFieldNowhere`). The document says in how many
//! records it stood and with which values. Every field not named is compared.
//!
//! The document also names every graph whose status is not `ok` on both sides (`not_ok`), and every graph of which one
//! side has a key `(r, k)` the other has not (`keys_on_one_side`); `account` counts, of the graphs with equal values and
//! another account, in how many each field differs. Exit 0: every graph paired, equal by bytes or by value, and `ok` on
//! both sides (two equal refusals are equal records and no value); 1: otherwise; 2: an error.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write as _;
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::direct_completion::RecordsScheme;
use feynkit_renorm::whole_record::{KEY_LISTS, VALUE_LISTS, admit_raw, whole_record};
use gammalooprs::model::Model;
use gammalooprs::uv::UVgenerationSettings;
use serde_json::{Map, Value, json};

use super::{Verdict, load_files, load_model, parse_value, records_files, values_equal_explained};
use crate::commands::replay_bytes::{lines_by_id, normalized};

/// The schema of the document.
pub const SCHEMA: &str = "gammaloop.compare_records.same_graph/2";
/// The top-level fields a newer build may write that an older one does not know ([`Inputs::new_fields`]).
pub const NEW_FIELDS: [&str; 1] = ["open_contractions"];
/// The fields of an entry of a list of values that hold a value's text.
const VALUE_TEXTS: [&str; 2] = ["value", "value_symbolic_colour"];

/// Every result a graph can have; the document counts each, a zero too.
const RESULTS: [&str; 6] = ["equal_bytes", "equal_by_value", "equal_values_other_account", "undecided", "different", "unpaired"];
/// The fields of a record that tell how the text of its final keys came about.
const RECORD_ACCOUNT: [&str; 4] = ["key_terms", "removed_by_exact_reduction", "exact_reduction", "coloured_elements_clean"];
/// The fields of an element that tell how its values were reached: its degree, its flags, what was removed or kept apart.
const ELEMENT_ACCOUNT: [&str; 6] = [
    "dod",
    "checks",
    "checks_before_mass_identification",
    "retained_constant_groups",
    "removed_by_exact_reduction",
    "removed_by_exact_reduction_before_mass_identification",
];

/// The inputs of [`compare_same_graphs`].
#[derive(Clone, Debug)]
pub struct Inputs {
    /// The records of one run (a records file, or a directory of them).
    pub reference: PathBuf,
    /// The records of the other run.
    pub own: PathBuf,
    /// The model both were made with.
    pub model: PathBuf,
    /// The planned graphs: a file with one id in each line, none twice.
    pub planned: PathBuf,
    /// The commit of the tool, checked against the build's.
    pub tool_commit: String,
    /// Top-level fields that the build of `own` writes and that of `reference` does not know.
    pub new_fields: Vec<String>,
}

/// The document and the verdict.
#[derive(Clone, Debug)]
pub struct Outcome {
    pub document: Value,
    /// Every graph paired, equal by bytes or by value, and `ok` on both sides.
    pub pass: bool,
}

/// The planned graphs ([`Inputs::planned`]) and the sha256 of the list.
fn planned_graphs(path: &Path) -> Result<(BTreeSet<String>, String)> {
    let text = std::fs::read_to_string(path).wrap_err_with(|| format!("the list of the planned graphs {}", path.display()))?;
    let (lines, ids) = (text.lines().count(), text.lines().map(str::to_owned).collect::<BTreeSet<String>>());
    if ids.is_empty() || ids.len() != lines || ids.iter().any(|id| id.is_empty() || id.trim() != id) {
        return Err(eyre!("PlannedListMalformed: {}: {lines} lines, {} different ids; one id in each line, none twice", path.display(), ids.len()));
    }
    Ok((ids, feynkit_renorm::group_graphs::sha256_hex(text.as_bytes())))
}

/// Refuses two sides whose graphs together are not exactly the planned ones.
fn exactly_the_planned(planned: &BTreeSet<String>, found: &BTreeSet<&String>) -> Result<()> {
    let absent: Vec<&String> = planned.iter().filter(|id| !found.contains(id)).collect();
    let not_planned: Vec<&&String> = found.iter().filter(|id| !planned.contains(**id)).collect();
    if absent.is_empty() && not_planned.is_empty() {
        return Ok(());
    }
    Err(eyre!(
        "NotThePlannedGraphs: {} planned graphs on neither side {:?}, {} graphs that are not planned {:?} (the first five of each)",
        absent.len(),
        &absent[..absent.len().min(5)],
        not_planned.len(),
        &not_planned[..not_planned.len().min(5)]
    ))
}

/// The record's line of every graph of a side, its files complete (their journals), of the direct method, each graph
/// once.
pub(super) fn lines_of(side: &str, path: &Path) -> Result<BTreeMap<String, String>> {
    let files = records_files(path)?;
    load_files(&files, RecordsScheme::Direct).wrap_err_with(|| format!("the {side} records"))?;
    let mut out = BTreeMap::new();
    for file in &files {
        for (id, line) in lines_by_id(file)? {
            if out.insert(id.clone(), line).is_some() {
                return Err(eyre!("the {side} records hold graph {id} twice"));
            }
        }
    }
    Ok(out)
}

/// Cuts the top-level field `name` with its value out of a record's line, every other byte kept: `(the line, the value's
/// text)`, or `None` where the record has no such field.
fn cut_field(line: &str, name: &str) -> Result<Option<(String, String)>> {
    let key = format!("{}:", Value::from(name));
    let bytes = line.as_bytes();
    let (mut depth, mut in_string, mut escaped) = (0usize, false, false);
    // the comma before the field, the field, its value
    let (mut comma, mut field) = (None, None);
    for (i, &c) in bytes.iter().enumerate() {
        if in_string {
            match c {
                _ if escaped => escaped = false,
                b'\\' => escaped = true,
                b'"' => in_string = false,
                _ => {}
            }
            continue;
        }
        if depth == 1 && matches!(c, b',' | b'}') {
            if let Some(start) = field {
                let value = line[start + key.len()..i].to_owned();
                // with the comma behind it, or as the last field with the one before it
                let (from, to) = match (c, comma) {
                    (b',', _) => (start, i + 1),
                    (_, Some(before)) => (before, i),
                    (_, None) => (start, i),
                };
                return Ok(Some((format!("{}{}", &line[..from], &line[to..]), value)));
            }
            comma = Some(i);
        }
        match c {
            b'"' => {
                if depth == 1 && field.is_none() && line[i..].starts_with(&key) {
                    field = Some(i);
                }
                in_string = true;
            }
            b'{' | b'[' => depth += 1,
            b'}' | b']' => depth = depth.checked_sub(1).ok_or_else(|| eyre!("a line that is not JSON"))?,
            _ => {}
        }
    }
    Ok(None)
}

/// Takes the fields `names` out of the records of `own` ([`Inputs::new_fields`]). For each: the number of records it stood
/// in, and its values with their numbers of records.
fn cut_new_fields(names: &[String], reference: &BTreeMap<String, String>, own: &mut BTreeMap<String, String>) -> Result<Value> {
    if let Some(name) = names.iter().find(|n| !NEW_FIELDS.contains(&n.as_str())) {
        return Err(eyre!("NewFieldNotOnTheList: {name}: only {NEW_FIELDS:?} can be left out"));
    }
    let builds = |lines: &BTreeMap<String, String>| -> Result<BTreeSet<String>> {
        let build = |(id, line): (&String, &String)| -> Result<String> {
            let record: Value = serde_json::from_str(line)?;
            record["gammaloop_id"].as_str().map(str::to_owned).ok_or_else(|| eyre!("the record {id} names no build (gammaloop_id)"))
        };
        lines.iter().map(build).collect()
    };
    if !names.is_empty() {
        let (theirs, ours) = (builds(reference)?, builds(&*own)?);
        if let Some(build) = theirs.intersection(&ours).next() {
            return Err(eyre!("NewFieldOfOneBuild: the build {build} made records of both sides: {names:?} is compared"));
        }
    }
    let mut told = Map::new();
    for name in names {
        for (id, line) in reference {
            if cut_field(line, name)?.is_some() {
                return Err(eyre!("NewFieldOfBothSides: {name} stands in the reference record {id}: it is compared"));
            }
        }
        let mut values: BTreeMap<String, usize> = BTreeMap::new();
        for line in own.values_mut() {
            if let Some((rest, value)) = cut_field(line, name)? {
                *line = rest;
                *values.entry(value).or_default() += 1;
            }
        }
        if values.is_empty() {
            return Err(eyre!("NewFieldNowhere: no own record has the field {name}"));
        }
        told.insert(name.clone(), json!({"graphs": values.values().sum::<usize>(), "values": values}));
    }
    Ok(Value::Object(told))
}

/// The keys `(r, k)` that one record of a graph has and the other has not, by list; nothing where both have the same.
fn keys_on_one_side(id: &str, a: &Value, b: &Value) -> Vec<Value> {
    let of = |record: &Value, list: &str| -> BTreeSet<String> {
        record[list].as_array().into_iter().flatten().map(|e| format!("({}, {})", e["r"], e["k"])).collect()
    };
    let mut out = Vec::new();
    for list in KEY_LISTS {
        let (a, b) = (of(a, list), of(b, list));
        if a != b {
            out.push(json!({"id": id, "list": list, "reference_only": a.difference(&b).collect::<Vec<_>>(), "own_only": b.difference(&a).collect::<Vec<_>>()}));
        }
    }
    out
}

/// The names of the fields in which two objects differ (a field of one side only included), but for `skip`.
fn differing_fields(a: &Map<String, Value>, b: &Map<String, Value>, skip: &[&str]) -> Vec<String> {
    let names: BTreeSet<&String> = a.keys().chain(b.keys()).collect();
    names.into_iter().filter(|n| !skip.contains(&n.as_str()) && a.get(*n) != b.get(*n)).cloned().collect()
}

/// Takes the build and the clock out of a record: `(gammaloop_id, whether the clock was there)`, `None` where the record
/// has no exact reduction at all.
fn without_build_and_clock(record: &mut Map<String, Value>) -> (Value, Option<bool>) {
    let build = record.remove("gammaloop_id").unwrap_or(Value::Null);
    let reduction = record.get_mut("exact_reduction").and_then(Value::as_object_mut);
    (build, reduction.map(|e| e.remove("seconds").is_some()))
}

/// What the comparison of two records of a graph finds.
#[derive(Default)]
struct Found {
    /// The values written differently and equal, with the rule that decided.
    by_value: Vec<Value>,
    /// The final keys written differently, and the fields of the account that differ.
    account: Vec<String>,
    undecided: Vec<String>,
    differences: Vec<String>,
}

type ValuesEqual<'a> = &'a dyn Fn(&str, &str) -> Result<(Verdict, Option<Value>)>;

impl Found {
    fn text(&mut self, at: String, a: &Value, b: &Value, equal: ValuesEqual) {
        let (Some(a), Some(b)) = (a.as_str(), b.as_str()) else {
            return self.differences.push(format!("{at}: not a text on both sides"));
        };
        match equal(a, b) {
            Err(e) => self.undecided.push(format!("{at}: {e:#}")),
            Ok((Verdict::Different, Some(d))) if d.get("refused").is_some() => {
                self.undecided.push(format!("{at}: the exact reduction refuses: {}", d["refused"]));
            }
            Ok((Verdict::Different, d)) => self.differences.push(format!("{at}: another value ({})", d.unwrap_or(Value::Null))),
            Ok((rule, d)) => {
                let mut entry = json!({"at": at, "rule": rule.as_str()});
                if let Some(d) = d {
                    entry["exact_reduction"] = d;
                }
                self.by_value.push(entry);
            }
        }
    }

    fn values(&mut self, at: &str, a: &Value, b: &Value, equal: ValuesEqual) {
        let (Some(x), Some(y)) = (a.as_array(), b.as_array()) else {
            if a != b {
                self.differences.push(format!("{at}: a list on one side only"));
            }
            return;
        };
        // each place once ([`whole_record`])
        let by_place = |l: &[Value]| -> BTreeMap<String, Value> { l.iter().map(|v| (format!("({}, {})", v["r"], v["k"]), v.clone())).collect() };
        let (x, y) = (by_place(x), by_place(y));
        // an entry that is not there is a zero there, with the same place and the same texts
        let nothing = |v: &Value| {
            let mut v = v.clone();
            for (f, text) in v.as_object_mut().into_iter().flatten() {
                if VALUE_TEXTS.contains(&f.as_str()) {
                    *text = json!("0");
                }
            }
            v
        };
        let places: BTreeSet<&String> = x.keys().chain(y.keys()).collect();
        for place in places {
            let one_side = x.contains_key(place) != y.contains_key(place);
            let (at, x, y) = match (x.get(place), y.get(place)) {
                (Some(x), Some(y)) if x == y => continue,
                (Some(x), Some(y)) => (format!("{at} {place}"), x.clone(), y.clone()),
                (Some(x), None) => (format!("{at} {place}, of the reference only,"), x.clone(), nothing(x)),
                (None, Some(y)) => (format!("{at} {place}, of own only,"), nothing(y), y.clone()),
                (None, None) => continue,
            };
            let (Some(x), Some(y)) = (x.as_object(), y.as_object()) else {
                self.differences.push(format!("{at}: not an object"));
                continue;
            };
            // of an entry of one side only every value is named, one that is written as 0 too
            let fields: Vec<String> = if one_side { x.keys().filter(|f| VALUE_TEXTS.contains(&f.as_str())).cloned().collect() } else { differing_fields(x, y, &[]) };
            for f in fields {
                match (x.get(&f), y.get(&f)) {
                    (Some(a), Some(b)) if VALUE_TEXTS.contains(&f.as_str()) => self.text(format!("{at} {f}"), a, b, equal),
                    _ => self.differences.push(format!("{at}: {f}")),
                }
            }
        }
    }

    fn elements(&mut self, a: &Value, b: &Value, equal: ValuesEqual) {
        let (Some(x), Some(y)) = (a.as_array(), b.as_array()) else {
            if a != b {
                self.differences.push("elements: a list on one side only".into());
            }
            return;
        };
        if x.len() != y.len() {
            return self.differences.push(format!("elements: {} and {}", x.len(), y.len()));
        }
        for (i, (x, y)) in x.iter().zip(y).enumerate().filter(|(_, (x, y))| x != y) {
            let (Some(x), Some(y)) = (x.as_object(), y.as_object()) else {
                self.differences.push(format!("elements[{i}]: not an object"));
                continue;
            };
            for f in differing_fields(x, y, &[]) {
                match (x.get(&f), y.get(&f)) {
                    (Some(a), Some(b)) if VALUE_LISTS.contains(&f.as_str()) => {
                        self.values(&format!("elements[{i}].{f}"), a, b, equal);
                    }
                    _ if ELEMENT_ACCOUNT.contains(&f.as_str()) => self.account.push(format!("elements[{i}].{f}")),
                    _ => self.differences.push(format!("elements[{i}].{f}")),
                }
            }
        }
    }
}

/// A record's line as an object ([`whole_record`]).
fn record_of(line: &str) -> Result<Map<String, Value>> {
    match whole_record(line).map_err(|refusal| eyre!(refusal))? {
        Value::Object(record) => Ok(record),
        other => Err(eyre!("NotAnObject: {other}")),
    }
}

/// Two lines of one graph, `equal` deciding on two values that are written differently.
fn compare_lines_with(id: &str, reference: &str, own: &str, equal: ValuesEqual) -> Result<Value> {
    let read = |side: &str, line: &str| record_of(line).wrap_err_with(|| format!("the {side} record"));
    let (mut a, mut b) = (read("reference", reference)?, read("own", own)?);
    let same_bytes = normalized(reference)? == normalized(own)?;
    let ((build_a, clock_a), (build_b, clock_b)) = (without_build_and_clock(&mut a), without_build_and_clock(&mut b));
    let mut found = Found::default();
    let result = if same_bytes {
        "equal_bytes"
    } else {
        for f in differing_fields(&a, &b, &["elements"]) {
            if KEY_LISTS.contains(&f.as_str()) {
                let of = |r: &Map<String, Value>| r.get(&f).cloned().unwrap_or(Value::Null);
                found.values(&f, &of(&a), &of(&b), equal);
                found.account.push(f);
            } else if RECORD_ACCOUNT.contains(&f.as_str()) {
                found.account.push(f);
            } else {
                found.differences.push(f);
            }
        }
        if clock_a.zip(clock_b).is_some_and(|(a, b)| a != b) {
            found.differences.push("exact_reduction.seconds: on one side only".into());
        }
        found.elements(a.get("elements").unwrap_or(&Value::Null), b.get("elements").unwrap_or(&Value::Null), equal);
        if found.differences.is_empty() && found.undecided.is_empty() && found.by_value.is_empty() && found.account.is_empty() {
            found.differences.push("the text of the lines, in no field".into());
        }
        match (found.differences.is_empty(), found.undecided.is_empty(), found.account.is_empty()) {
            (false, _, _) => "different",
            (true, false, _) => "undecided",
            (true, true, false) => "equal_values_other_account",
            (true, true, true) => "equal_by_value",
        }
    };
    Ok(json!({"id": id, "result": result, "status": a.get("status"), "builds": [build_a, build_b],
        "by_value": found.by_value, "account": found.account, "undecided": found.undecided, "differences": found.differences}))
}

/// Two lines of one graph ([`compare_same_graphs`]), the values compared under the settings the record states.
pub(super) fn compare_lines(model: &Model, id: &str, reference: &str, own: &str) -> Result<Value> {
    let settings = std::cell::OnceCell::<Result<UVgenerationSettings, String>>::new();
    compare_lines_with(id, reference, own, &|a, b| {
        let settings = settings
            .get_or_init(|| {
                let record: Value = serde_json::from_str(reference).map_err(|e| e.to_string())?;
                crate::commands::contract_networks::erasure::direct_settings_of(&record)
            })
            .as_ref()
            .map_err(|e| eyre!("{e}"))?;
        // its detail calls the first value new and the second old
        values_equal_explained(settings, model, &parse_value(b)?, &parse_value(a)?)
    })
}

/// Admits a line of a side: a whole raw record of the direct method, stamped with `index`, the fingerprint of the model's
/// index-model block. It may hold its occurrence labels (`UFO::lab`): they are compared as part of the value.
fn admit(index: Option<&str>, line: &str) -> Result<()> {
    let record = Value::Object(record_of(line)?);
    let sha256 = admit_raw(&record).map_err(|refusal| eyre!(refusal))?;
    if index != Some(sha256.as_str()) {
        return Err(eyre!("ForeignIndexModel: the raw record {} is of the index model {sha256}, the model's block is {index:?}", record["id"]));
    }
    Ok(())
}

/// The comparison (module documentation).
///
/// # Errors
///
/// The tool commit, the model, a load, a line that is not admitted ([`admit`]), graphs that are not the planned ones, a
/// new field that may not be left out.
pub fn compare_same_graphs(inputs: &Inputs) -> Result<Outcome> {
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(&inputs.tool_commit).map_err(|e| eyre!(e))?;
    let model = load_model(&inputs.model)?;
    let (planned, planned_sha256) = planned_graphs(&inputs.planned)?;
    let (reference, mut own) = (lines_of("reference", &inputs.reference)?, lines_of("own", &inputs.own)?);
    let index = gammalooprs::uv::multiplet_guard::index_model_fingerprint(&model);
    for (side, lines) in [("reference", &reference), ("own", &own)] {
        for (id, line) in lines {
            admit(index.as_deref(), line).wrap_err_with(|| format!("the {side} records: graph {id}"))?;
        }
    }
    exactly_the_planned(&planned, &reference.keys().chain(own.keys()).collect())?;
    let new_fields = cut_new_fields(&inputs.new_fields, &reference, &mut own)?;
    let ids: BTreeSet<&String> = reference.keys().chain(own.keys()).collect();
    let mut counts: BTreeMap<String, usize> = RESULTS.iter().map(|r| ((*r).to_owned(), 0)).collect();
    let (mut graphs, mut not_ok, mut one_side) = (Vec::with_capacity(ids.len()), Vec::new(), Vec::new());
    for id in ids {
        let record = |line: Option<&String>| line.map_or(Ok(Value::Null), |l| serde_json::from_str::<Value>(l));
        let (a, b) = (record(reference.get(id))?, record(own.get(id))?);
        if [&a, &b].iter().any(|r| r["status"] != "ok") {
            not_ok.push(json!({"id": id, "reference": a["status"], "own": b["status"]}));
        }
        one_side.extend(keys_on_one_side(id, &a, &b));
        let entry = match (reference.get(id), own.get(id)) {
            (Some(a), Some(b)) => compare_lines(&model, id, a, b).wrap_err_with(|| format!("graph {id}"))?,
            (a, _) => json!({"id": id, "result": "unpaired", "side": if a.is_some() { "reference" } else { "own" }}),
        };
        *counts.entry(entry["result"].as_str().unwrap_or_default().to_owned()).or_default() += 1;
        graphs.push(entry);
    }
    let equal: usize = ["equal_bytes", "equal_by_value"].iter().filter_map(|r| counts.get(*r)).sum();
    let pass = !graphs.is_empty() && equal == graphs.len() && not_ok.is_empty();
    // in how many graphs with equal values each field of the account differs, the elements' numbers left out
    let mut account: BTreeMap<String, usize> = BTreeMap::new();
    for g in graphs.iter().filter(|g| g["result"] == "equal_values_other_account") {
        let fields = g["account"].as_array().into_iter().flatten().filter_map(Value::as_str);
        let fields: BTreeSet<String> = fields.map(|f| f.split_once("].").map_or_else(|| f.to_owned(), |(_, f)| format!("elements.{f}"))).collect();
        for f in fields {
            *account.entry(f).or_default() += 1;
        }
    }
    Ok(Outcome {
        document: json!({
            "schema": SCHEMA,
            "tool_commit": tool_commit,
            "model_sha256": feynkit_renorm::group_graphs::sha256_hex(&std::fs::read(&inputs.model)?),
            "planned": {"sha256": planned_sha256, "graphs": planned.len()},
            "pass": pass,
            "compared": graphs.len(),
            "counts": counts,
            "account": account,
            "new_fields": new_fields,
            "not_ok": not_ok,
            "keys_on_one_side": one_side,
            "graphs": graphs,
        }),
        pass,
    })
}

/// [`compare_same_graphs`], its document written to the new file `out`.
///
/// # Errors
///
/// Those of the comparison; `out` is there already (`OutputExists`, before anything is read): neither an input nor the
/// document of an earlier call is written over.
pub fn compare_into(inputs: &Inputs, out: &Path) -> Result<Outcome> {
    if out.symlink_metadata().is_ok() {
        return Err(eyre!("OutputExists: {}", out.display()));
    }
    let outcome = compare_same_graphs(inputs)?;
    let text = serde_json::to_string_pretty(&outcome.document)? + "\n";
    let mut file = std::fs::File::create_new(out).wrap_err_with(|| format!("the new file {}", out.display()))?;
    file.write_all(text.as_bytes()).wrap_err_with(|| format!("writing {}", out.display()))?;
    Ok(outcome)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A record whose element holds the two texts.
    fn line(clock: Option<f64>, key: &str, value: &str, symbolic: &str) -> String {
        let mut r = json!({"schema": "s", "gammaloop_id": "ab12", "id": "g", "status": "ok",
            "checks": {"float": false}, "exact_reduction": {"groups_tested": 1},
            "keys": [{"r": 0, "k": 1, "value": key}],
            "elements": [{"support": [1, 2], "dod": 2, "loops": 1, "value_before_mass_identification": null,
                "value": [{"r": 0, "k": 1, "value": value, "value_symbolic_colour": symbolic}]}]});
        if let Some(c) = clock {
            r["exact_reduction"]["seconds"] = json!(c);
        }
        r.to_string()
    }

    /// Texts are equal when they are the same up to the case of their letters; `?` cannot be compared, and `!` is
    /// refused by the exact reduction.
    fn stub(a: &str, b: &str) -> Result<(Verdict, Option<Value>)> {
        match (a, b) {
            ("?", _) | (_, "?") => Err(eyre!("not a value")),
            ("!", _) | (_, "!") => Ok((Verdict::Different, Some(json!({"refused": "open line"})))),
            _ if a.eq_ignore_ascii_case(b) => Ok((Verdict::SummedLabels, None)),
            _ => Ok((Verdict::Different, None)),
        }
    }

    fn result(a: &str, b: &str) -> (String, Value) {
        let v = compare_lines_with("g", a, b, &stub).unwrap();
        (v["result"].as_str().unwrap().to_owned(), v)
    }

    #[test]
    fn a_field_is_cut_with_its_comma_and_every_other_byte_stays() {
        let cut = |line: &str| cut_field(line, "n").unwrap();
        for (line, rest, value) in [
            (r#"{"a":1,"n":{"x":[1,2],"n":3},"z":"n"}"#, r#"{"a":1,"z":"n"}"#, r#"{"x":[1,2],"n":3}"#),
            (r#"{"n":"},{\"n\":","z":2}"#, r#"{"z":2}"#, r#""},{\"n\":""#),
            (r#"{"a":[{"n":1}],"b":"\\","n":7}"#, r#"{"a":[{"n":1}],"b":"\\"}"#, "7"),
            (r#"{"n":null}"#, "{}", "null"),
        ] {
            assert_eq!(cut(line), Some((rest.to_owned(), value.to_owned())), "{line}");
            // the same as taking the field out of the object
            let mut v: Value = serde_json::from_str(line).unwrap();
            let taken = v.as_object_mut().unwrap().remove("n").unwrap();
            assert_eq!((serde_json::from_str::<Value>(rest).unwrap(), serde_json::from_str::<Value>(value).unwrap()), (v, taken));
        }
        for line in [r#"{"a":{"n":1},"b":"\"n\":1"}"#, r#"{"nn":1}"#, "{}"] {
            assert_eq!(cut(line), None, "{line}");
        }
    }

    #[test]
    fn the_clock_and_the_build_are_no_difference() {
        let a = line(Some(0.25), "x", "y", "z");
        let b = line(Some(7.5), "x", "y", "z").replace("ab12", "cd34");
        let (r, v) = result(&a, &b);
        assert_eq!((r.as_str(), &v["builds"]), ("equal_bytes", &json!(["ab12", "cd34"])));
        assert_eq!(result(&line(None, "x", "y", "z"), &line(None, "x", "y", "z")).0, "equal_bytes");
        // a clock on one side only is a difference and is named
        let (r, v) = result(&a, &line(None, "x", "y", "z"));
        assert_eq!(r, "different");
        assert!(v["differences"].to_string().contains("exact_reduction.seconds"), "{v}");
    }

    #[test]
    fn a_value_of_an_element_may_be_written_differently_and_is_named() {
        let a = line(None, "x", "y", "z");
        let (r, v) = result(&a, &line(None, "x", "Y", "Z"));
        assert_eq!(r, "equal_by_value");
        let at: Vec<&str> = v["by_value"].as_array().unwrap().iter().map(|e| e["at"].as_str().unwrap()).collect();
        assert_eq!(at, ["elements[0].value (0, 1) value", "elements[0].value (0, 1) value_symbolic_colour"]);
        assert_eq!(v["by_value"][0]["rule"], "equal_up_to_summed_labels");
    }

    #[test]
    fn another_value_is_different_and_what_cannot_be_compared_is_undecided() {
        let a = line(None, "x", "y", "z");
        assert_eq!(result(&a, &line(None, "x", "w", "z")).0, "different");
        assert_eq!(result(&a, &line(None, "x", "?", "z")).0, "undecided");
        assert_eq!(result(&a, &line(None, "x", "!", "z")).0, "undecided");
        // a difference beside it wins
        assert_eq!(result(&a, &line(None, "x", "?", "w")).0, "different");
    }

    /// Equal values with another text of a final key, another degree or another flag have a result of their own.
    #[test]
    fn a_final_key_written_differently_and_the_account_are_named() {
        let a = line(Some(1.0), "x", "y", "z");
        let (r, v) = result(&a, &line(Some(1.0), "X", "y", "z"));
        assert_eq!((r.as_str(), &v["account"], &v["by_value"][0]["at"]), ("equal_values_other_account", &json!(["keys"]), &json!("keys (0, 1) value")));
        let (r, v) = result(&a, &line(Some(1.0), "w", "y", "z"));
        assert_eq!((r.as_str(), v["differences"].as_array().unwrap().len()), ("different", 1), "{v}");
        let (r, v) = result(&a, &a.replacen("\"dod\":2", "\"dod\":1", 1));
        assert_eq!((r.as_str(), &v["account"]), ("equal_values_other_account", &json!(["elements[0].dod"])));
        // an exact reduction on one side only, with its clock
        let mut none: Value = serde_json::from_str(&a).unwrap();
        none["exact_reduction"] = Value::Null;
        let (r, v) = result(&a, &none.to_string());
        assert_eq!((r.as_str(), &v["account"]), ("equal_values_other_account", &json!(["exact_reduction"])));
        // another degree excuses no other value
        let (r, _) = result(&a, &line(Some(1.0), "x", "w", "z").replacen("\"dod\":2", "\"dod\":1", 1));
        assert_eq!(r, "different");
    }

    /// An entry of one side only is compared with zero.
    #[test]
    fn an_entry_of_one_side_only_must_be_zero() {
        let a = line(None, "x", "y", "z");
        for (value, wanted) in [("0", "equal_by_value"), ("w", "different"), ("?", "undecided")] {
            for (list, list_wanted) in [("elements", wanted), ("keys", if wanted == "equal_by_value" { "equal_values_other_account" } else { wanted })] {
                let mut more: Value = serde_json::from_str(&a).unwrap();
                let entries = if list == "keys" { &mut more["keys"] } else { &mut more["elements"][0]["value"] };
                entries.as_array_mut().unwrap().push(json!({"r": 0, "k": 3, "value": value}));
                let more = more.to_string();
                assert_eq!(result(&a, &more).0, list_wanted, "{list} {value}");
                assert_eq!(result(&more, &a).0, list_wanted, "{list} {value}");
            }
        }
        // a list that is not there is no list of zeros
        let none = a.replacen("\"value_before_mass_identification\":null", "\"value_before_mass_identification\":[]", 1);
        assert_eq!(result(&a, &none).0, "different");
    }

    /// A value that is not there is refused, and never made up from the text beside it; a repeated name too, and a member
    /// nobody knows. It is refused on one side, and also where the same bytes stand on both.
    #[test]
    fn a_record_that_is_not_whole_is_refused() {
        let a = line(None, "x", "y", "z");
        let refusal = |own: &str| {
            let of = |reference: &str| format!("{:#}", compare_lines_with("g", reference, own, &stub).expect_err("refused"));
            assert!(of(own).starts_with("the reference record: "), "the same bad record on both sides");
            of(&a)
        };
        let display_only = json!({"r": 0, "k": 3, "value_symbolic_colour": "0"});
        for (at, entry) in [
            ("/keys", display_only.clone()),
            ("/keys", json!({"r": 0, "k": 3})),
            ("/elements/0/value", display_only),
            ("/elements/0/value", json!({"r": 0, "k": 3, "value": 0})),
            ("/elements/0/value", json!({"k": 3, "value": "0"})),
        ] {
            let mut own: Value = serde_json::from_str(&a).unwrap();
            own.pointer_mut(at).unwrap().as_array_mut().unwrap().push(entry.clone());
            assert!(refusal(&own.to_string()).contains("the own record: EntryWithoutValue"), "{at} {entry}");
        }
        for (name, entry) in [("UnknownMember", json!({"r": 0, "k": 3, "value": "0", "more": 1})), ("EntryTwice", json!({"r": 0, "k": 1, "value": "0"}))] {
            for at in ["/keys", "/elements/0/value"] {
                let mut own: Value = serde_json::from_str(&a).unwrap();
                own.pointer_mut(at).unwrap().as_array_mut().unwrap().push(entry.clone());
                assert!(refusal(&own.to_string()).contains(&format!("the own record: {name}")), "{at} {entry}");
            }
        }
        // the second of two names would hide the first
        for (one, two) in [("\"dod\":2", "\"dod\":1,\"dod\":2"), ("\"value\":\"x\"", "\"value\":\"w\",\"value\":\"x\"")] {
            assert!(a.contains(one));
            let refused = refusal(&a.replacen(one, two, 1));
            assert!(refused.contains("the own record: duplicate_member"), "{refused}");
        }
    }

    #[test]
    fn every_other_field_must_stand_as_it_is() {
        let a = line(None, "x", "y", "z");
        for (from, to, named) in [
            ("\"loops\":1", "\"loops\":2", "elements[0].loops"),
            ("\"float\":false", "\"float\":true", "checks"),
            ("\"k\":1,\"r\":0,\"value\":\"y\"", "\"k\":2,\"r\":0,\"value\":\"y\"", "elements[0].value (0, 2), of own only, value: another value"),
            ("\"value_before_mass_identification\":null", "\"value_before_mass_identification\":[]", "elements[0].value_before_mass_identification"),
        ] {
            assert!(a.contains(from), "{from} in {a}");
            let (r, v) = result(&a, &a.replacen(from, to, 1));
            assert_eq!(r, "different", "{named}");
            assert!(v["differences"].to_string().contains(named), "{named}: {v}");
        }
        // an element more
        let mut more: Value = serde_json::from_str(&a).unwrap();
        let e = more["elements"][0].clone();
        more["elements"].as_array_mut().unwrap().push(e);
        assert_eq!(result(&a, &more.to_string()).1["differences"], json!(["elements: 1 and 2"]));
    }
}
