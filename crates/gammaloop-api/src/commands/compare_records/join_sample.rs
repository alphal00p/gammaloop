//! One graph of the join's sample (`feynkit_renorm::campaign_join::sample`): its direct record of campaign A against
//! the record of the same graph computed on the final model, by value.
//!
//! - Both records must be complete: `status` `ok`, and a constant that a sum of records would admit
//!   ([`admit_constant`]). A refused record has no keys, and one that is `incomplete` lacks its constant; two empty lists
//!   of keys are not equal values there: such a pair is undecided.
//! - A record of another shape than the engine writes is an error, also if both sides have it ([`check_shape`],
//!   [`open_contractions`]): what both lack would be compared by nobody. A constant that excludes a key does so here too
//!   ([`admit_graph_keys`]).
//! - A retained group names the graph of its record, by another ID on each side: the name must be that of its own record,
//!   and the group is compared without it.
//! - Every list of keys (the graph's and each element's, before and after the identification of the masses, and the
//!   coloured values) is compared by value ([`super::compare_keys`]: at last the exact reduction, which decides).
//!   A key that one side lacks counts as zero there, so a zero that only one engine run recognised is equal.
//! - Everything else in the record must be the same data, apart from what names the graph, the model file, the engine or
//!   the clock. The engine is the join's check (e): the comparison states the one commit of each side.
//! - The inputs are held against the document of the computation ([`Computation`]), which was written before and after the
//!   engine's calls: the list of the pairs, every graph file, the final model, the engine and every records file on the
//!   final model. The records on that model state its index block. Each digest is of the bytes that are used here.
//! - One counter may differ, and then the pair is not called equal but `equal_other_count`: the harmless open
//!   contractions ([`HARMLESS`]). Everything else above holds for such a pair too, and the document lists it.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::campaign_join::computation::{Computation, graph_files, read_pairs};
use feynkit_renorm::campaign_join::sample::{
    ComparedPair, HARMLESS, OtherCount, PairOutcome, SAMPLE_COMPARISON_FORMAT, SampleComparison,
};
use feynkit_renorm::direct_admission::{DirectCertificate, admit_constant, admit_graph_keys};
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::records_read::is_direct_record;
use gammalooprs::model::Model;
use gammalooprs::uv::UVgenerationSettings;
use serde_json::{Value, json};

use super::{LoadedRecords, compare_keys, load_records, record_keys};
use crate::commands::contract_networks::erasure::direct_settings_of;

/// The lists of keys of a record and of each of its elements.
const RECORD_LISTS: [&str; 2] = ["keys", "keys_before_mass_identification"];
const ELEMENT_LISTS: [&str; 2] = ["value", "value_before_mass_identification"];
/// The coloured value a key can have beside its value.
const COLOURED: &str = "value_symbolic_colour";
/// What names the graph (its ID holds the model's digest), the model file or the engine, or follows from the keys
/// (`key_terms`).
const NOT_COMPARED: [&str; 4] = ["id", "index_model", "gammaloop_id", "key_terms"];

/// The groups that a constant retains, of a record and of each of its elements that has any, and the member that names the
/// graph.
const RETAINED: &str = "retained_constant_groups";
const GRAPH: &str = "graph";

/// The counts of the contractions that the engine left open, `finished` and `harmless`: whole numbers, both there and
/// nothing beside them. `None`: a record without the block (the engine left none open).
fn open_contractions(record: &Value) -> Result<Option<[u64; 2]>> {
    let Some(block) = record.get("open_contractions") else { return Ok(None) };
    let count = |name: &str| block.get(name).and_then(Value::as_u64);
    match (block.as_object().map(serde_json::Map::len), count("finished"), count("harmless")) {
        (Some(2), Some(finished), Some(harmless)) => Ok(Some([finished, harmless])),
        _ => Err(eyre!("the record {}: open_contractions is {block}, not the numbers finished and harmless", record["id"])),
    }
}

/// The counter [`HARMLESS`] of both records, if both have it and the two differ.
fn other_count(a: &Value, b: &Value) -> Result<Option<[u64; 2]>> {
    Ok(match (open_contractions(a)?, open_contractions(b)?) {
        (Some([_, x]), Some([_, y])) if x != y => Some([x, y]),
        _ => None,
    })
}

/// Checks the lists of keys of a record as the engine writes them: the graph's own and those of an element that a
/// prescription subtracts are lists; an element without one (`null`, `Unsubtracted`) has `null`; and a list before the
/// identification of the masses can be `null`. None is left out, and no prescription. Every retained group names this
/// record; an element without the check of its groups has no such list.
fn check_shape(record: &Value) -> Result<()> {
    let groups = |holder: &Value, can_be_missing: bool| match holder.get(RETAINED) {
        Some(Value::Array(groups)) => match groups.iter().find(|g| g.get(GRAPH) != Some(&record["id"])) {
            Some(g) => Err(eyre!("the record {}: {RETAINED} has a group of the graph {:?}", record["id"], g.get(GRAPH))),
            None => Ok(()),
        },
        None if can_be_missing => Ok(()),
        other => Err(eyre!("the record {}: {RETAINED} is {other:?}, not a list of groups", record["id"])),
    };
    groups(record, false)?;
    let list = |holder: &Value, key: &str, can_be_null: bool| match holder.get(key) {
        Some(Value::Array(_)) => Ok(()),
        Some(Value::Null) if can_be_null => Ok(()),
        other => Err(eyre!("the record {}: {key} is {other:?}, not a list of keys", record["id"])),
    };
    let [keys, keys_before] = RECORD_LISTS;
    list(record, keys, false)?;
    list(record, keys_before, true)?;
    let elements = record["elements"].as_array().ok_or_else(|| eyre!("the record {} has no elements", record["id"]))?;
    elements.iter().try_for_each(|e| {
        groups(e, true)?;
        let prescription = e.get("prescription").ok_or_else(|| eyre!("the record {}: an element has no prescription", record["id"]))?;
        let unsubtracted = prescription.is_null() || prescription == "Unsubtracted";
        let [value, value_before] = ELEMENT_LISTS;
        list(e, value, unsubtracted)?;
        list(e, value_before, true)
    })
}

/// A record without its values: what must be the same data on both sides. Of a list of keys it says whether it is one:
/// an engine that identified no mass writes `null`. A retained group has no name here ([`check_shape`]).
fn frame(record: &Value) -> Value {
    fn no_clock(v: &mut Value) {
        match v {
            Value::Object(o) => {
                if let Some(Value::Object(e)) = o.get_mut("exact_reduction") {
                    e.remove("seconds");
                }
                o.values_mut().for_each(no_clock);
            }
            Value::Array(a) => a.iter_mut().for_each(no_clock),
            _ => {}
        }
    }
    fn no_values(holder: &mut Value, lists: [&str; 2]) {
        for k in lists {
            if let Some(v) = holder.get_mut(k).filter(|v| v.is_array()) {
                *v = json!("a list of keys");
            }
        }
        for group in holder.get_mut(RETAINED).and_then(Value::as_array_mut).into_iter().flatten() {
            group[GRAPH] = json!("the graph of the record");
        }
    }
    let mut out = record.clone();
    if let Some(o) = out.as_object_mut() {
        for k in NOT_COMPARED {
            o.remove(k);
        }
    }
    no_values(&mut out, RECORD_LISTS);
    for e in out["elements"].as_array_mut().into_iter().flatten() {
        no_values(e, ELEMENT_LISTS);
    }
    no_clock(&mut out);
    out
}

/// The lists of keys of a record by name, in the reader's form; the coloured values as lists of their own. A list that is
/// `null` ([`check_shape`]) is `null` on both sides (the frames are equal) and has no values.
fn lists(record: &Value) -> Vec<(String, Value)> {
    let mut out = Vec::new();
    let mut add = |name: String, holder: &Value, key: &str| {
        let Some(keys) = holder[key].as_array() else { return };
        let coloured: Vec<Value> = keys
            .iter()
            .filter(|k| k.get(COLOURED).is_some())
            .map(|k| json!({"r": k["r"], "k": k["k"], "value": k[COLOURED]}))
            .collect();
        out.push((name.clone(), json!({"id": record["id"], "keys": keys})));
        if !coloured.is_empty() {
            out.push((format!("{name}/{COLOURED}"), json!({"id": record["id"], "keys": coloured})));
        }
    };
    for key in RECORD_LISTS {
        add(key.to_owned(), record, key);
    }
    for (n, e) in record["elements"].as_array().into_iter().flatten().enumerate() {
        for key in ELEMENT_LISTS {
            add(format!("elements[{n}]/{key}"), e, key);
        }
    }
    out
}

/// The outcome of one pair (module documentation) and its evidence: per list of keys the rule that decided each key, and
/// both counts if they differ. A value that is zero has an empty list `keys` there.
/// `model` is the final model; the campaign's check (a) says that the values mean the same on both.
///
/// # Errors
///
/// A record that is not a direct record of the engine or has another shape, a missing or unknown certificate of the
/// constant, or a list of keys that cannot be read: never an outcome.
pub fn compare_direct_pair(model: &Model, a: &Value, b: &Value) -> Result<(PairOutcome, Value)> {
    let status = [&a["status"], &b["status"]];
    if status.iter().any(|s| **s != "ok") {
        return Ok((PairOutcome::Undecided, json!({"status": status})));
    }
    for r in [a, b] {
        if !is_direct_record(r) {
            return Err(eyre!("the record {} is not a direct record", r["id"]));
        }
        check_shape(r)?;
    }
    // the engine says `ok` also of a record whose constant it did not compute
    let incomplete = |r: &Value| r["constant"] == DirectCertificate::Incomplete.label();
    for r in [a, b].into_iter().filter(|r| !incomplete(r)) {
        let at = format!("the record {}", r["id"]);
        admit_constant(r, &at).and_then(|constant| admit_graph_keys(r, constant, &at)).map_err(|e| eyre!(e))?;
    }
    let counts = other_count(a, b)?;
    if incomplete(a) || incomplete(b) {
        return Ok((PairOutcome::Undecided, json!({"constant": [a["constant"], b["constant"]]})));
    }
    let (fa, fb) = (frame(a), frame(b));
    let mut same_count = fa.clone();
    if let (Some([_, count_b]), Some(count)) = (counts, same_count.pointer_mut(HARMLESS)) {
        *count = json!(count_b);
    }
    if same_count != fb {
        let names = |v: &Value| v.as_object().map(|o| o.keys().cloned().collect::<Vec<_>>()).unwrap_or_default();
        let mut fields = names(&fa);
        fields.extend(names(&fb));
        fields.retain(|k| fa.get(k) != fb.get(k));
        fields.sort();
        fields.dedup();
        return Ok((PairOutcome::Different, json!({"fields": fields})));
    }
    // the frames are equal but for the counter, so the scheme fields are: one method
    let settings: UVgenerationSettings = direct_settings_of(a).map_err(|e| eyre!(e))?;
    let (la, lb) = (lists(a), lists(b));
    let empty = json!({"id": a["id"], "keys": []});
    let mut names: Vec<&String> = la.iter().chain(&lb).map(|(n, _)| n).collect();
    names.sort();
    names.dedup();
    let of = |l: &[(String, Value)], n: &String| l.iter().find(|(m, _)| m == n).map_or(empty.clone(), |(_, v)| v.clone());
    let (mut equal, mut undecided, mut evidence) = (true, false, serde_json::Map::new());
    for name in names {
        let keys = compare_keys(&settings, model, &record_keys(&of(&la, name))?, &record_keys(&of(&lb, name))?)?;
        for k in &keys {
            // the exact reduction can refuse; `values_equal_explained` calls that "different", here it is undecided
            let refused = k["exact_reduction"].get("refused").is_some();
            undecided |= refused;
            equal &= refused || k["status"] == "equal";
        }
        evidence.insert(name.clone(), json!(keys));
    }
    if let Some(counts) = counts {
        evidence.insert(HARMLESS.to_owned(), json!(counts));
    }
    let zero = [a, b].iter().all(|r| r["keys"].as_array().is_some_and(Vec::is_empty));
    let outcome = match (equal, undecided, counts) {
        (false, _, _) => PairOutcome::Different,
        (true, true, _) => PairOutcome::Undecided,
        (true, false, Some(_)) => PairOutcome::EqualOtherCount,
        (true, false, None) if zero => PairOutcome::EqualZero,
        (true, false, None) => PairOutcome::Equal,
    };
    Ok((outcome, Value::Object(evidence)))
}

/// The inputs of [`compare_sample`].
pub struct Inputs {
    /// The drawn pairs, one line each: class, ID on campaign A's model, ID on the final model (tabs).
    pub pairs: PathBuf,
    /// The folder of the graph files that the draw wrote.
    pub dots: PathBuf,
    /// The document of the computation on the final model.
    pub computation: PathBuf,
    /// Campaign A's records (a file, or a directory with records files).
    pub records_a: PathBuf,
    /// The records of the drawn graphs on the final model.
    pub records_final: PathBuf,
    /// The final model.
    pub model_final: PathBuf,
    /// The caller's commit of the tool, checked against the build's.
    pub tool_commit: String,
}

/// One digest of the files of a side: of their sha256 in ascending order, joined by line ends.
fn digest_of(side: &LoadedRecords) -> String {
    let mut each = side.files_sha256.clone();
    each.sort();
    sha256_hex(each.join("\n").as_bytes())
}

fn read(path: &Path) -> Result<Vec<u8>> {
    std::fs::read(path).wrap_err_with(|| format!("{}", path.display()))
}

/// `have` is what was read here, `want` what the document of the computation has; the first difference is named.
fn computed<T: PartialEq + std::fmt::Debug>(what: &str, have: &[T], want: &[T]) -> Result<()> {
    match (0..have.len().max(want.len())).find(|n| have.get(*n) != want.get(*n)) {
        Some(n) => Err(eyre!("{what}: read here is {:?}, the computation has {:?}", have.get(n), want.get(n))),
        None => Ok(()),
    }
}

/// Compares every drawn pair. A pair without a record on one side is undecided, so it cannot be left out unseen.
///
/// # Errors
///
/// Files that cannot be read as complete direct records, two records of one graph, a malformed or empty list of pairs, a
/// graph drawn twice; an input that is not that of the computation, a record on the final model with the stamp of another
/// model.
pub fn compare_sample(inputs: &Inputs) -> Result<SampleComparison> {
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(&inputs.tool_commit).map_err(|e| eyre!(e))?;
    let program_sha256 = feynkit_renorm::build_identity::program_sha256().map_err(|e| eyre!(e))?;
    let model_text = String::from_utf8(read(&inputs.model_final)?)?;
    let model = gammalooprs::uv::bmhv_order1::model(&model_text)?;
    let stamp = feynkit_renorm::index_model::model_fingerprint(&serde_json::from_str(&model_text)?);
    let stamp = stamp.ok_or_else(|| eyre!("the final model has no index block, so no record can state it"))?;
    let computation = read(&inputs.computation)?;
    let (computation_sha256, computation) = (sha256_hex(&computation), Computation::read(&computation).map_err(|e| eyre!(e))?);
    let (loaded_a, loaded_b) = (load_records(&inputs.records_a)?, load_records(&inputs.records_final)?);
    for (loaded, path) in [(&loaded_a, &inputs.records_a), (&loaded_b, &inputs.records_final)] {
        if let Some(id) = loaded.repeated.first() {
            return Err(eyre!("{}: more than one record of the graph {id}; which one was meant is not known", path.display()));
        }
    }
    let (a, b) = (&loaded_a.records, &loaded_b.records);
    let text = String::from_utf8(read(&inputs.pairs)?)?;
    let drawn = read_pairs(&text).map_err(|e| eyre!(e))?;
    let (dots_tsv_sha256, dots) = graph_files(&inputs.dots, &drawn, &mut |_, _| Ok(())).map_err(|e| eyre!(e))?;
    let (pairs_sha256, model_final_sha256) = (sha256_hex(text.as_bytes()), sha256_hex(model_text.as_bytes()));
    let of = &computation.inputs;
    computed("the list of the pairs", &[&pairs_sha256], &[&of.pairs_sha256])?;
    computed("the table of the graph files", &[&dots_tsv_sha256], &[&of.dots_tsv_sha256])?;
    computed("the final model", &[&model_final_sha256], &[&of.model_final_sha256])?;
    let mut files: Vec<_> = dots.iter().map(|d| (&d.graph, &d.class, &d.sha256)).collect();
    files.sort();
    let computed_files: Vec<_> = computation.graphs.iter().map(|g| (&g.graph, &g.class, &g.dot_sha256_after)).collect();
    computed("the graph files", &files, &computed_files)?;
    let sorted = |digests: Vec<String>| BTreeSet::from_iter(digests).into_iter().collect::<Vec<_>>();
    let computed_records = computation.graphs.iter().map(|g| g.records_sha256.clone()).collect();
    computed("the records files on the final model", &sorted(loaded_b.files_sha256.clone()), &sorted(computed_records))?;
    let raw = json!({"sha256": stamp, "state": "raw"});
    if let Some((id, r)) = b.iter().find(|(_, r)| r["index_model"] != raw) {
        return Err(eyre!("the record {id} is of the model {}, the final model is {raw}", r["index_model"]));
    }
    let mut pairs: BTreeMap<String, ComparedPair> = BTreeMap::new();
    let mut other_counts: BTreeMap<String, OtherCount> = BTreeMap::new();
    let mut engines = [BTreeSet::new(), BTreeSet::new()];
    for (line, dot) in drawn.iter().zip(&dots) {
        let [class, x, y] = [&line.class, &line.a, &line.final_model].map(String::as_str);
        for (engines, record) in engines.iter_mut().zip([a.get(x), b.get(y)]) {
            engines.extend(record.map(|r| r["gammaloop_id"].to_string()));
        }
        let (outcome, evidence) = match (a.get(x), b.get(y)) {
            (Some(p), Some(q)) => compare_direct_pair(&model, p, q).wrap_err_with(|| format!("the pair {x}, {y}"))?,
            (p, q) => (PairOutcome::Undecided, json!({"record_a": p.is_some(), "record_final": q.is_some()})),
        };
        if outcome == PairOutcome::EqualOtherCount {
            let counts = other_count(&a[x], &b[y])?;
            let [harmless_a, harmless_final] = counts.ok_or_else(|| eyre!("the pair {x}, {y} has no two counts"))?;
            let c = OtherCount { class: class.into(), a: x.into(), final_model: y.into(), harmless_a, harmless_final };
            other_counts.insert(x.to_owned(), c);
        }
        let pair = ComparedPair {
            class: class.into(),
            a: x.into(),
            a_record_sha256: loaded_a.line_sha256.get(x).cloned(),
            final_model: y.into(),
            dot_sha256: dot.sha256.clone(),
            dot_canonical_sha256: dot.canonical_sha256.clone(),
            outcome,
            evidence,
        };
        pairs.insert(x.to_owned(), pair);
    }
    let [engine_a, engine_final] = engines.map(|e| match e.iter().collect::<Vec<_>>()[..] {
        [one] => serde_json::from_str::<String>(one).map_err(|_| eyre!("a record's gammaloop_id is {one}")),
        _ => Err(eyre!("the records of one side are not of one engine: {e:?}")),
    });
    let engine_final = engine_final?;
    computed("the engine of the records on the final model", &[&engine_final], &[&of.engine_commit])?;
    let doc = SampleComparison {
        format: SAMPLE_COMPARISON_FORMAT.to_owned(),
        tool_commit: tool_commit.to_owned(),
        program_sha256,
        pairs_sha256,
        dots_tsv_sha256,
        computation_sha256,
        model_final_sha256,
        index_model_final: stamp,
        settings_sha256: of.settings_sha256.clone(),
        engine_final_sha256: of.engine_sha256.clone(),
        engine_a: engine_a?,
        engine_final,
        records_a_sha256: digest_of(&loaded_a),
        records_final_sha256: digest_of(&loaded_b),
        pairs: pairs.into_values().collect(),
        other_counts: other_counts.into_values().collect(),
    };
    // the join asks the same of the file
    doc.check().map_err(|e| eyre!(e))?;
    Ok(doc)
}
