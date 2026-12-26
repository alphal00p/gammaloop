//! The comparison of the BMHV forest's records with those of an older run, by value (`gammaloop-compare-records`).
//!
//! - CONVERT: a record of the old key form (`bmhv_canonical/1`, coupling symbols of the campaign's model) is written in
//!   the engine's key form (`bmhv_blocks/2`) by the engine's own functions, nothing else: every coupling by its
//!   expression in the model's input parameters ([`gammalooprs::uv::blocks::couplings_written_in_parameters`]), then
//!   THE key writer of the engine, called, never copied ([`gammalooprs::uv::blocks::keys_in_building_blocks`], the
//!   function that writes the forest's keys: the scheme's canonical form, the building blocks, the colour basis, the
//!   Levi-Civita tensor in the convention `epsilon^{0123} = +1`
//!   ([`gammalooprs::uv::blocks::convert_idenso_levi_civita`]) and, last, every group invariant as its number for the
//!   model's SU(N) ([`gammalooprs::uv::blocks::numeric_group_invariants`])). A key that still holds a coupling symbol
//!   of the model after that is refused by name (never compared). The one exception: a coupling with a Laurent block,
//!   which the engine keeps as its symbol (it is not written in the input parameters inside the BMHV forest), is
//!   renamed to the new model's coupling that the rule mapping pairs it with, and only when their Laurent blocks are
//!   equal by value ([`laurent_couplings`]).
//! - MATCH: graphs are paired by CONTENT, not by id: the content key of `feynkit_renorm::group_graphs` read from each
//!   graph's DOT, the old graphs' vertex rules renamed by the rule mapping
//!   ([`feynkit_renorm::group_graphs::rule_mapping`]); a pair is `(content key, symmetry factor, Wick sign)`. A
//!   content shared by two graphs of one side is a one-to-one break.
//! - COMPARE: per pair the statuses (a record not `ok` is reported, never compared as a value), the check flags
//!   (keys all equal by value with different check flags is its own outcome, `equal_keys_flags_differ`, with both
//!   sides' flags: neither different nor equal), and
//!   per key `(r, k)` the two values: equal when their expanded difference is zero, or when they are equal up to
//!   renamings of summed labels ([`feynkit_renorm::summed_labels::equal`], the port's comparison of keys), or when
//!   the difference is zero in the scheme's canonical form
//!   ([`gammalooprs::uv::lorentz::canonical_keys_of`]), or, last, when that difference is exactly zero by the port's
//!   exact reduction onto the antisymmetrised gamma basis ([`gammalooprs::uv::exact_zero::difference_is_zero`]:
//!   open spinor lines with the Levi-Civita tensor, which the canonical form does not reduce by four-dimensional
//!   identities); the rule that decided is written, and a refusal of the exact reduction is written with its reason.
//! - SAME FORM (`Inputs::same_form`, `--same-form`): both sides are records of the engine's key form and of one model
//!   (two runs of the engine): no conversion, rules not renamed, everything else as above.
//! - LABELS SET TO 1 (`Inputs::labels_to_one`, `--labels-to-one`; rung P of the multiplet design): the OLD side holds
//!   records of a model with occurrence labels (`lab(<id>, <DOT vertex id>)`, `feynkit_renorm::label_probe`), the NEW
//!   side records of a model without labels; both of the engine's key form, models of different bytes (both sha256
//!   written), rules paired BY NAME (a rule absent on one side is refused, no mapping read). Per old record, BEFORE
//!   anything is summed: the LABEL CHECK ([`label_check`]: every term of every expanded key holds exactly one label of
//!   each labelled occurrence of its graph, each `lab(id, v)` belonging to the rule at DOT vertex `v`; none missing,
//!   doubled or foreign), then every label set to 1 in every expression of the record and its field `occurrence_labels`
//!   removed ([`labels_set_to_one`]), then a refusal by name if a label head remains anywhere
//!   ([`refuse_remaining_labels`]); a failure is a refusal of the comparison (an error), never a per-graph outcome.
//!   Then everything as in SAME FORM.
//! - THE GROUP: the converted old records summed by the engine's own group sum
//!   ([`crate::commands::renormalize::group_sum`], the code of `renormalize --group-record`) at the new group
//!   record's order, compared key by key with the new group record.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

use eyre::{eyre, Result, WrapErr};
use feynkit_renorm::group_graphs::{content_key, dot, rule_mapping, GroupError, Scheme};
use gammalooprs::model::Model;
use gammalooprs::uv::UVgenerationSettings;
use serde_json::{json, Value};
use symbolica::atom::{Atom, AtomCore, AtomView};

use crate::commands::renormalize::{group_sum, GroupSum};

/// A packed run over a sample against accepted single runs (`gammaloop-compare-records acceptance`).
pub mod acceptance;
/// The parity of a `four_dimensional` run with a full run (`gammaloop-compare-records external-space`).
pub mod external_space;
/// The drawn sample of two campaigns on two model files, direct records by value.
pub mod join_sample;
/// Two direct runs of the same graphs on one model file (`gammaloop-compare-records same-graph`).
pub mod same_graph;

/// The key form of the records the tool reads on the old side.
pub const OLD_KEY_FORM: &str = "bmhv_canonical/1";
/// The key form the engine writes (and the tool converts to).
pub const NEW_KEY_FORM: &str = "bmhv_blocks/2";
/// The schema of `comparison.json`.
pub const COMPARISON_SCHEMA: &str = "gammaloop.compare_records/1";

/// Keys of one record by `(r, k)`.
pub type Keys = BTreeMap<(u32, u32), Atom>;

/// The settings of the BMHV scheme the conversion and the canonical forms use (the scheme's canonical form does not
/// depend on the route settings).
pub fn bmhv_settings() -> UVgenerationSettings {
    gammalooprs::uv::bmhv_order1::bmhv(gammalooprs::uv::bmhv_order1::RouteSettings {
        max_split_gammas: gammalooprs::uv::BmhvSchemeSettings::default().max_split_gammas,
        loop_momentum_rule: false,
    })
}

/// A model file as the engine loads it.
pub fn load_model(path: &Path) -> Result<Model> {
    let text = fs::read_to_string(path)
        .wrap_err_with(|| format!("could not read the model '{}'", path.display()))?;
    gammalooprs::uv::bmhv_order1::model(&text)
}

/// A key text as the engine reads it (the parser of `renormalize --group-record`).
pub fn parse_value(text: &str) -> Result<Atom> {
    symbolica::try_parse!(text).map_err(|error| eyre!("not a key value: {error}"))
}

/// Whether `record` declares the direct method (its run's scheme `bmhv_direct` or its form `bmhv_direct/1`): THE
/// function of `feynkit_renorm` ([`feynkit_renorm::records_read::is_direct_record`]), used only to refuse a record
/// that contradicts its journal, never to decide a file's scheme.
use feynkit_renorm::direct_completion::RecordsScheme;
pub use feynkit_renorm::records_read::is_direct_record;
use feynkit_renorm::records_read::{read_records_file, scheme_of_files};

/// The records of a records file, or of every records file below a directory ([`records_files`]): the last line of
/// every id ([`load_records`]).
pub fn read_records(path: &Path) -> Result<BTreeMap<String, Value>> {
    Ok(load_records(path)?.records)
}

/// The records of the records files of a load ([`load_records`], [`load_files`]), all of one method.
pub struct LoadedRecords {
    /// The ONE method of the load's files, from their journals' `begin` lines.
    pub scheme: RecordsScheme,
    /// The last line of every id; of a direct load its `ok` record, wherever it stands.
    pub records: BTreeMap<String, Value>,
    /// By id the sha256 of that line without its newline.
    pub line_sha256: BTreeMap<String, String>,
    /// By id the sha256 of that line with its newline.
    pub record_sha256: BTreeMap<String, String>,
    /// The ids with more than one line: `records` has one of them only.
    pub repeated: BTreeSet<String>,
    /// The sha256 of every file, of the bytes that were read, in their order.
    pub files_sha256: Vec<String>,
}

/// The records files of `path`: the file, or below a directory every `records.jsonl` AND the records file of every
/// journal `records.jsonl.journal` (the direct writer creates its journal before its records file, so a chunk killed
/// between the two, or whose records file is gone, has a journal only; it is listed, and the reader refuses it by its
/// journal: `DirectRunNotFinished`, `RecordsMissing` or `SchemeUndeclared`), sorted, each once.
///
/// # Errors
///
/// A directory that cannot be listed, a directory without a `records.jsonl` or a `records.jsonl.journal`.
pub fn records_files(path: &Path) -> Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    if path.is_dir() {
        let mut found = Vec::new();
        find_files(
            path,
            &|p| p.file_name().is_some_and(|n| n == "records.jsonl" || n == "records.jsonl.journal"),
            &mut found,
        )?;
        files.extend(found.into_iter().map(|file| file.with_file_name("records.jsonl")));
    } else {
        files.push(path.to_path_buf());
    }
    files.sort();
    files.dedup();
    if files.is_empty() {
        return Err(eyre!("no records.jsonl or records.jsonl.journal at '{}'", path.display()));
    }
    Ok(files)
}

/// The records of a records file, or of every records file below a directory ([`records_files`]: every `records.jsonl`
/// and every journal's), each file read through the scheme its journal's `begin` line declares
/// ([`feynkit_renorm::records_read`]). The scheme of EVERY file is read first ([`scheme_of_files`]): a file whose
/// journal has no readable `begin` line is refused (`SchemeUndeclared`: no journal, a 0-byte, torn or unparseable
/// first line, a first line that is not `begin`, an old file), and files of the two methods are refused
/// (`MixedSchemeLoad`); then each file is read ([`load_files`]; a journal without its records file:
/// `DirectRunNotFinished`, `RecordsMissing`).
pub fn load_records(path: &Path) -> Result<LoadedRecords> {
    let files = records_files(path)?;
    let scheme = scheme_of_files(&files).map_err(|refusal| eyre!("REFUSED {refusal}"))?;
    load_files(&files, scheme)
}

/// The records of `files`, whose ONE method is `scheme` ([`scheme_of_files`]): each file read by [`read_records_file`].
/// A DIRECT file passes the completion check on the bytes read BEFORE any line is parsed (`DirectRunNotFinished`: a
/// running, void, killed or legacy run, a line cut mid-way, a line appended or a record edited after the run), so EVERY
/// direct file of a directory is complete; every record agrees with its journal (`SchemeContradiction`); a file whose
/// journal no longer declares `scheme` is refused (`MixedSchemeLoad`). Two `ok` records of one graph in direct files
/// are refused (`TwoCompleteRecords`): which of the two is meant is not known. One `ok` record is kept beside any
/// number of failed ones, whichever is read first.
///
/// # Errors
///
/// `REFUSED <refusal>` by name; a record without id.
pub fn load_files(files: &[PathBuf], scheme: RecordsScheme) -> Result<LoadedRecords> {
    let (mut out, mut line_sha256, mut record_sha256) = (BTreeMap::new(), BTreeMap::new(), BTreeMap::new());
    let mut complete: BTreeMap<String, String> = BTreeMap::new();
    let (mut repeated, mut files_sha256) = (BTreeSet::new(), Vec::new());
    for file in files {
        let read = read_records_file(file).map_err(|refusal| eyre!("REFUSED {refusal}"))?;
        if read.scheme != scheme {
            return Err(eyre!(
                "REFUSED MixedSchemeLoad: '{}' is {}, the load is {}",
                file.display(),
                read.scheme.name(),
                scheme.name()
            ));
        }
        files_sha256.push(read.sha256);
        for (((number, record), line), with_newline) in read.records.into_iter().zip(read.line_sha256).zip(read.record_sha256) {
            let Some(id) = record["id"].as_str() else {
                return Err(eyre!("{} line {number}: a record without id", file.display()));
            };
            if scheme == RecordsScheme::Direct {
                if record["status"] == "ok" {
                    let place = format!("'{}' line {number}", file.display());
                    if let Some(first) = complete.insert(id.to_owned(), place.clone()) {
                        return Err(eyre!("REFUSED TwoCompleteRecords: graph {id}: {first} and {place}"));
                    }
                } else if complete.contains_key(id) {
                    repeated.insert(id.to_owned());
                    continue;
                }
            }
            line_sha256.insert(id.to_owned(), line);
            record_sha256.insert(id.to_owned(), with_newline);
            if let Some(before) = out.insert(id.to_owned(), record) {
                repeated.extend(before["id"].as_str().map(str::to_owned));
            }
        }
    }
    Ok(LoadedRecords { scheme, records: out, line_sha256, record_sha256, repeated, files_sha256 })
}

fn find_files(root: &Path, keep: &dyn Fn(&Path) -> bool, out: &mut Vec<PathBuf>) -> Result<()> {
    for entry in
        fs::read_dir(root).wrap_err_with(|| format!("could not list '{}'", root.display()))?
    {
        let entry = entry?;
        let path = entry.path();
        if entry.file_type()?.is_dir() {
            find_files(&path, keep, out)?;
        } else if keep(&path) {
            out.push(path);
        }
    }
    Ok(())
}

/// The DOT files below `root` by file stem (the graph id); an id twice is refused.
pub fn find_dots(root: &Path) -> Result<BTreeMap<String, PathBuf>> {
    let mut files = Vec::new();
    find_files(
        root,
        &|p| p.extension().is_some_and(|x| x == "dot"),
        &mut files,
    )?;
    let mut out = BTreeMap::new();
    for file in files {
        let stem = file
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        if let Some(first) = out.insert(stem.clone(), file.clone()) {
            return Err(eyre!(
                "two DOT files of graph '{stem}': '{}' and '{}'",
                first.display(),
                file.display()
            ));
        }
    }
    Ok(out)
}

/// The keys of a record by `(r, k)`. The list `keys` is read by name (a missing, `null` or mistyped list is refused,
/// never read as no keys) and each coordinate by THE key reader (`direct_admission::key_coordinate`: `u32`, never
/// narrowed with `as`, which read r = 2^32 as 0).
pub fn record_keys(record: &Value) -> Result<Keys> {
    let list = match &record["keys"] {
        Value::Array(list) => list,
        Value::Null => {
            return Err(eyre!(
                "REFUSED [MissingList] at compare_records::record_keys: graph {} has no list `keys`",
                record["id"]
            ));
        }
        other => {
            return Err(eyre!(
                "REFUSED [NotAList] at compare_records::record_keys: graph {}: `keys` is not a list: {other}",
                record["id"]
            ));
        }
    };
    let mut keys = Keys::new();
    for key in list {
        let (Some((r, k)), Some(text)) = (
            feynkit_renorm::direct_admission::key_coordinate(key),
            key["value"].as_str(),
        ) else {
            return Err(eyre!(
                "graph {}: a key without a coordinate (r, k) of u32 or a value: {key}",
                record["id"]
            ));
        };
        let value = parse_value(text)
            .wrap_err_with(|| format!("graph {}: key (r {r}, k {k})", record["id"]))?;
        if keys.insert((r, k), value).is_some() {
            return Err(eyre!("graph {}: key (r {r}, k {k}) twice", record["id"]));
        }
    }
    Ok(keys)
}

/// The keys as the records write them.
pub fn keys_json(keys: &Keys) -> Vec<Value> {
    keys.iter()
        .map(|((r, k), value)| {
            let terms = match value.as_view() {
                AtomView::Add(add) => add.get_nargs(),
                _ => 1,
            };
            json!({"k": k, "r": r, "terms": terms, "value": value.to_canonical_string()})
        })
        .collect()
}

/// The coupling symbols of `model` that occur in `value` (by name).
pub fn coupling_symbols_in(model: &Model, value: &Atom) -> Vec<String> {
    model
        .couplings()
        .iter()
        .filter(|coupling| {
            value.contains_symbol(symbolica::symbol!(format!("UFO::{}", coupling.name)))
        })
        .map(|coupling| coupling.name.to_string())
        .collect()
}

/// The couplings with a Laurent block of the old model by their partner in the new model (by name). The engine
/// leaves such a coupling as its symbol (it is not written in the input parameters inside the BMHV forest), so the
/// two sides name it by their own models; this map renames the old symbol to the new one.
pub type LaurentCouplings = BTreeMap<String, Result<String, String>>;

fn laurent_terms(model: &Model, name: &str) -> Result<Option<(String, BTreeMap<i32, Atom>)>> {
    let Some(coupling) = model.couplings().iter().find(|c| c.name == name) else {
        return Err(eyre!("coupling {name} not in the model"));
    };
    let Some(laurent) = &coupling.laurent else {
        return Ok(None);
    };
    let mut terms = BTreeMap::new();
    for (power, term) in laurent.terms() {
        terms.insert(*power, model.expand_parameters(term)?);
    }
    Ok(Some((laurent.variable().get_name().to_owned(), terms)))
}

/// The partner of every Laurent coupling of `old` that the engine's
/// [`gammalooprs::uv::blocks::couplings_written_in_parameters`] leaves as its symbol, in `new`: the coupling at the same position of the same rule in
/// the rule mapping (`rules[].old.couplings` / `rules[].new.couplings`, compared only where the two have the same
/// shape), ACCEPTED only when it is the one partner the mapping gives and its Laurent block equals the old one's by
/// value (same variable, same powers, every coefficient written in the input parameters by the engine's
/// `expand_parameters`, difference expanded to zero). Otherwise the entry holds the reason of the refusal, and a key
/// that holds that coupling is refused.
pub fn laurent_couplings(mapping: &Value, old: &Model, new: &Model) -> Result<LaurentCouplings> {
    let mut partners: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for rule in mapping["rules"].as_array().into_iter().flatten() {
        let (o, n) = (&rule["old"]["couplings"], &rule["new"]["couplings"]);
        let (Some(o), Some(n)) = (o.as_array(), n.as_array()) else {
            continue;
        };
        if o.len() != n.len() {
            continue;
        }
        for (ro, rn) in o.iter().zip(n) {
            let (Some(ro), Some(rn)) = (ro.as_array(), rn.as_array()) else {
                continue;
            };
            if ro.len() != rn.len() {
                continue;
            }
            for (co, cn) in ro.iter().zip(rn) {
                if let (Some(co), Some(cn)) = (co.as_str(), cn.as_str()) {
                    partners
                        .entry(co.to_owned())
                        .or_default()
                        .insert(cn.to_owned());
                }
            }
        }
    }
    let mut out = LaurentCouplings::new();
    for coupling in old.couplings() {
        let name = coupling.name.to_string();
        // only a coupling the engine's function leaves as its symbol needs a partner
        let symbol = Atom::var(symbolica::symbol!(format!("UFO::{name}")));
        if gammalooprs::uv::blocks::couplings_written_in_parameters(old, &symbol)? != symbol {
            continue;
        }
        let Some((variable, terms)) = laurent_terms(old, &name)? else {
            continue;
        };
        let decided = match partners
            .get(&name)
            .map(|s| s.iter().cloned().collect::<Vec<_>>())
        {
            None => Err("no partner in the rule mapping".to_owned()),
            Some(list) if list.len() != 1 => Err(format!("partners {list:?} in the rule mapping")),
            Some(list) => {
                let partner = list[0].clone();
                match laurent_terms(new, &partner)? {
                    None => Err(format!("its partner {partner} has no Laurent block")),
                    Some((v, t)) if v != variable || t.keys().ne(terms.keys()) => Err(format!(
                        "its partner {partner} has another variable or other powers"
                    )),
                    Some((_, t)) => {
                        if terms
                            .iter()
                            .all(|(power, value)| (value - &t[power]).expand().is_zero())
                        {
                            Ok(partner)
                        } else {
                            Err(format!("its partner {partner} has another value"))
                        }
                    }
                }
            }
        };
        out.insert(name, decided);
    }
    Ok(out)
}

/// Old keys (`bmhv_canonical/1`, coupling symbols of `model`) in the engine's key form `bmhv_blocks/2`, by the
/// engine's functions (see the module); a coupling with a Laurent block renamed to its partner of `laurent`. A
/// coupling symbol left that is not an accepted Laurent coupling is refused by name.
pub fn convert_keys(
    settings: &UVgenerationSettings,
    model: &Model,
    laurent: &LaurentCouplings,
    keys: &Keys,
) -> Result<Keys> {
    let mut in_parameters = Keys::new();
    for (key, value) in keys {
        let value = gammalooprs::uv::blocks::couplings_written_in_parameters(model, value)?;
        let mut renames = Vec::new();
        for name in coupling_symbols_in(model, &value) {
            match laurent.get(&name) {
                Some(Ok(partner)) => renames.push(symbolica::id::Replacement::new(
                    Atom::var(symbolica::symbol!(format!("UFO::{name}"))).to_pattern(),
                    Atom::var(symbolica::symbol!(format!("UFO::{partner}"))).to_pattern(),
                )),
                Some(Err(reason)) => {
                    return Err(eyre!(
                        "key (r {}, k {}): the Laurent coupling {name} has no accepted partner: {reason}",
                        key.0,
                        key.1
                    ))
                }
                None => {
                    return Err(eyre!(
                        "key (r {}, k {}): the coupling {name} is not written in the input parameters",
                        key.0,
                        key.1
                    ))
                }
            }
        }
        // all renamings at once (a new name may be an old name of another coupling)
        in_parameters.insert(*key, value.replace_multiple(&renames));
    }
    gammalooprs::uv::blocks::keys_in_building_blocks(settings, model, &in_parameters)
}

/// An old record in the engine's key form: the record with its `keys` converted ([`convert_keys`]), `key_form`
/// `bmhv_blocks/2`, and `converted_from` naming the old key form. A record not `ok` is copied with its status and
/// without keys.
pub fn convert_record(
    settings: &UVgenerationSettings,
    model: &Model,
    laurent: &LaurentCouplings,
    record: &Value,
) -> Result<Value> {
    let form = record["key_form"].as_str().unwrap_or_default();
    if form != OLD_KEY_FORM {
        return Err(eyre!(
            "graph {}: key form {form:?}, not {OLD_KEY_FORM}",
            record["id"]
        ));
    }
    let mut out = record.clone();
    let object = out
        .as_object_mut()
        .ok_or_else(|| eyre!("a record is not an object"))?;
    object.remove("keys_before_mass_identification");
    object.remove("elements");
    object.insert("key_form".into(), json!(NEW_KEY_FORM));
    object.insert("converted_from".into(), json!({"key_form": OLD_KEY_FORM}));
    if record["status"].as_str() == Some("ok") {
        let keys = convert_keys(settings, model, laurent, &record_keys(record)?)
            .wrap_err_with(|| format!("graph {}: the conversion", record["id"]))?;
        object.insert("keys".into(), json!(keys_json(&keys)));
    } else {
        object.insert("keys".into(), json!([]));
    }
    Ok(out)
}

/// How two values were found equal (or that they differ).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// The expanded difference is zero.
    ExpandedDifferenceZero,
    /// Equal up to renamings of summed labels, term by term (the port's comparison).
    SummedLabels,
    /// The difference is zero in the scheme's canonical form.
    SchemeCanonicalDifferenceZero,
    /// The difference is exactly zero by the port's exact reduction (open spinor lines).
    ExactReductionDifferenceZero,
    /// Different.
    Different,
}

impl Verdict {
    pub fn is_equal(self) -> bool {
        self != Verdict::Different
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::ExpandedDifferenceZero => "expanded_difference_zero",
            Verdict::SummedLabels => "equal_up_to_summed_labels",
            Verdict::SchemeCanonicalDifferenceZero => "difference_zero_in_scheme_canonical_form",
            Verdict::ExactReductionDifferenceZero => "difference_zero_by_exact_reduction",
            Verdict::Different => "different",
        }
    }
}

/// Whether two key values (of the engine's key form) are equal; see the module.
pub fn values_equal(
    settings: &UVgenerationSettings,
    model: &Model,
    a: &Atom,
    b: &Atom,
) -> Result<Verdict> {
    Ok(values_equal_explained(settings, model, a, b)?.0)
}

/// [`values_equal`] with the detail of the last rule (the exact reduction), when it ran: `{"refused": reason}`, or
/// the number of terms of the difference and the numbers of non-zero coordinates of each side and of the difference
/// on the basis `gammabar^S gammahat^[T]` (the difference is exactly zero when it has none).
pub fn values_equal_explained(
    settings: &UVgenerationSettings,
    model: &Model,
    a: &Atom,
    b: &Atom,
) -> Result<(Verdict, Option<Value>)> {
    let difference = (a - b).expand();
    if difference.is_zero() {
        return Ok((Verdict::ExpandedDifferenceZero, None));
    }
    if feynkit_renorm::summed_labels::equal(a, b)
        .map_err(|error| eyre!("comparing two values by their summed labels: {error}"))?
    {
        return Ok((Verdict::SummedLabels, None));
    }
    let canonical = gammalooprs::uv::lorentz::canonical_keys_of(
        settings,
        model,
        &Keys::from([((0, 0), difference)]),
    )?;
    let Some(canonical_difference) = canonical.get(&(0, 0)) else {
        return Ok((Verdict::SchemeCanonicalDifferenceZero, None));
    };
    use gammalooprs::uv::exact_zero::{coordinates, vocabulary_of};
    let refused = |r: gammalooprs::uv::exact_zero::ExactZeroRefusal| {
        Ok((Verdict::Different, Some(json!({"refused": r.to_string()}))))
    };
    let vocabulary = match vocabulary_of(settings, model) {
        Ok(v) => v,
        Err(r) => return refused(r),
    };
    let difference = match coordinates(&vocabulary, canonical_difference) {
        Ok(c) => c,
        Err(r) => return refused(r),
    };
    let count = |x: &Atom| {
        coordinates(&vocabulary, x)
            .map(|c| json!(c.0.len()))
            .unwrap_or_else(|r| json!(r.to_string()))
    };
    let detail = json!({
        "terms_of_difference": gammalooprs::uv::blocks::term_count(canonical_difference),
        "coordinates_new": count(a),
        "coordinates_old": count(b),
        "coordinates_difference": difference.0.len(),
    });
    if difference.is_zero() {
        Ok((Verdict::ExactReductionDifferenceZero, Some(detail)))
    } else {
        Ok((Verdict::Different, Some(detail)))
    }
}

/// Per key `(r, k)` of either side: the verdict (a key missing on one side counts as zero there).
pub fn compare_keys(
    settings: &UVgenerationSettings,
    model: &Model,
    new: &Keys,
    old: &Keys,
) -> Result<Vec<Value>> {
    let all: BTreeSet<(u32, u32)> = new.keys().chain(old.keys()).copied().collect();
    let mut out = Vec::new();
    for key in all {
        let (a, b) = (
            new.get(&key).cloned().unwrap_or(Atom::Zero),
            old.get(&key).cloned().unwrap_or(Atom::Zero),
        );
        let (verdict, detail) = values_equal_explained(settings, model, &a, &b)?;
        let mut entry = json!({
            "r": key.0, "k": key.1,
            "status": if verdict.is_equal() { "equal" } else { "different" },
            "rule": verdict.as_str(),
            "in_new": new.contains_key(&key), "in_old": old.contains_key(&key),
        });
        if let Some(detail) = detail {
            entry["exact_reduction"] = detail;
        }
        out.push(entry);
    }
    Ok(out)
}

/// Hook A of the engine on records already written (`--decide-flagged-records`): for every `ok` record whose check
/// flags are raised, its pole keys through [`gammalooprs::uv::exact_zero::remove_zero_remainders_in`] (the function
/// the forest calls before C1), and the flags of the keys afterwards, a declared constant admitted only under the
/// record's admission context (`AdmissionContext::replay_record`). One JSON value per such record.
///
/// A direct record is replayed under ITS settings (`contract_networks::erasure::direct_settings_of`, as the
/// contraction tool's erasure), `settings` serving the tagged records only, and the checks before and after and the
/// grouping read the engine's read set (the direct method's projected constant `(0, 0)` included, as
/// `records::checks_on_canonical_keys`). A record whose key form and `lorentz_scheme` disagree on the method is
/// refused.
pub fn decide_flagged_records(
    settings: &UVgenerationSettings,
    model: &Model,
    records: &BTreeMap<String, Value>,
) -> Result<Vec<Value>> {
    use gammalooprs::uv::records::ForestChecks;
    let flags = |c: &ForestChecks| json!({"auxiliary_mass": c.auxiliary_mass, "logarithm": c.logarithm, "master_constant": c.master_constant, "float": c.float});
    let mut out = Vec::new();
    for (id, record) in records {
        let raised = ["auxiliary_mass", "logarithm", "master_constant", "float"]
            .iter()
            .any(|f| record["checks"][f].as_bool() == Some(true));
        if record["status"].as_str() != Some("ok") || !raised {
            continue;
        }
        let keys = record_keys(record)?;
        // The record's admission context (its key form, `loops` and legs), the SAME for both checks and the
        // grouping; the pole keys are read as before
        let admission = gammalooprs::uv::admission::AdmissionContext::replay_record(record, model)
            .map_err(|e| eyre!("graph {id}: {e}"))?;
        let direct = matches!(admission.scheme(), gammalooprs::uv::admission::Scheme::Direct);
        if direct != (record["lorentz_scheme"] == "bmhv_direct") {
            return Err(eyre!(
                "graph {id}: the key form {} and the lorentz_scheme {} disagree on the method (refused)",
                record["key_form"],
                record["lorentz_scheme"]
            ));
        }
        let own;
        let settings = if direct {
            own = crate::commands::contract_networks::erasure::direct_settings_of(record)
                .map_err(|e| eyre!("graph {id}: {e}"))?;
            &own
        } else {
            settings
        };
        let before = ForestChecks::of_keys_in(&keys, direct, Some(admission));
        let (cleaned, report) =
            gammalooprs::uv::exact_zero::remove_zero_remainders_in(settings, model, &keys, Some(admission))
                .map_err(|r| eyre!("graph {id}: {r}"))?;
        let after = ForestChecks::of_keys_in(&cleaned, direct, Some(admission));
        out.push(json!({
            "id": id,
            "checks_recorded": record["checks"],
            "checks_of_keys_before": flags(&before),
            "checks_after": flags(&after),
            "clean_after": after.is_clean(),
            "removed": report.removed.iter().map(|((r, k), n)| json!({"r": r, "k": k, "terms": n})).collect::<Vec<_>>(),
            "refused": report.refused.iter().map(|((r, k), v)| json!({"r": r, "k": k, "reasons": v})).collect::<Vec<_>>(),
            "groups_tested": report.groups_tested,
            "seconds": report.seconds,
        }));
    }
    Ok(out)
}

/// The content of the graph `id` from its DOT, its rules renamed by `rename` to the scheme's model.
pub fn content_of(
    path: &Path,
    scheme: &Scheme,
    rename: &dyn Fn(&str) -> Result<String, GroupError>,
) -> Result<(String, u64, Option<i64>, usize)> {
    let text = fs::read_to_string(path)
        .wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    let parsed = dot::parse(&text).map_err(|e| eyre!("{}: {e}", path.display()))?;
    let content =
        content_key(&parsed, scheme, rename).map_err(|e| eyre!("{}: {e}", path.display()))?;
    Ok((
        content.key,
        content.symmetry_factor,
        content.sign,
        content.loops,
    ))
}

/// The inputs of one comparison.
pub struct Inputs {
    /// The new run's per-graph records (a file or a directory of `records.jsonl`).
    pub new_records: PathBuf,
    /// The new run's group record (`renormalize --group-record`).
    pub new_group: PathBuf,
    /// The DOT files of the new run's graphs (file stem = record id).
    pub new_dots: PathBuf,
    /// The model of the new run.
    pub new_model: PathBuf,
    /// The old records (a file or a directory of `records.jsonl`).
    pub old_records: PathBuf,
    /// The DOT files of the old graphs (file stem = record id).
    pub old_dots: PathBuf,
    /// The model of the old records.
    pub old_model: PathBuf,
    /// The rule mapping old -> new.
    pub mapping: PathBuf,
    /// The commit of the tool, written into `comparison.json`.
    pub tool_commit: String,
    /// Both sides are records of the engine's key form ([`NEW_KEY_FORM`]) of the SAME model (equal bytes): the old
    /// records are compared as they are (no conversion, rule names identical, no Laurent renaming; `mapping` is not
    /// read). A model of other bytes or an old record of another key form is refused.
    pub same_form: bool,
    /// The old records carry occurrence labels (module: LABELS SET TO 1): label check, labels set to 1 and the
    /// field `occurrence_labels` removed before anything is summed; models of different bytes; rules paired by
    /// name (`mapping` is not read).
    pub labels_to_one: bool,
}

// ---------------------------------------------------------------------------------------------------------------------
// LABELS SET TO 1 (rung P)
// ---------------------------------------------------------------------------------------------------------------------

fn is_label(symbol: symbolica::atom::Symbol) -> bool {
    symbol == feynkit_renorm::label_probe::label_symbol()
}

/// The labelled occurrences of a graph, read from its DOT: per DOT vertex id of a labelled rule (by the label table
/// of the graph's model), the rule and its label ids.
pub fn labelled_occurrences(
    dot_text: &str,
    table: Option<&feynkit_renorm::label_probe::LabelTable>,
) -> Result<BTreeMap<i64, (String, BTreeSet<i64>)>> {
    let parsed = dot::parse(dot_text).map_err(|e| eyre!("the DOT: {e}"))?;
    let mut out = BTreeMap::new();
    for (node, at) in &parsed.nodes {
        let Some(rule) = at.get("interaction") else {
            continue;
        };
        let Some(lr) = table.and_then(|t| t.rules.get(rule)) else {
            continue;
        };
        let id = at
            .get("id")
            .and_then(|s| s.parse::<i64>().ok())
            .ok_or_else(|| eyre!("the DOT: node {node} has no integer id"))?;
        if out
            .insert(id, (rule.clone(), lr.ids.iter().copied().collect()))
            .is_some()
        {
            return Err(eyre!("the DOT: two nodes with id {id}"));
        }
    }
    Ok(out)
}

/// The labels of one term, with multiplicity: `(id, vertex) -> count`; a label that is not `lab(<integer>,
/// <integer>)` is refused by name.
pub fn term_labels(term: AtomView<'_>) -> Result<BTreeMap<(i64, i64), i64>> {
    let mut out: BTreeMap<(i64, i64), i64> = BTreeMap::new();
    let mut bad = None;
    let read = |f: AtomView<'_>| -> Option<(i64, i64)> {
        let AtomView::Fun(f) = f else { return None };
        let args: Vec<AtomView<'_>> = f.iter().collect();
        match args.as_slice() {
            [id, v] => Some((i64::try_from(*id).ok()?, i64::try_from(*v).ok()?)),
            _ => None,
        }
    };
    term.visitor(&mut |x| {
        if bad.is_some() {
            return false;
        }
        match x {
            AtomView::Fun(f) if is_label(f.get_symbol()) => {
                match read(x) {
                    Some(k) => *out.entry(k).or_default() += 1,
                    None => bad = Some(x.to_canonical_string()),
                }
                false
            }
            AtomView::Pow(p) => {
                let (base, exp) = p.get_base_exp();
                if let AtomView::Fun(f) = base {
                    if is_label(f.get_symbol()) {
                        match (read(base), i64::try_from(exp)) {
                            (Some(k), Ok(n)) => *out.entry(k).or_default() += n,
                            _ => bad = Some(x.to_canonical_string()),
                        }
                        return false;
                    }
                }
                true
            }
            _ => true,
        }
    });
    if let Some(b) = bad {
        return Err(eyre!("a label not of the form lab(<integer id>, <integer vertex>): {b}"));
    }
    Ok(out)
}

/// The LABEL CHECK of one record (module: LABELS SET TO 1): every term of every expanded key holds exactly one label of
/// each labelled occurrence of the graph (`occurrences`, from its DOT), each `lab(id, v)` with `v` a labelled
/// occurrence and `id` a label of its rule; none missing, doubled or foreign. Every OTHER expression of the record that
/// holds a label (the forest elements' values, the values before the mass identification, ...) holds only the
/// vertices of its own value (measured: an element of a subgraph without the labelled vertex holds no label; a graph
/// whose keys vanish keeps its labels only in the fields before the mass identification), so there every label must
/// be of its rule at its vertex and at most once per occurrence per term (foreign and doubled refused, missing
/// allowed): no label anywhere in the record escapes the check. Returns the number of terms checked.
pub fn label_check(
    record: &Value,
    occurrences: &BTreeMap<i64, (String, BTreeSet<i64>)>,
) -> Result<usize> {
    let id = record["id"].as_str().unwrap_or("?");
    // (source, text, complete): keys hold every vertex, so every labelled occurrence; any other expression only the
    // vertices of its own value
    let mut sources: Vec<(String, String, bool)> = Vec::new();
    for key in record["keys"].as_array().into_iter().flatten() {
        let source = format!("key (r {}, k {})", key["r"], key["k"]);
        let text = key["value"]
            .as_str()
            .ok_or_else(|| eyre!("graph {id}: {source} without value"))?;
        sources.push((source, text.to_owned(), true));
    }
    fn walk(path: &str, value: &Value, out: &mut Vec<(String, String, bool)>) {
        match value {
            Value::String(s) if s.contains(LABEL_TEXT) => out.push((path.to_owned(), s.clone(), false)),
            Value::Array(a) => {
                for (i, x) in a.iter().enumerate() {
                    walk(&format!("{path}[{i}]"), x, out);
                }
            }
            Value::Object(o) => {
                for (k, x) in o {
                    walk(&format!("{path}.{k}"), x, out);
                }
            }
            _ => {}
        }
    }
    if let Some(o) = record.as_object() {
        for (k, x) in o {
            if k != "keys" {
                walk(k, x, &mut sources);
            }
        }
    }
    let mut checked = 0;
    for (source, text, complete) in sources {
        let value = parse_value(&text)
            .wrap_err_with(|| format!("graph {id}: {source}"))?
            .expand();
        if value.is_zero() {
            continue;
        }
        let terms: Vec<AtomView<'_>> = match value.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            t => vec![t],
        };
        for t in terms {
            checked += 1;
            let labels = term_labels(t)
                .wrap_err_with(|| format!("graph {id}: {source}: LABEL CHECK refused"))?;
            let mut per_vertex: BTreeMap<i64, i64> = BTreeMap::new();
            for ((label, v), n) in &labels {
                let Some((rule, ids)) = occurrences.get(v) else {
                    return Err(eyre!(
                        "graph {id}: {source}: LABEL CHECK refused: lab({label},{v}) names vertex {v}, not an \
                         occurrence of a labelled rule (foreign label)"
                    ));
                };
                if !ids.contains(label) {
                    return Err(eyre!(
                        "graph {id}: {source}: LABEL CHECK refused: lab({label},{v}): {label} is not a label of rule \
                         {rule} at vertex {v} (foreign label)"
                    ));
                }
                *per_vertex.entry(*v).or_default() += n;
            }
            for (v, (rule, _)) in occurrences {
                match per_vertex.get(v).copied().unwrap_or(0) {
                    1 => {}
                    0 if !complete => {}
                    0 => {
                        return Err(eyre!(
                            "graph {id}: {source}: LABEL CHECK refused: a term without a label of the occurrence at \
                             vertex {v} (rule {rule}) (missing label)"
                        ))
                    }
                    n => {
                        return Err(eyre!(
                            "graph {id}: {source}: LABEL CHECK refused: a term with {n} labels of the occurrence at \
                             vertex {v} (rule {rule}) (doubled label)"
                        ))
                    }
                }
            }
        }
    }
    Ok(checked)
}

fn map_strings(value: &mut Value, f: &mut dyn FnMut(&str) -> Result<Option<String>>) -> Result<()> {
    match value {
        Value::String(s) => {
            if let Some(new) = f(s)? {
                *s = new;
            }
        }
        Value::Array(a) => {
            for x in a {
                map_strings(x, f)?;
            }
        }
        Value::Object(o) => {
            for (_, x) in o.iter_mut() {
                map_strings(x, f)?;
            }
        }
        _ => {}
    }
    Ok(())
}

/// The text of a label head in the engine's canonical strings.
const LABEL_TEXT: &str = "::lab(";

/// Every label set to 1 in every expression string of the record (every string that holds a label head is read as
/// an expression; one that does not parse is refused), and the field `occurrence_labels` removed.
pub fn labels_set_to_one(record: &Value) -> Result<Value> {
    let id = record["id"].as_str().unwrap_or("?").to_owned();
    let mut out = record.clone();
    if let Some(o) = out.as_object_mut() {
        o.remove("occurrence_labels");
    }
    map_strings(&mut out, &mut |s: &str| {
        if !s.contains(LABEL_TEXT) {
            return Ok(None);
        }
        let atom = parse_value(s).wrap_err_with(|| format!("graph {id}: a string with a label head"))?;
        Ok(Some(
            feynkit_renorm::label_probe::labels_to_one(&atom).to_canonical_string(),
        ))
    })?;
    Ok(out)
}

/// Refused by name if a label head remains anywhere in the record (the guard before anything is summed).
pub fn refuse_remaining_labels(record: &Value) -> Result<()> {
    let id = record["id"].as_str().unwrap_or("?").to_owned();
    let mut found = None;
    map_strings(&mut record.clone(), &mut |s: &str| {
        if found.is_none() {
            if let Some(at) = s.find(LABEL_TEXT) {
                let tail: String = s[at..].chars().take(24).collect();
                found = Some(tail);
            }
        }
        Ok(None)
    })?;
    if record.get("occurrence_labels").is_some() {
        return Err(eyre!(
            "graph {id}: the field occurrence_labels remains: refused before the group sum"
        ));
    }
    match found {
        Some(text) => Err(eyre!(
            "graph {id}: a label head remains ({text:?}): labels not set to 1, refused before the group sum"
        )),
        None => Ok(()),
    }
}

/// The steps of LABELS SET TO 1 on one old record, in order: the label check against its DOT, the labels set to 1
/// (skipped only when `substitute` is false, a test of the guard), the guard.
pub fn prepare_labelled_record(
    record: &Value,
    dot_text: &str,
    table: Option<&feynkit_renorm::label_probe::LabelTable>,
    substitute: bool,
) -> Result<(Value, usize)> {
    let occurrences = labelled_occurrences(dot_text, table)?;
    let checked = label_check(record, &occurrences)?;
    let out = if substitute {
        labels_set_to_one(record)?
    } else {
        record.clone()
    };
    refuse_remaining_labels(&out)?;
    Ok((out, checked))
}

/// What one comparison wrote.
pub struct Outcome {
    /// `comparison.json`.
    pub comparison: Value,
    /// The converted old records (one JSON line each, in id order).
    pub converted: Vec<Value>,
    /// The weighted sum of the converted old records (`gammaloop.renormalize.group/1`), if every old record is `ok`.
    pub converted_group: Option<Value>,
    /// No difference, no unmatched graph, no one-to-one break, no record not compared, no flags differing.
    pub clean: bool,
    /// As `clean`, but graphs whose keys are equal by value with different check flags are allowed.
    pub equal_by_value: bool,
}

fn rel(path: &Path) -> String {
    // never a path of this machine: the file name only
    path.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// The comparison (see the module).
pub fn compare(inputs: &Inputs) -> Result<Outcome> {
    // the comparison states the BUILD's commit; the caller's is checked against it (mu_join 1 (c))
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(&inputs.tool_commit).map_err(|e| eyre!(e))?;
    let settings = bmhv_settings();
    let new_model_text = fs::read_to_string(&inputs.new_model)
        .wrap_err_with(|| format!("could not read '{}'", inputs.new_model.display()))?;
    let old_model_text = fs::read_to_string(&inputs.old_model)
        .wrap_err_with(|| format!("could not read '{}'", inputs.old_model.display()))?;
    if inputs.same_form && new_model_text != old_model_text {
        return Err(eyre!(
            "--same-form: the old model is not the new model (other bytes): refused"
        ));
    }
    let new_model = gammalooprs::uv::bmhv_order1::model(&new_model_text)?;
    let old_model = gammalooprs::uv::bmhv_order1::model(&old_model_text)?;
    let new_scheme = Scheme::from_text(&new_model_text).map_err(|e| eyre!("new model: {e}"))?;
    let old_scheme = Scheme::from_text(&old_model_text).map_err(|e| eyre!("old model: {e}"))?;
    if inputs.labels_to_one {
        if inputs.same_form {
            return Err(eyre!("--labels-to-one and --same-form exclude each other: refused"));
        }
        if new_scheme.labels.is_some() {
            return Err(eyre!(
                "--labels-to-one: the new model carries occurrence labels (the labelled records are the OLD side): refused"
            ));
        }
        // rules paired by name: a rule absent on one side is refused
        let names = |s: &Scheme| s.rules.keys().cloned().collect::<BTreeSet<String>>();
        let (n, o) = (names(&new_scheme), names(&old_scheme));
        if let Some(r) = o.difference(&n).next() {
            return Err(eyre!("--labels-to-one: rule {r} of the old model is absent from the new model: refused"));
        }
        if let Some(r) = n.difference(&o).next() {
            return Err(eyre!("--labels-to-one: rule {r} of the new model is absent from the old model: refused"));
        }
    }
    let (rename_map, laurent) = if inputs.same_form || inputs.labels_to_one {
        (None, LaurentCouplings::new())
    } else {
        let mapping: Value = serde_json::from_str(
            &fs::read_to_string(&inputs.mapping)
                .wrap_err_with(|| format!("could not read '{}'", inputs.mapping.display()))?,
        )
        .wrap_err("the rule mapping is not JSON")?;
        let (rename_map, _) =
            rule_mapping(&mapping, &old_scheme, &new_scheme).map_err(|e| eyre!("{e}"))?;
        let laurent = laurent_couplings(&mapping, &old_model, &new_model)?;
        (Some(rename_map), laurent)
    };
    let rename_old = |r: &str| -> Result<String, GroupError> {
        match &rename_map {
            None => Ok(r.to_owned()),
            Some(m) => m
                .get(r)
                .cloned()
                .ok_or_else(|| GroupError::Dot(format!("rule {r} not in the mapping"))),
        }
    };
    let identity = |r: &str| -> Result<String, GroupError> { Ok(r.to_owned()) };
    let old_form = if inputs.same_form || inputs.labels_to_one {
        NEW_KEY_FORM
    } else {
        OLD_KEY_FORM
    };

    // The comparison writes the CONVERTED old records ([`write_outcome`]), a file derived from tagged records; a
    // DIRECT input on either side is refused by name before anything is compared (so no mixed inputs either), and the
    // converted records get a tagged journal
    let mut sides = Vec::new();
    for (side, path) in [("new", &inputs.new_records), ("old", &inputs.old_records)] {
        let loaded = load_records(path)?;
        if loaded.scheme == RecordsScheme::Direct {
            return Err(eyre!(
                "REFUSED DirectInputRefused: the {side} records '{}' are of the {} method; the comparison converts tagged \
                 records only",
                path.display(),
                feynkit_renorm::direct_completion::DIRECT_SCHEME
            ));
        }
        sides.push(loaded.records);
    }
    let old_records = sides.pop().expect("two sides");
    let new_records = sides.pop().expect("two sides");
    let new_dots = find_dots(&inputs.new_dots)?;
    let old_dots = find_dots(&inputs.old_dots)?;
    let new_group: Value = serde_json::from_str(
        &fs::read_to_string(&inputs.new_group)
            .wrap_err_with(|| format!("could not read '{}'", inputs.new_group.display()))?,
    )
    .wrap_err("the group record is not JSON")?;

    // Every record and the group record are admitted against THEIR OWN model before anything is read (a raw record
    // of a model with an index-model block, labelled or not, a record without the stamp of such a model, a record
    // contracted for another block, a record holding a label head: refused by name)
    let new_index = gammalooprs::uv::multiplet_guard::index_model_fingerprint(&new_model);
    let old_index = gammalooprs::uv::multiplet_guard::index_model_fingerprint(&old_model);
    // In the probe's mode (`--labels-to-one`) the OLD records are labelled BY DESIGN: they are admitted after the
    // label check and the labels set to 1, on exactly what is compared (below); a label head left there is still
    // refused by name (`LabelHead`, and `refuse_remaining_labels` before the sum). Without the flag a labelled record
    // is refused here.
    for (side, records, index) in [
        ("new", &new_records, &new_index),
        ("old", &old_records, &old_index),
    ] {
        if side == "old" && inputs.labels_to_one {
            continue;
        }
        for record in records.values() {
            feynkit_renorm::record_admission::admit_record(index.as_deref(), record)
                .map_err(|refusal| eyre!("the {side} records: {refusal}"))?;
        }
    }
    feynkit_renorm::record_admission::admit_record(new_index.as_deref(), &new_group)
        .map_err(|refusal| eyre!("the group record: {refusal}"))?;

    for (id, record) in &new_records {
        if record["status"].as_str() == Some("ok")
            && record["key_form"].as_str() != Some(NEW_KEY_FORM)
        {
            return Err(eyre!(
                "new graph {id}: key form {}, not {NEW_KEY_FORM}",
                record["key_form"]
            ));
        }
    }
    if new_group["key_form"].as_str() != Some(NEW_KEY_FORM) {
        return Err(eyre!(
            "the group record has key form {}, not {NEW_KEY_FORM}",
            new_group["key_form"]
        ));
    }

    // contents; a record without its DOT is unmatched
    type ContentKey = (String, u64, Option<i64>);
    let mut problems: Vec<Value> = Vec::new();
    let mut by_content_new: BTreeMap<ContentKey, Vec<String>> = BTreeMap::new();
    let mut by_content_old: BTreeMap<ContentKey, Vec<String>> = BTreeMap::new();
    let mut no_dot_new = Vec::new();
    let mut no_dot_old = Vec::new();
    for (id, record) in &new_records {
        let Some(path) = new_dots.get(id) else {
            no_dot_new.push(id.clone());
            continue;
        };
        let (key, sf, sign, loops) = content_of(path, &new_scheme, &identity)?;
        if record["loops"].as_u64() != Some(loops as u64) {
            problems.push(json!({"graph": id, "side": "new", "problem": "the record's loop count is not its DOT's"}));
        }
        by_content_new
            .entry((key, sf, sign))
            .or_default()
            .push(id.clone());
    }
    for (id, record) in &old_records {
        let Some(path) = old_dots.get(id) else {
            no_dot_old.push(id.clone());
            continue;
        };
        let (key, sf, sign, loops) = content_of(path, &new_scheme, &rename_old)?;
        if record["loops"].as_u64() != Some(loops as u64) {
            problems.push(json!({"graph": id, "side": "old", "problem": "the record's loop count is not its DOT's"}));
        }
        by_content_old
            .entry((key, sf, sign))
            .or_default()
            .push(id.clone());
    }

    // conversion of every old record (a refusal is reported per graph); LABELS SET TO 1: the label check, the labels
    // set to 1 and the guard on every old record first, a failure refuses the comparison
    let mut converted: BTreeMap<String, Value> = BTreeMap::new();
    let mut conversion_errors: BTreeMap<String, String> = BTreeMap::new();
    let mut label_terms_checked = 0usize;
    let mut labelled_records = 0usize;
    let mut old_admitted = 0usize;
    let mut prepared: BTreeMap<String, Value> = BTreeMap::new();
    if inputs.labels_to_one {
        for (id, record) in &old_records {
            if record["status"].as_str() == Some("ok")
                && record["key_form"].as_str() != Some(NEW_KEY_FORM)
            {
                return Err(eyre!(
                    "graph {id}: key form {}, not {NEW_KEY_FORM} (--labels-to-one): refused",
                    record["key_form"]
                ));
            }
            let path = old_dots
                .get(id)
                .ok_or_else(|| eyre!("graph {id}: no DOT, so no label check (--labels-to-one): refused"))?;
            let dot_text = fs::read_to_string(path)
                .wrap_err_with(|| format!("could not read '{}'", path.display()))?;
            let (out, checked) =
                prepare_labelled_record(record, &dot_text, old_scheme.labels.as_ref(), true)?;
            // THE admission on the record as it is compared: labels set to 1, occurrence_labels removed
            feynkit_renorm::record_admission::admit_record(old_index.as_deref(), &out)
                .map_err(|refusal| eyre!("the old records (labels set to 1): {refusal}"))?;
            old_admitted += 1;
            if !labelled_occurrences(&dot_text, old_scheme.labels.as_ref())?.is_empty() {
                labelled_records += 1;
            }
            label_terms_checked += checked;
            prepared.insert(id.clone(), out);
        }
        // NO OLD RECORD ESCAPES the admission in this mode: every record read was prepared AND admitted (whatever its
        // status, with or without a labelled occurrence in its DOT; a record without a DOT was refused above), and
        // only prepared records are compared and summed below
        if old_admitted != old_records.len() || prepared.len() != old_records.len() {
            return Err(eyre!(
                "--labels-to-one: {old_admitted} old records admitted, {} prepared, {} read: refused",
                prepared.len(),
                old_records.len()
            ));
        }
    }
    for (id, record) in &old_records {
        let outcome = if inputs.labels_to_one {
            Ok(prepared[id].clone())
        } else if inputs.same_form {
            if record["status"].as_str() == Some("ok")
                && record["key_form"].as_str() != Some(NEW_KEY_FORM)
            {
                Err(eyre!(
                    "graph {id}: key form {}, not {NEW_KEY_FORM} (--same-form)",
                    record["key_form"]
                ))
            } else {
                Ok(record.clone())
            }
        } else {
            convert_record(&settings, &old_model, &laurent, record)
        };
        match outcome {
            Ok(c) => {
                converted.insert(id.clone(), c);
            }
            Err(e) => {
                conversion_errors.insert(id.clone(), format!("{e:#}"));
            }
        }
    }

    // the accepted Laurent renamings that occur in the old records
    let laurent_used: BTreeMap<String, String> = laurent
        .iter()
        .filter_map(|(o, n)| n.as_ref().ok().map(|n| (o.clone(), n.clone())))
        .filter(|(o, _)| {
            old_records.values().any(|r| {
                r["keys"].as_array().into_iter().flatten().any(|k| {
                    k["value"].as_str().is_some_and(|t| {
                        parse_value(t).is_ok_and(|v| {
                            v.contains_symbol(symbolica::symbol!(format!("UFO::{o}")))
                        })
                    })
                })
            })
        })
        .collect();
    let contents: BTreeSet<ContentKey> = by_content_new
        .keys()
        .chain(by_content_old.keys())
        .cloned()
        .collect();
    let mut graphs = Vec::new();
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    let mut matched_old: BTreeSet<String> = BTreeSet::new();
    for content in &contents {
        let n = by_content_new.get(content).cloned().unwrap_or_default();
        let o = by_content_old.get(content).cloned().unwrap_or_default();
        if n.len() > 1 || o.len() > 1 {
            *counts.entry("one_to_one_break").or_default() += 1;
            for id in &n {
                graphs.push(
                    json!({"id": id, "old_id": Value::Null, "status": "one_to_one_break",
                    "old_ids_of_this_content": o, "new_ids_of_this_content": n}),
                );
            }
            if n.is_empty() {
                graphs.push(json!({"id": Value::Null, "old_ids_of_this_content": o, "status": "one_to_one_break"}));
            }
            continue;
        }
        match (n.first(), o.first()) {
            (Some(id), None) => {
                *counts.entry("missing").or_default() += 1;
                graphs.push(json!({"id": id, "old_id": Value::Null, "status": "missing",
                    "reason": "no old graph of this content"}));
            }
            (None, Some(old_id)) => {
                *counts.entry("missing").or_default() += 1;
                graphs.push(
                    json!({"id": Value::Null, "old_id": old_id, "status": "missing",
                    "reason": "no new graph of this content"}),
                );
            }
            (Some(id), Some(old_id)) => {
                matched_old.insert(old_id.clone());
                let (new, old) = (&new_records[id], &old_records[old_id]);
                let entry = compare_pair(
                    &settings,
                    &new_model,
                    id,
                    old_id,
                    new,
                    old,
                    converted.get(old_id),
                    conversion_errors.get(old_id),
                )?;
                *counts
                    .entry(match entry["status"].as_str() {
                        Some("equal") => "equal",
                        Some("different") => "different",
                        Some("equal_keys_flags_differ") => "equal_keys_flags_differ",
                        _ => "not_compared",
                    })
                    .or_default() += 1;
                graphs.push(entry);
            }
            (None, None) => unreachable!("a content of no graph"),
        }
    }
    for id in &no_dot_new {
        *counts.entry("missing").or_default() += 1;
        graphs.push(json!({"id": id, "old_id": Value::Null, "status": "missing", "reason": "no DOT of this graph"}));
    }
    for id in &no_dot_old {
        *counts.entry("missing").or_default() += 1;
        graphs.push(json!({"id": Value::Null, "old_id": id, "status": "missing", "reason": "no DOT of this graph"}));
    }
    let matched = counts.get("equal").copied().unwrap_or(0)
        + counts.get("equal_keys_flags_differ").copied().unwrap_or(0)
        + counts.get("different").copied().unwrap_or(0)
        + counts.get("not_compared").copied().unwrap_or(0);

    // the group: the converted old records summed by the engine's group sum at the new group's order
    let order = new_group["order"]
        .as_i64()
        .ok_or_else(|| eyre!("the group record has no order"))?;
    let old_ok: Vec<&Value> = converted
        .values()
        .filter(|r| r["status"].as_str() == Some("ok"))
        .collect();
    let all_old_converted = conversion_errors.is_empty() && old_ok.len() == old_records.len();
    let (group, converted_group) = if all_old_converted {
        if inputs.labels_to_one {
            // the guard once more on exactly what is summed
            for r in &old_ok {
                refuse_remaining_labels(r)?;
            }
        }
        let sum: GroupSum = group_sum(&old_ok, Some(order), &settings, &new_model)?;
        let mut doc = sum.document();
        if inputs.labels_to_one {
            doc["labels_set_to_one"] = json!(true);
        } else if !inputs.same_form {
            doc["converted_from"] = json!({"key_form": OLD_KEY_FORM});
        }
        let new_keys = record_keys(&new_group)?;
        let keys = compare_keys(&settings, &new_model, &new_keys, &sum.keys)?;
        let equal = keys.iter().all(|k| k["status"] == "equal");
        let weights_old: BTreeMap<i64, (usize, i64)> =
            sum.members.iter().fold(BTreeMap::new(), |mut m, g| {
                let e = m
                    .entry(g["loops"].as_i64().unwrap_or(-1))
                    .or_insert((0, g["weight"].as_i64().unwrap_or(0)));
                e.0 += 1;
                m
            });
        let weights_new: BTreeMap<i64, (usize, i64)> = new_group["graphs"]
            .as_array()
            .into_iter()
            .flatten()
            .fold(BTreeMap::new(), |mut m, g| {
                let e = m
                    .entry(g["loops"].as_i64().unwrap_or(-1))
                    .or_insert((0, g["weight"].as_i64().unwrap_or(0)));
                e.0 += 1;
                m
            });
        let per_loops = |w: &BTreeMap<i64, (usize, i64)>| -> Vec<Value> {
            w.iter()
                .map(|(l, (n, wt))| json!({"loops": l, "graphs": n, "weight": wt}))
                .collect()
        };
        (
            json!({
                "status": if equal { "equal" } else { "different" },
                "order": order,
                "keys": keys,
                "new_graphs": new_group["graphs"].as_array().map_or(0, |g| g.len()),
                "old_graphs": sum.members.len(),
                "new_per_loops": per_loops(&weights_new),
                "old_per_loops": per_loops(&weights_old),
            }),
            Some(doc),
        )
    } else {
        (
            json!({"status": "not_compared",
                "reason": "not every old record is ok and converted",
                "conversion_errors": conversion_errors.len(),
                "old_not_ok": old_records.len() - old_ok.len()}),
            None,
        )
    };

    let equal_by_value = !counts.contains_key("different")
        && !counts.contains_key("missing")
        && !counts.contains_key("one_to_one_break")
        && !counts.contains_key("not_compared")
        && problems.is_empty()
        && group["status"] == "equal";
    let flags_differ = counts.get("equal_keys_flags_differ").copied().unwrap_or(0);
    let clean = equal_by_value && flags_differ == 0;
    let status = if clean {
        "equal".to_owned()
    } else if equal_by_value {
        format!("equal by value, flags differ in {flags_differ} graphs")
    } else {
        "different".to_owned()
    };
    let comparison = json!({
        "schema": COMPARISON_SCHEMA,
        "tool": format!("gammaloop-compare-records (gammaloop-api) at {tool_commit}"),
        "tool_commit": tool_commit,
        "generated_utc": utc_now(),
        "new": {"records": rel(&inputs.new_records), "group": rel(&inputs.new_group),
                "model": rel(&inputs.new_model), "key_form": NEW_KEY_FORM, "graphs": new_records.len()},
        "old": {"records": rel(&inputs.old_records), "model": rel(&inputs.old_model),
                "key_form": old_form, "graphs": old_records.len()},
        "same_form": inputs.same_form,
        "labels_to_one": inputs.labels_to_one,
        "model_sha256": {"new": feynkit_renorm::group_graphs::sha256_hex(new_model_text.as_bytes()),
                         "old": feynkit_renorm::group_graphs::sha256_hex(old_model_text.as_bytes())},
        "label_check": if inputs.labels_to_one {
            json!({"old_records": old_records.len(), "old_records_admitted": old_admitted,
                   "with_labelled_occurrences": labelled_records,
                   "terms_checked": label_terms_checked,
                   "old_carrier": old_scheme.labels.as_ref().map(|t| t.carrier.number()),
                   "rule": "every term of every expanded key: exactly one label of each labelled occurrence of its graph \
                            (DOT), each label of its rule; then every label set to 1 and occurrence_labels removed; a \
                            remaining label head refused; all before the group sum"})
        } else {
            Value::Null
        },
        "rule_mapping": if inputs.same_form {
            json!("none: --same-form (same model bytes, the same rule names, records compared as written)")
        } else if inputs.labels_to_one {
            json!("none: --labels-to-one (rules paired by name; a rule absent on one side refused)")
        } else {
            json!(rel(&inputs.mapping))
        },
        "laurent_couplings": {
            "rule": "an old coupling with a Laurent block (kept as its symbol by the engine) renamed to the new model's \
                     coupling the rule mapping pairs it with, when their Laurent blocks are equal by value in the input \
                     parameters",
            "accepted": laurent_used.iter().map(|(o, n)| json!({"old": o, "new": n})).collect::<Vec<_>>(),
        },
        "matching": "content key of feynkit_renorm::group_graphs (vertex rules and roles, lines by particle and \
                     direction, external legs) with symmetry factor and Wick sign; old rules renamed by the rule mapping",
        "equality": "per key (r, k): expanded difference zero, or equal up to renamings of summed labels \
                     (feynkit_renorm::summed_labels::equal), or difference zero in the scheme's canonical form, or that \
                     difference exactly zero by the exact reduction onto the antisymmetrised gamma basis \
                     (gammalooprs::uv::exact_zero; open spinor lines)",
        "counts": {
            "matched": matched,
            "equal": counts.get("equal").copied().unwrap_or(0),
            "equal_keys_flags_differ": flags_differ,
            "different": counts.get("different").copied().unwrap_or(0),
            "not_compared": counts.get("not_compared").copied().unwrap_or(0),
            "missing": counts.get("missing").copied().unwrap_or(0),
            "one_to_one_break": counts.get("one_to_one_break").copied().unwrap_or(0),
            "old_unmatched": old_records.len() - matched_old.len(),
        },
        "problems": problems,
        "graphs": graphs,
        "group": group,
        "status": status,
    });
    let mut converted_lines: Vec<Value> = converted.into_values().collect();
    for (id, error) in conversion_errors {
        converted_lines.push(json!({"id": id, "status": "not_converted", "error": error}));
    }
    Ok(Outcome {
        comparison,
        converted: converted_lines,
        converted_group,
        clean,
        equal_by_value,
    })
}

#[allow(clippy::too_many_arguments)]
fn compare_pair(
    settings: &UVgenerationSettings,
    model: &Model,
    id: &str,
    old_id: &str,
    new: &Value,
    old: &Value,
    converted: Option<&Value>,
    conversion_error: Option<&String>,
) -> Result<Value> {
    let (sn, so) = (
        new["status"].as_str().unwrap_or("?"),
        old["status"].as_str().unwrap_or("?"),
    );
    if sn != "ok" || so != "ok" {
        return Ok(json!({"id": id, "old_id": old_id, "status": "not_compared",
            "reason": "a record is not ok", "new_status": sn, "old_status": so}));
    }
    if let Some(error) = conversion_error {
        return Ok(json!({"id": id, "old_id": old_id, "status": "not_compared",
            "reason": "the old record does not convert", "error": error}));
    }
    let converted = converted.ok_or_else(|| eyre!("graph {old_id}: no converted record"))?;
    let checks_equal = new["checks"] == old["checks"];
    let keys = compare_keys(
        settings,
        model,
        &record_keys(new)?,
        &record_keys(converted)?,
    )?;
    let keys_equal = keys.iter().all(|k| k["status"] == "equal");
    let status = match (keys_equal, checks_equal) {
        (true, true) => "equal",
        (true, false) => "equal_keys_flags_differ",
        (false, _) => "different",
    };
    let mut entry = json!({
        "id": id, "old_id": old_id,
        "status": status,
        "loops": new["loops"],
        "checks_equal": checks_equal,
        "keys": keys,
    });
    if !checks_equal {
        entry["checks_new"] = new["checks"].clone();
        entry["checks_old"] = old["checks"].clone();
    }
    Ok(entry)
}

fn utc_now() -> String {
    chrono::Utc::now().format("%Y-%m-%dT%H:%M:%SZ").to_string()
}

/// Writes `comparison.json`, the converted old records (with their tagged journal) and their weighted sum into `out`.
pub fn write_outcome(
    outcome: &Outcome,
    out: &Path,
    comparison: &str,
    records: &str,
    group: &str,
) -> Result<()> {
    fs::create_dir_all(out)?;
    fs::write(
        out.join(comparison),
        serde_json::to_string_pretty(&outcome.comparison)? + "\n",
    )?;
    let mut text = String::new();
    for line in &outcome.converted {
        text.push_str(&serde_json::to_string(line)?);
        text.push('\n');
    }
    fs::write(out.join(records), text)?;
    // the converted records are derived from tagged records only ([`compare`] refuses a direct input): their journal
    // is ONE tagged `begin` line naming the tool
    feynkit_renorm::direct_completion::write_derived_tagged_journal(&out.join(records), "gammaloop-compare-records")?;
    if let Some(doc) = &outcome.converted_group {
        fs::write(out.join(group), serde_json::to_string(doc)? + "\n")?;
    }
    Ok(())
}

/// Two GROUP records of the engine's key form compared key by key, by value (the rule of [`values_equal`]), with
/// their legs (particle by momentum index): the comparison of a relabelled record with a directly computed one.
/// `clean` = every key equal and the same legs.
pub fn compare_group_records(
    model_path: &Path,
    new: &Value,
    old: &Value,
    tool_commit: &str,
) -> Result<(Value, bool)> {
    // the comparison states the BUILD's commit; the caller's is checked against it (mu_join 1 (c))
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(tool_commit).map_err(|e| eyre!(e))?;
    let settings = bmhv_settings();
    let model = load_model(model_path)?;
    let index = gammalooprs::uv::multiplet_guard::index_model_fingerprint(&model);
    for (side, g) in [("new", new), ("old", old)] {
        feynkit_renorm::record_admission::admit_record(index.as_deref(), g)
            .map_err(|refusal| eyre!("the {side} group record: {refusal}"))?;
    }
    for (side, g) in [("new", new), ("old", old)] {
        if g["key_form"].as_str() != Some(NEW_KEY_FORM) {
            return Err(eyre!(
                "the {side} group record has key form {}, not {NEW_KEY_FORM}",
                g["key_form"]
            ));
        }
    }
    let legs = |g: &Value| -> Vec<(u64, String)> {
        let mut v: Vec<(u64, String)> = g["legs"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|l| {
                (
                    l["momentum"].as_u64().unwrap_or(u64::MAX),
                    l["particle"].as_str().unwrap_or("").to_owned(),
                )
            })
            .collect();
        v.sort();
        v
    };
    let same_legs = legs(new) == legs(old);
    // a record that states a refusal or a time limit has no keys: two such lists are no equal values
    for (side, g) in [("new", new), ("old", old)] {
        if g.get("status").is_some_and(|s| s != "ok") {
            return Err(eyre!("REFUSED [RecordNotOk]: the {side} record has the status {}: no value to compare", g["status"]));
        }
    }
    let keys = compare_keys(&settings, &model, &record_keys(new)?, &record_keys(old)?)?;
    let equal = keys.iter().all(|k| k["status"] == "equal");
    let nonzero = new["keys"].as_array().is_some_and(|k| !k.is_empty());
    let doc = json!({
        "schema": COMPARISON_SCHEMA,
        "mode": "group records only",
        "tool_commit": tool_commit,
        "generated_utc": utc_now(),
        "legs_equal": same_legs,
        "new_legs": legs(new).into_iter().map(|(m, p)| json!({"momentum": m, "particle": p})).collect::<Vec<_>>(),
        "old_legs": legs(old).into_iter().map(|(m, p)| json!({"momentum": m, "particle": p})).collect::<Vec<_>>(),
        "new_keys": new["keys"].as_array().map_or(0, |k| k.len()),
        "old_keys": old["keys"].as_array().map_or(0, |k| k.len()),
        "new_is_zero": !nonzero,
        "old_relabelled_from": old["relabelled_from"],
        "keys": keys,
        "status": if equal && same_legs { "equal" } else { "different" },
    });
    Ok((doc, equal && same_legs))
}

// ---------------------------------------------------------------------------------------------------------------------
// TRACE COUNTS (rung P's cost test)
// ---------------------------------------------------------------------------------------------------------------------

/// One arm of the trace comparison: a run of the engine with `--workflow-trace`.
pub struct TraceArm {
    pub name: String,
    /// The workflow trace (`gammaloop.workflow_trace/1`, one JSON line per stage of every forest node).
    pub trace: PathBuf,
    /// The DOT files of the run's graphs (file stem = graph id).
    pub dots: PathBuf,
    /// The model of the run.
    pub model: PathBuf,
    /// The run's records (their bytes per graph are reported), if given.
    pub records: Option<PathBuf>,
}

/// The per-graph counts tested for equality (stage.field; `stage.lines` is the number of trace lines of the stage,
/// i.e. of forest nodes): no `*_cumulative` field, no time, no byte count, no resident memory.
pub const TRACE_TEST_FIELDS: &[&str] = &[
    "collect.lines",
    "collect.terms_in",
    "collect.terms_out",
    "collect.extra.loop_tensors",
    "collect.extra.prefactors",
    "algebra.lines",
    "algebra.terms_in",
    "algebra.terms_out",
    "algebra.memo_hits",
    "algebra.memo_misses",
    "algebra.extra.monomials",
    "algebra.extra.open_slot_monomials",
    "algebra.extra.open_slot_memo_misses",
    "algebra.extra.open_slot_memo_hits",
    "algebra.extra.fallback_terms",
    "algebra.extra.zero_terms",
    "tensor_reduce.lines",
    "tensor_reduce.terms_in",
    "tensor_reduce.terms_out",
    "tensor_reduce.memo_hits",
    "tensor_reduce.memo_misses",
    "integrate.extra.integrals",
    "integrate.extra.integrals_memo_hits",
];

fn trace_sums(path: &Path) -> Result<BTreeMap<String, BTreeMap<String, f64>>> {
    let text = fs::read_to_string(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    let mut out: BTreeMap<String, BTreeMap<String, f64>> = BTreeMap::new();
    for (n, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let v: Value = serde_json::from_str(line)
            .wrap_err_with(|| format!("{} line {}: not JSON", path.display(), n + 1))?;
        let (Some(graph), Some(stage)) = (v["graph"].as_str(), v["stage"].as_str()) else {
            return Err(eyre!("{} line {}: no graph or stage", path.display(), n + 1));
        };
        let sums = out.entry(graph.to_owned()).or_default();
        *sums.entry(format!("{stage}.lines")).or_default() += 1.0;
        let mut add = |prefix: &str, obj: &serde_json::Map<String, Value>| {
            for (k, x) in obj {
                if k.ends_with("_cumulative") {
                    continue;
                }
                if let Some(f) = x.as_f64() {
                    *sums.entry(format!("{prefix}{k}")).or_default() += f;
                }
            }
        };
        if let Some(obj) = v.as_object() {
            add(&format!("{stage}."), obj);
        }
        if let Some(extra) = v["extra"].as_object() {
            add(&format!("{stage}.extra."), extra);
        }
    }
    Ok(out)
}

/// The bytes of each record's line of a records file, read through the scheme its journal's `begin` line declares
/// (`SchemeUndeclared` without one; a direct run checked complete before any line is parsed).
fn record_bytes(path: &Path) -> Result<BTreeMap<String, usize>> {
    let (_, text) =
        feynkit_renorm::records_read::read_records_text(path).map_err(|refusal| eyre!("REFUSED {refusal}"))?;
    let mut out = BTreeMap::new();
    for line in text.lines() {
        if line.trim().is_empty() {
            continue;
        }
        let v: Value = serde_json::from_str(line)?;
        if let Some(id) = v["id"].as_str() {
            out.insert(id.to_owned(), line.len());
        }
    }
    Ok(out)
}

/// The per-graph trace counts of several arms, graphs paired by content (content key, symmetry factor, Wick sign);
/// on every graph of the reference that holds one of `rules` (a LABELLED graph), each arm of `equal` must have the
/// reference's value of every field of [`TRACE_TEST_FIELDS`]; every other arm, field, the CPU seconds (the trace's
/// stage times summed, one thread) and the record bytes are reported. Returns the document and whether every
/// `equal` arm passed. A content held by two graphs of one arm, or missing in an arm, is refused.
pub fn trace_counts(
    arms: &[TraceArm],
    reference: &str,
    equal: &[String],
    rules: &[String],
) -> Result<(Value, bool)> {
    type ContentKey = (String, u64, Option<i64>);
    let identity = |r: &str| -> Result<String, GroupError> { Ok(r.to_owned()) };
    #[allow(clippy::type_complexity)]
    let mut per_arm: BTreeMap<String, BTreeMap<ContentKey, (String, Vec<String>, Vec<Value>)>> = BTreeMap::new();
    let mut sums: BTreeMap<String, BTreeMap<String, BTreeMap<String, f64>>> = BTreeMap::new();
    let mut bytes: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
    for arm in arms {
        let text = fs::read_to_string(&arm.model)
            .wrap_err_with(|| format!("could not read '{}'", arm.model.display()))?;
        let scheme = Scheme::from_text(&text).map_err(|e| eyre!("arm {}: {e}", arm.name))?;
        let mut by_content = BTreeMap::new();
        for (id, path) in find_dots(&arm.dots)? {
            let dot_text = fs::read_to_string(&path)?;
            let parsed = dot::parse(&dot_text).map_err(|e| eyre!("{}: {e}", path.display()))?;
            let mut graph_rules: Vec<String> = parsed
                .nodes
                .iter()
                .filter_map(|(_, at)| at.get("interaction").cloned())
                .collect();
            graph_rules.sort();
            let c = content_key(&parsed, &scheme, &identity).map_err(|e| eyre!("{}: {e}", path.display()))?;
            let key = (c.key, c.symmetry_factor, c.sign);
            // the DOT's graph name is the record and trace id
            let gid = parsed.graph.get("feynkit_name").cloned().unwrap_or(id);
            let topology = vertex_topology(&parsed, rules);
            if by_content.insert(key, (gid.clone(), graph_rules, topology)).is_some() {
                return Err(eyre!("arm {}: two graphs of one content (one of them {gid})", arm.name));
            }
        }
        sums.insert(arm.name.clone(), trace_sums(&arm.trace)?);
        if let Some(r) = &arm.records {
            bytes.insert(arm.name.clone(), record_bytes(r)?);
        }
        per_arm.insert(arm.name.clone(), by_content);
    }
    let refs = per_arm
        .get(reference)
        .ok_or_else(|| eyre!("no arm named {reference}"))?;
    for (name, m) in &per_arm {
        let a: BTreeSet<&ContentKey> = m.keys().collect();
        let b: BTreeSet<&ContentKey> = refs.keys().collect();
        if a != b {
            return Err(eyre!(
                "arm {name}: {} graphs whose content the reference {reference} has not, {} the other way (refused)",
                a.difference(&b).count(),
                b.difference(&a).count()
            ));
        }
    }
    let mut graphs = Vec::new();
    let mut pass = true;
    let mut differences = 0usize;
    let mut totals: BTreeMap<String, BTreeMap<&str, f64>> = BTreeMap::new();
    for (content, (ref_id, graph_rules, topology)) in refs {
        let labelled: Vec<&String> = graph_rules.iter().filter(|r| rules.iter().any(|x| x == *r)).collect();
        let mut entry = serde_json::Map::new();
        entry.insert("content_sha256".into(), json!(feynkit_renorm::group_graphs::sha256_hex(content.0.as_bytes())));
        entry.insert("labelled_rules".into(), json!(labelled));
        entry.insert("labelled_vertices".into(), json!(topology));
        let mut arms_json = serde_json::Map::new();
        let ref_sums = sums[reference].get(ref_id).cloned().unwrap_or_default();
        for arm in arms {
            let (gid, _, _) = &per_arm[&arm.name][content];
            let s = sums[&arm.name].get(gid).cloned().unwrap_or_default();
            let cpu: f64 = s
                .iter()
                .filter(|(k, _)| k.ends_with(".seconds") && k.split('.').count() == 2)
                .map(|(_, v)| v)
                .sum();
            let rb = bytes.get(&arm.name).and_then(|b| b.get(gid)).copied();
            let t = totals.entry(arm.name.clone()).or_default();
            *t.entry("cpu_seconds_all").or_default() += cpu;
            *t.entry("record_bytes_all").or_default() += rb.unwrap_or(0) as f64;
            if !labelled.is_empty() {
                *t.entry("cpu_seconds_labelled").or_default() += cpu;
                *t.entry("record_bytes_labelled").or_default() += rb.unwrap_or(0) as f64;
                *t.entry("labelled_graphs").or_default() += 1.0;
            }
            let mut fields = serde_json::Map::new();
            let mut diff = Vec::new();
            for f in TRACE_TEST_FIELDS {
                let x = s.get(*f).copied().unwrap_or(0.0);
                fields.insert((*f).into(), json!(x));
                let y = ref_sums.get(*f).copied().unwrap_or(0.0);
                if arm.name != reference && x != y {
                    diff.push(json!({"field": f, "reference": y, "arm": x}));
                }
            }
            if equal.contains(&arm.name) && !labelled.is_empty() && !diff.is_empty() {
                pass = false;
                differences += 1;
            }
            arms_json.insert(
                arm.name.clone(),
                json!({"id": gid, "cpu_seconds": cpu, "record_bytes": rb, "fields": fields,
                       "differences_from_reference": diff}),
            );
        }
        entry.insert("arms".into(), Value::Object(arms_json));
        graphs.push(Value::Object(entry));
    }
    let doc = json!({
        "schema": "mu_probe.trace_counts/1",
        "reference": reference,
        "equal_arms": equal,
        "labelled_rules": rules,
        "test_fields": TRACE_TEST_FIELDS,
        "pairing": "content key of feynkit_renorm::group_graphs with symmetry factor and Wick sign",
        "cpu_seconds": "the trace's stage seconds summed per graph (one thread)",
        "labelled_graphs": graphs.iter().filter(|g| g["labelled_rules"].as_array().is_some_and(|a| !a.is_empty())).count(),
        "graphs_with_differences_in_equal_arms": differences,
        "pass": pass,
        "totals": totals,
        "graphs": graphs,
    });
    Ok((doc, pass))
}

// ---------------------------------------------------------------------------------------------------------------------
// RUN CHECK: the records and the log of one engine run against a reference run's log
// ---------------------------------------------------------------------------------------------------------------------

/// The warning kinds of an engine log: per line with `WARNING :` (or ` WARN `), the logging module and the first 96
/// characters of the message with every digit replaced by `#`.
pub fn warning_kinds(path: &Path) -> Result<BTreeMap<String, usize>> {
    use std::io::BufRead;
    let file = fs::File::open(path).wrap_err_with(|| format!("could not open '{}'", path.display()))?;
    let mut out: BTreeMap<String, usize> = BTreeMap::new();
    for line in std::io::BufReader::new(file).lines() {
        let line = line?;
        let start = match (line.find("WARNING :"), line.find(" WARN ")) {
            (Some(at), _) => at + "WARNING :".len(),
            (None, Some(at)) => at + " WARN ".len(),
            (None, None) => continue,
        };
        let module = line
            .find('@')
            .and_then(|m| line[m..].split_whitespace().next())
            .unwrap_or("?")
            .to_owned();
        let message: String = line[start..]
            .chars()
            .take(96)
            .map(|c| if c.is_ascii_digit() { '#' } else { c })
            .collect();
        *out.entry(format!("{module} {}", message.trim())).or_default() += 1;
    }
    Ok(out)
}

/// The check of one run: every record `ok` and of the key form [`NEW_KEY_FORM`]; the log's summary line
/// (`Wrote the records of N graphs (F failed, R refused, ...)`) with no failure and no refusal; the warning kinds of
/// the log, and those absent from the reference log. Returns the document and whether the run passed.
pub fn run_check(records: &Path, log: &Path, reference_log: Option<&Path>) -> Result<(Value, bool)> {
    let recs = read_records(records)?;
    let not_ok: Vec<&String> = recs
        .iter()
        .filter(|(_, r)| r["status"].as_str() != Some("ok"))
        .map(|(id, _)| id)
        .collect();
    let other_form: Vec<&String> = recs
        .iter()
        .filter(|(_, r)| r["status"].as_str() == Some("ok") && r["key_form"].as_str() != Some(NEW_KEY_FORM))
        .map(|(id, _)| id)
        .collect();
    let text = fs::read_to_string(log).wrap_err_with(|| format!("could not read '{}'", log.display()))?;
    let summary = text
        .lines()
        .rev()
        .find(|l| l.contains("Wrote the records of"))
        .map(|l| l[l.find("Wrote the records of").unwrap_or(0)..].to_owned());
    let count = |word: &str| -> Option<u64> {
        let s = summary.as_ref()?;
        let at = s.find(&format!(" {word}"))?;
        s[..at].rsplit(|c: char| !c.is_ascii_digit()).next()?.parse().ok()
    };
    let (failed, refused) = (count("failed"), count("refused"));
    let kinds = warning_kinds(log)?;
    let reference = reference_log.map(warning_kinds).transpose()?;
    let new_kinds: Vec<&String> = match &reference {
        Some(r) => kinds.keys().filter(|k| !r.contains_key(*k)).collect(),
        None => Vec::new(),
    };
    let pass = not_ok.is_empty()
        && other_form.is_empty()
        && failed == Some(0)
        && refused == Some(0)
        && new_kinds.is_empty()
        && !recs.is_empty();
    let doc = json!({
        "schema": "mu_probe.run_check/1",
        "records": recs.len(),
        "not_ok": not_ok,
        "not_of_key_form": other_form,
        "log_summary": summary,
        "failed": failed,
        "refused": refused,
        "warning_kinds": kinds,
        "warning_kinds_absent_from_reference": new_kinds,
        "pass": pass,
    });
    Ok((doc, pass))
}

/// Per vertex of one of `rules` in a parsed DOT: its id, rule, number of self-loops, and the other vertices it shares
/// two or more lines with (the places where rows of one rule can coincide once the graph contracts its legs).
fn vertex_topology(parsed: &dot::DotGraph, rules: &[String]) -> Vec<Value> {
    let mut rule_of: BTreeMap<&str, (&str, &str)> = BTreeMap::new();
    for (node, at) in &parsed.nodes {
        if let Some(r) = at.get("interaction") {
            rule_of.insert(node.as_str(), (r.as_str(), at.get("id").map_or("?", String::as_str)));
        }
    }
    let mut out = Vec::new();
    for (node, (rule, id)) in &rule_of {
        if !rules.iter().any(|r| r == rule) {
            continue;
        }
        let mut self_loops = 0;
        let mut neighbours: BTreeMap<&str, usize> = BTreeMap::new();
        for (a, b, _) in &parsed.edges {
            let (a, b) = (a.as_str(), b.as_str());
            if !rule_of.contains_key(a) || !rule_of.contains_key(b) {
                continue;
            }
            if a == *node && b == *node {
                self_loops += 1;
            } else if a == *node {
                *neighbours.entry(rule_of[b].1).or_default() += 1;
            } else if b == *node {
                *neighbours.entry(rule_of[a].1).or_default() += 1;
            }
        }
        let multiple: Vec<&str> = neighbours.iter().filter(|(_, n)| **n >= 2).map(|(v, _)| *v).collect();
        out.push(json!({"vertex": id, "rule": rule, "self_loops": self_loops, "multiple_lines_to": multiple}));
    }
    out
}
