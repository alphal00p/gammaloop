//! `gammaloop-multiplet-guard`: the tools around the engine's guards ([`gammalooprs::uv::multiplet_guard`]). Every
//! decision is the library's; this binary reads and writes files.
//!
//! ```text
//! gammaloop-multiplet-guard heads --model M --out OUT.json RECORDS...
//!     every function head in every value field of the records (canonical keys and element values, the display
//!     values, the numerators), with its count, the fields it occurs in, and the class the engine's value guard
//!     gives it (lorentz, log, coupling, colour, label) or `refused`; per field, the values the guard refuses
//! gammaloop-multiplet-guard fingerprint --model M
//!     the model's index-model fingerprint (or `none`)
//! gammaloop-multiplet-guard trivial-block --model M --out OUT
//!     M with THE TRIVIAL BLOCK added: no index space, every particle covered with no slot (one entry per
//!     particle-antiparticle pair), no rule, colour through the model's native colour group marked native
//! gammaloop-multiplet-guard plant --records IN --out OUT --mode MODE [--id ID]
//!     a planted control: every record (or the record ID) edited by MODE: `unstamp`, `state:<raw|contracted|..>`,
//!     `sha:<hex>`, `stamp:<hex>:<state>`, `drop-monomial:<id>,<integer>[;<id>,<integer>..]` (the terms of that
//!     label monomial removed from every key; `1` for the unit monomial), `labels-to-one` (every label set to 1 in
//!     every field, `occurrence_labels` removed), `label-first-key:<id>,<integer>` (the first key times that label)
//! gammaloop-multiplet-guard plant-dot --dot IN --out OUT --vertex v0 --factor 'UFO::TG(1,2,3)'
//!     a planted DOT: the numerator of the vertex `v0` (its line `  v0 [...]`) and the diagram-wide numerator multiplied
//!     by the factor
//! gammaloop-multiplet-guard check-labels --records IN
//!     per record of a model with an index-model block: the label monomials of its keys together with the input
//!     monomials flagged all_keys_zero equal its input monomials (the monomial part of the integrity check, 4.2)
//! gammaloop-multiplet-guard admit --model M --records IN
//!     the admission of every record (the allow-list of group_sum, the comparison and the relabelling tool)
//! ```
//!
//! Inputs: a `.json` input is a GROUP record, exactly one document of the schema `gammaloop.renormalize.group/1` (as
//! `gammaloop-relabel` decides by the extension); every other input is a records file, read through the scheme its
//! journal's `begin` line declares (`feynkit_renorm::records_read::read_records_file`: `SchemeUndeclared` without one,
//! a direct run checked complete before any line is parsed, a record that contradicts its journal refused). `plant`
//! WRITES a records file: it refuses a direct input by name (`DirectInputRefused`) and writes `<OUT>.journal` with a
//! tagged `begin` line beside a planted records file (a planted group record has no journal).

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use feynkit_renorm::direct_completion::{write_derived_tagged_journal, RecordsScheme};
use feynkit_renorm::records_read::{read_records_file, scheme_of_files};

use clap::{Parser, Subcommand};
use eyre::{eyre, Result, WrapErr};
use gammalooprs::uv::multiplet_guard::{self, HeadVocabulary, Monomial, LABEL_HEAD};
use serde_json::{json, Value};
use symbolica::atom::{Atom, AtomCore, AtomView};

#[derive(Parser)]
#[command(about = "The tools of mu_guard around the engine's guards of labelled runs")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Every function head of the records' values, with the value guard's class.
    Heads {
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        out: PathBuf,
        records: Vec<PathBuf>,
    },
    /// The model's index-model fingerprint.
    Fingerprint {
        #[arg(long)]
        model: PathBuf,
    },
    /// The model with the trivial index-model block.
    TrivialBlock {
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        out: PathBuf,
    },
    /// A planted control: records edited.
    Plant {
        #[arg(long)]
        records: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        mode: String,
        #[arg(long)]
        id: Option<String>,
    },
    /// A planted DOT: the numerator of one vertex times a factor (a head the generator would let through).
    PlantDot {
        #[arg(long)]
        dot: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        vertex: String,
        #[arg(long)]
        factor: String,
    },
    /// The monomial part of the integrity check on records of a model with an index-model block.
    CheckLabels {
        #[arg(long)]
        records: PathBuf,
    },
    /// The admission of every record against the model.
    Admit {
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        records: PathBuf,
    },
}

/// The schema of a group record (`renormalize --group-record`).
const GROUP_SCHEMA: &str = "gammaloop.renormalize.group/1";

/// The documents of an input (module documentation): a `.json` input is ONE group record (`None` scheme); every other
/// input is a records file read through its journal's scheme (its records, and the scheme).
fn read_input(path: &PathBuf) -> Result<(Vec<Value>, Option<RecordsScheme>)> {
    if is_group_record(path) {
        let text = std::fs::read_to_string(path).wrap_err_with(|| format!("reading {}", path.display()))?;
        let document: Value = serde_json::from_str(&text)
            .wrap_err_with(|| format!("{}: a .json input is ONE group record", path.display()))?;
        if document["schema"] != GROUP_SCHEMA {
            return Err(eyre!(
                "{}: a .json input is a group record (schema {GROUP_SCHEMA}), not schema {} (a records file is .jsonl)",
                path.display(),
                document["schema"]
            ));
        }
        return Ok((vec![document], None));
    }
    let read = read_records_file(path).map_err(|refusal| eyre!("REFUSED {refusal}"))?;
    Ok((read.records.into_iter().map(|(_, record)| record).collect(), Some(read.scheme)))
}

/// Whether an input is a group record (`.json`) rather than a records file.
fn is_group_record(path: &PathBuf) -> bool {
    path.extension().is_some_and(|extension| extension == "json")
}

fn lines(path: &PathBuf) -> Result<Vec<Value>> {
    Ok(read_input(path)?.0)
}

fn model_of(path: &PathBuf) -> Result<gammalooprs::model::Model> {
    gammalooprs::uv::bmhv_order1::model(&std::fs::read_to_string(path).wrap_err("the model")?)
}

/// The value fields of a record: `(class, path, text)`; class `canonical` (keys and element values the value
/// guard reads), `display` (`value_symbolic_colour`), `numerator` (`numerators_at_tag_zero`), `other`
/// (`parameter_monomial`).
fn value_fields(record: &Value) -> Vec<(&'static str, String, String)> {
    let mut out = Vec::new();
    let mut keys = |class_value: &'static str, path: String, entries: &Value| {
        for (n, entry) in entries.as_array().into_iter().flatten().enumerate() {
            if let Some(text) = entry["value"].as_str() {
                out.push((class_value, format!("{path}[{n}].value"), text.to_owned()));
            }
            if let Some(text) = entry["value_symbolic_colour"].as_str() {
                out.push(("display", format!("{path}[{n}].value_symbolic_colour"), text.to_owned()));
            }
        }
    };
    keys("canonical", ".keys".into(), &record["keys"]);
    keys(
        "canonical",
        ".keys_before_mass_identification".into(),
        &record["keys_before_mass_identification"],
    );
    for (e, element) in record["elements"].as_array().into_iter().flatten().enumerate() {
        keys("canonical", format!(".elements[{e}].value"), &element["value"]);
        keys(
            "canonical",
            format!(".elements[{e}].value_before_mass_identification"),
            &element["value_before_mass_identification"],
        );
    }
    for (n, entry) in record["numerators_at_tag_zero"].as_array().into_iter().flatten().enumerate() {
        if let Some(text) = entry["value"].as_str() {
            out.push(("numerator", format!(".numerators_at_tag_zero[{n}].value"), text.to_owned()));
        }
    }
    if let Some(text) = record["parameter_monomial"].as_str() {
        out.push(("other", ".parameter_monomial".into(), text.to_owned()));
    }
    out
}

fn heads(model_path: &PathBuf, out: &PathBuf, files: &[PathBuf]) -> Result<()> {
    let model = model_of(model_path)?;
    let colour = gammalooprs::uv::blocks::ColourGroup::of_model(&model)
        .map_err(|e| eyre!("the model's colour group: {e}"))?
        .is_some();
    let vocabulary = HeadVocabulary::of(&model, colour);
    // head -> (count, field classes, class)
    let mut found: BTreeMap<String, (u64, BTreeSet<&'static str>, String)> = BTreeMap::new();
    let mut refused: Vec<Value> = Vec::new();
    let (mut records, mut values, mut canonical, mut unparsed) = (0u64, 0u64, 0u64, 0u64);
    let mut by_file = Vec::new();
    // the records files read together are of ONE method, from their journals' `begin` lines
    let records_files: Vec<PathBuf> = files.iter().filter(|file| !is_group_record(file)).cloned().collect();
    if !records_files.is_empty() {
        scheme_of_files(&records_files).map_err(|refusal| eyre!("REFUSED {refusal}"))?;
    }
    for file in files {
        let mut in_file = 0u64;
        for record in lines(file)? {
            records += 1;
            in_file += 1;
            for (class, path, text) in value_fields(&record) {
                values += 1;
                let Ok(atom) = symbolica::try_parse!(&text) else {
                    unparsed += 1;
                    refused.push(json!({"file": file.display().to_string(), "id": record["id"], "field": path, "problem": "does not parse"}));
                    continue;
                };
                atom.as_view().visitor(&mut |part| {
                    if let AtomView::Fun(f) = part {
                        let head = f.get_symbol();
                        let name = head.get_name().to_owned();
                        let verdict = if name == LABEL_HEAD {
                            "label".to_owned()
                        } else {
                            vocabulary.class_of(head).unwrap_or("refused").to_owned()
                        };
                        let entry = found.entry(name).or_insert((0, BTreeSet::new(), verdict));
                        entry.0 += 1;
                        entry.1.insert(class);
                    }
                    true
                });
                if class == "canonical" {
                    canonical += 1;
                    if let Some(head) = vocabulary.refused_head(&atom) {
                        refused.push(json!({
                            "file": file.display().to_string(), "id": record["id"], "field": path,
                            "head": head.head, "why": head.why,
                        }));
                    }
                }
            }
        }
        by_file.push(json!({"file": file.display().to_string(), "records": in_file}));
    }
    let report = json!({
        "schema": "mu_guard.heads/1",
        "model": model_path.display().to_string(),
        "colour_group": colour,
        "files": by_file,
        "records": records,
        "values": values,
        "canonical_values": canonical,
        "unparsed_values": unparsed,
        "heads": found.iter().map(|(head, (count, classes, verdict))| json!({
            "head": head, "count": count, "fields": classes, "guard": verdict,
        })).collect::<Vec<_>>(),
        "canonical_values_refused": refused,
    });
    std::fs::write(out, serde_json::to_string_pretty(&report)? + "\n")?;
    let refused_heads: Vec<&String> = found
        .iter()
        .filter(|(_, (_, classes, verdict))| verdict == "refused" && classes.contains("canonical"))
        .map(|(head, _)| head)
        .collect();
    println!(
        "records {records}, values {values} (canonical {canonical}, unparsed {unparsed}), heads {}, heads refused in \
         canonical values {}, canonical values refused {}",
        found.len(),
        refused_heads.len(),
        report["canonical_values_refused"].as_array().map_or(0, Vec::len)
    );
    Ok(())
}

fn trivial_block(model_path: &PathBuf, out: &PathBuf) -> Result<()> {
    if out
        .file_name()
        .is_some_and(|name| name.to_string_lossy().contains('-'))
    {
        return Err(eyre!(
            "a model file of a run has no '-' in its name: {}",
            out.display()
        ));
    }
    let mut model: Value = serde_json::from_str(&std::fs::read_to_string(model_path)?)?;
    let mut particles = serde_json::Map::new();
    let mut covered: BTreeSet<String> = BTreeSet::new();
    for particle in model["particles"].as_array().into_iter().flatten() {
        let (Some(name), Some(anti)) = (particle["name"].as_str(), particle["antiname"].as_str()) else {
            return Err(eyre!("a particle without name or antiname: {particle}"));
        };
        if covered.contains(name) {
            continue;
        }
        covered.insert(name.to_owned());
        covered.insert(anti.to_owned());
        particles.insert(name.to_owned(), json!({"slots": []}));
    }
    let colour: Vec<&Value> = model["gauge_groups"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|group| group["native"] == json!("color"))
        .collect();
    let groups: Vec<Value> = colour
        .iter()
        .map(|group| json!({"name": group["name"], "kind": group["kind"], "n": group["n"], "native": true}))
        .collect();
    let block = json!({
        "format": "gamma5-index-model/1",
        "conventions": {},
        "index_spaces": [],
        "groups": groups,
        "gradings": [],
        "tensors": [],
        "particles": particles,
        "rules": {},
    });
    if model["extensions"]["hepkit_renorm"].get("index_model").is_some() {
        return Err(eyre!("the model has an index-model block already"));
    }
    model["extensions"]["hepkit_renorm"]["index_model"] = block.clone();
    std::fs::write(out, serde_json::to_string_pretty(&model)? + "\n")?;
    println!(
        "wrote {} with the trivial block: {} particle entries (of {} particles), {} native group(s); block sha256 {}",
        out.display(),
        particles_len(&block),
        model["particles"].as_array().map_or(0, Vec::len),
        groups.len(),
        multiplet_guard::index_model_sha256(&block)
    );
    Ok(())
}

fn particles_len(block: &Value) -> usize {
    block["particles"].as_object().map_or(0, |m| m.len())
}

fn parse_monomial(text: &str) -> Result<Monomial> {
    if text == "1" {
        return Ok(Vec::new());
    }
    let mut monomial: Monomial = text
        .split(';')
        .map(|pair| {
            let (id, integer) = pair
                .split_once(',')
                .ok_or_else(|| eyre!("a monomial pair is <id>,<integer>: {pair}"))?;
            Ok((id.trim().parse::<i64>()?, integer.trim().parse::<i64>()?))
        })
        .collect::<Result<_>>()?;
    monomial.sort_unstable();
    Ok(monomial)
}

/// The keys of `entries` without the terms of `monomial` (a key left zero is dropped).
fn drop_monomial(entries: &Value, monomial: &Monomial) -> Result<(Value, usize)> {
    let mut removed = 0;
    let mut kept = Vec::new();
    for entry in entries.as_array().into_iter().flatten() {
        let Some(text) = entry["value"].as_str() else {
            kept.push(entry.clone());
            continue;
        };
        let value = symbolica::try_parse!(text).map_err(|e| eyre!("{e}"))?.expand();
        let terms: Vec<Atom> = match value.as_view() {
            AtomView::Add(add) => add.iter().map(|t| t.to_owned()).collect(),
            _ => vec![value.clone()],
        };
        let mut rest = Atom::Zero;
        for term in terms {
            let mut single = std::collections::BTreeMap::new();
            single.insert((0u32, 0u32), term.clone());
            let monomials = multiplet_guard::key_monomials(&single).map_err(|e| eyre!("{e}"))?;
            if monomials.contains_key(monomial) {
                removed += 1;
            } else {
                rest += term;
            }
        }
        if !rest.is_zero() {
            let mut entry = entry.clone();
            entry["value"] = rest.to_canonical_string().into();
            if let Some(object) = entry.as_object_mut() {
                // the display value and the term count no longer describe the edited value
                object.remove("value_symbolic_colour");
            }
            kept.push(entry);
        }
    }
    Ok((Value::Array(kept), removed))
}

fn plant(records: &PathBuf, out: &PathBuf, mode: &str, only: Option<&str>) -> Result<()> {
    let mut text = String::new();
    let mut edited = 0usize;
    // A planted copy of a direct run's records could not pass the completion check, so a direct input is refused by
    // name; a tagged input's copy gets a tagged `begin` line
    let (input, scheme) = read_input(records)?;
    if scheme == Some(RecordsScheme::Direct) {
        return Err(eyre!(
            "REFUSED DirectInputRefused: {}: a direct run's records; plant copies tagged records only",
            records.display()
        ));
    }
    for mut record in input {
        let selected = only.is_none_or(|id| record["id"].as_str() == Some(id));
        if selected {
            edited += 1;
            let field = multiplet_guard::STAMP_FIELD;
            if mode == "unstamp" {
                if let Some(object) = record.as_object_mut() {
                    object.remove(field);
                }
            } else if let Some(state) = mode.strip_prefix("state:") {
                record[field]["state"] = state.into();
            } else if let Some(sha) = mode.strip_prefix("sha:") {
                record[field]["sha256"] = sha.into();
            } else if let Some(rest) = mode.strip_prefix("stamp:") {
                let (sha, state) = rest
                    .split_once(':')
                    .ok_or_else(|| eyre!("stamp:<hex>:<state>"))?;
                record[field] = multiplet_guard::stamp(sha, state);
            } else if let Some(monomial) = mode.strip_prefix("drop-monomial:") {
                let monomial = parse_monomial(monomial)?;
                let (keys, removed) = drop_monomial(&record["keys"], &monomial)?;
                if removed == 0 {
                    return Err(eyre!(
                        "the record {} has no term of the monomial {monomial:?}: nothing planted",
                        record["id"]
                    ));
                }
                record["keys"] = keys;
                eprintln!("record {}: removed {removed} terms of {monomial:?}", record["id"]);
            } else if mode == "labels-to-one" {
                record = labels_to_one(&record)?;
                if let Some(object) = record.as_object_mut() {
                    object.remove("occurrence_labels");
                }
            } else if let Some(label) = mode.strip_prefix("label-first-key:") {
                let (id, integer) = label
                    .split_once(',')
                    .ok_or_else(|| eyre!("label-first-key:<id>,<integer>"))?;
                let text = record["keys"][0]["value"]
                    .as_str()
                    .ok_or_else(|| eyre!("the record {} has no first key", record["id"]))?;
                let value = symbolica::try_parse!(text).map_err(|e| eyre!("{e}"))?
                    * symbolica::try_parse!(&format!("{LABEL_HEAD}({id},{integer})")).map_err(|e| eyre!("{e}"))?;
                record["keys"][0]["value"] = value.expand().to_canonical_string().into();
            } else {
                return Err(eyre!("unknown mode {mode}"));
            }
        }
        text.push_str(&serde_json::to_string(&record)?);
        text.push('\n');
    }
    if edited == 0 {
        return Err(eyre!("no record edited"));
    }
    std::fs::write(out, text)?;
    if scheme == Some(RecordsScheme::Tagged) {
        write_derived_tagged_journal(out, "gammaloop-multiplet-guard plant")?;
    }
    println!("planted '{mode}' on {edited} record(s) -> {}", out.display());
    Ok(())
}

fn check_labels(records: &PathBuf) -> Result<bool> {
    let mut clean = true;
    let mut checked = 0;
    for record in lines(records)? {
        if record["status"].as_str() != Some("ok") || record.get(multiplet_guard::STAMP_FIELD).is_none() {
            continue;
        }
        checked += 1;
        if let Err(problem) = multiplet_guard::record_monomials_agree(&record) {
            clean = false;
            println!("REFUSED {}: {problem}", record["id"]);
        }
    }
    println!("checked {checked} stamped ok records: {}", if clean { "all agree" } else { "REFUSALS" });
    Ok(clean)
}

fn admit(model: &PathBuf, records: &PathBuf) -> Result<bool> {
    let model = model_of(model)?;
    let index = multiplet_guard::index_model_fingerprint(&model);
    let (mut admitted, mut refused) = (0, BTreeMap::<String, usize>::new());
    for record in lines(records)? {
        match feynkit_renorm::record_admission::admit_record(index.as_deref(), &record) {
            Ok(()) => admitted += 1,
            Err(refusal) => *refused.entry(refusal.name().to_owned()).or_default() += 1,
        }
    }
    println!("model index fingerprint {}: admitted {admitted}, refused {refused:?}", index.as_deref().unwrap_or("none"));
    Ok(refused.is_empty())
}

fn run(cli: &Cli) -> Result<i32> {
    gammalooprs::initialisation::initialise().map_err(|e| eyre!("initialising GammaLoop: {e}"))?;
    Ok(match &cli.command {
        Command::Heads { model, out, records } => {
            heads(model, out, records)?;
            0
        }
        Command::Fingerprint { model } => {
            let model = model_of(model)?;
            println!(
                "{}",
                multiplet_guard::index_model_fingerprint(&model).unwrap_or_else(|| "none".to_owned())
            );
            0
        }
        Command::TrivialBlock { model, out } => {
            trivial_block(model, out)?;
            0
        }
        Command::Plant { records, out, mode, id } => {
            plant(records, out, mode, id.as_deref())?;
            0
        }
        Command::PlantDot { dot, out, vertex, factor } => {
            plant_dot(dot, out, vertex, factor)?;
            0
        }
        Command::CheckLabels { records } => i32::from(!check_labels(records)?),
        Command::Admit { model, records } => i32::from(!admit(model, records)?),
    })
}

fn main() {
    let cli = Cli::parse();
    std::process::exit(match run(&cli) {
        Ok(code) => code,
        Err(e) => {
            eprintln!("gammaloop-multiplet-guard: {e:#}");
            2
        }
    });
}

/// `record` with every label head set to 1 in every string field (the probe's labels-to-one form, for the planted
/// control: the refusal rests on the head).
fn labels_to_one(record: &Value) -> Result<Value> {
    Ok(match record {
        Value::String(text) if text.contains("lab(") => {
            let atom = symbolica::try_parse!(text).map_err(|e| eyre!("{e}"))?;
            let one = atom.replace_map(|term, _, out| {
                if let AtomView::Fun(f) = term {
                    if f.get_symbol().get_name() == LABEL_HEAD {
                        **out = Atom::num(1);
                    }
                }
            });
            Value::String(one.expand().to_canonical_string())
        }
        Value::Array(items) => Value::Array(items.iter().map(labels_to_one).collect::<Result<_>>()?),
        Value::Object(map) => Value::Object(
            map.iter()
                .map(|(key, value)| Ok((key.clone(), labels_to_one(value)?)))
                .collect::<Result<_>>()?,
        ),
        other => other.clone(),
    })
}

fn plant_dot(dot: &PathBuf, out: &PathBuf, vertex: &str, factor: &str) -> Result<()> {
    let text = std::fs::read_to_string(dot)?;
    let prefix = format!("  {vertex} [");
    let mut done = false;
    let mut lines = Vec::new();
    for line in text.lines() {
        // the vertex's numerator and the diagram-wide one (FeynKit checks that the second is the product of the
        // vertex and edge numerators)
        if line.starts_with("  graph [") || (!done && line.starts_with(&prefix)) {
            let start = line
                .find("numerator=\"")
                .ok_or_else(|| eyre!("the vertex {vertex} has no numerator"))?
                + "numerator=\"".len();
            let end = start
                + line[start..]
                    .find('"')
                    .ok_or_else(|| eyre!("the numerator of {vertex} does not end"))?;
            lines.push(format!("{}{factor}*({}){}", &line[..start], &line[start..end], &line[end..]));
            done |= line.starts_with(&prefix);
        } else {
            lines.push(line.to_owned());
        }
    }
    if !done {
        return Err(eyre!("no vertex {vertex} in {}", dot.display()));
    }
    std::fs::write(out, lines.join("\n") + "\n")?;
    println!("planted {factor} into the numerator of {vertex}: {}", out.display());
    Ok(())
}
