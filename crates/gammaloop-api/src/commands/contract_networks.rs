//! `gammaloop-contract-networks`: STEP (2) of the class sum of the multiplet formulation. The formats are
//! `feynkit_renorm::networks::formats` (frozen).
//!
//! `contract`: per chunk, the engine's RAW records (`records.jsonl`) of the graphs whose DOTs are given, with the
//! DOT-only outputs of step (1) for those DOTs (`networks.jsonl`, `coordinates.jsonl`, `class_bases.jsonl`), turned
//! into CONTRACTED records (`contracted.jsonl`) after THE INTEGRITY CHECK, in its strong form; any failure refuses
//! the graph by name and the chunk exits non-zero:
//! - the stamp: `index_model {sha256, state}` present, `raw`, with the fingerprint of the model's block (a record
//!   without the stamp from a model with the block: `unstamped_record`; another fingerprint: `foreign_index_model`;
//!   another state: `not_raw`);
//! - the record belongs to the graph: its id is the DOT's, its `legs[].edge` are the DOT's external edges, each
//!   class leg joined by edge (`leg_join`);
//! - the networks are those of the DOT: `networks.jsonl` and `coordinates.jsonl` hold exactly the decorations the
//!   DOT gives (rebuilt from the DOT and the model, network sha256 compared) (`stale_networks`);
//! - the labels in EVERY field of the record: keys one label per labelled occurrence per term, other fields no foreign
//!   or doubled label (`gammaloop-compare-records`' `label_check`, reused) (`label_check`);
//! - the monomials: the record's `input_monomials` EQUAL the decorations of the DOT (`input_monomials`); the
//!   monomials of the keys together with those decided `all_keys_zero` EQUAL the input monomials, no monomial both
//!   (`monomials`); `occurrence_labels.monomials` equal the monomials of the keys (`occurrence_labels`);
//! - a direct record's OWN flags and flagged terms ([`own_flags`]): a logarithm or an auxiliary mass in a pole key
//!   (`flagged_pole_key`), another raised flag without a retained group that explains it
//!   (`flag_without_retained_group`), flags that do not read (`own_flags_malformed`);
//! - then per key `(r, k)` and element `j` the value `sum_m c_{m,j} V_m(r, k)`, `V_m` the coefficient of label
//!   monomial `m` in the raw key (every label set to 1 in it), `c_{m,j}` the coordinates of decoration `m` from
//!   `coordinates.jsonl` (reused, not recomputed).
//!
//! `class-sum`: at the barrier, the class's contracted records summed per `(r, k, j)` with the weight
//! `(-1)^(order - loops)` by the engine's own `group_sum` (one call per `j` and dimension factor, on the contracted
//! records flattened to that `j`), written as the class record `class_record.json`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::BufRead;
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::networks::build::NetModel;
use feynkit_renorm::networks::flavour::{FlavourCtx, value_form};
use feynkit_renorm::networks::verify::check_join;
use feynkit_renorm::record_admission::{STAMP_FIELD, STATE_CONTRACTED, STATE_RAW, admit_record, read_stamp, stamp};
use feynkit_renorm::networks::formats::{
    Basis, C12Counts, ClassBasisLine, ClassGraph, ClassHeader, ClassKey, ClassLeg, ClassRecord, ContractedKey,
    ContractedLine, ContractedValue, CoordinatesLine, DecorationRef, InvariantKey, InvariantValue, Monomial,
    NetworksLine, RecordJoin, REMOVED_FIELDS, CONTRACTED_COPIED, ZeroKey, DUPLICATE_KEY, ValueForm,
};
use feynkit_renorm::direct_admission::erased_contents;
use feynkit_renorm::campaign::{CAMPAIGN_FIELD, CLOSED_ELEMENTS_FIELD, RAW_LINE_FIELD, VALUES_OF_FIELD, closed_elements};
use gammalooprs::model::Model;
use gammalooprs::uv::UVgenerationSettings;
use serde_json::{Map, Value, json};
use symbolica::atom::{Atom, AtomCore, AtomView};

use crate::commands::compare_records::{
    LoadedRecords, bmhv_settings, label_check, load_files, load_model, parse_value, records_files, term_labels,
};
use crate::commands::renormalize::{DirectStamp, group_c12, group_sum};
use feynkit_renorm::direct_completion::RecordsScheme;
use feynkit_renorm::records_read::scheme_of_files;

pub mod check;
pub mod closed;
/// The two-decider erasure of retained constant groups (`--second-verdicts`).
pub mod erasure;
pub mod gated;
pub mod held;
pub mod members;
mod momenta;
pub mod own_flags;

pub use members::{Expected, REFUSED_SCHEMA, RefusedLine, refused_list};

/// A refusal of the contraction tool, by name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Refused {
    /// The name.
    pub name: String,
    /// The graph.
    pub graph: String,
    /// What and where.
    pub detail: String,
}

impl std::fmt::Display for Refused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "refused [{}] graph {}: {}", self.name, self.graph, self.detail)
    }
}

/// The direct form's value form (the readers' constant in `feynkit-renorm`).
pub use feynkit_renorm::networks::formats::DIRECT_VALUE_FORM;
/// The schema of a contracted line with the direct stamp (the readers' constant in `feynkit-renorm`).
pub use feynkit_renorm::direct_admission::CONTRACTED_SCHEMA_V2;
/// The schema of a class record with the direct stamp (the `CLASS_RECORD_SCHEMA_V2`; the readers' constant in
/// `feynkit-renorm`). Its header's `constant` is `complete` only when ALL THREE hold: the sum is in full mode (no
/// `--chunk`, [`ClassSumInputs::chunk`]); the graphs [`class_sum`] sums are EXACTLY the class's step-1 roster
/// (`coordinates.jsonl`; `IncompleteClassRoster` otherwise); and the JOIN of the certificates of the members summed
/// into the record ([`crate::commands::renormalize::join_direct_stamps`]) is complete. In full mode the header
/// states that join. A sum with `--chunk` is written with the constant `partial` whatever it covers (a chunk that
/// holds the whole roster, with a complete join, is still `partial`), and every final reader refuses `partial`
/// (`PartialClassRecord`). The header also states the joined stamp's three flagged-group fields
/// ([`feynkit_renorm::direct_admission::D21_FIELDS`]).
pub use feynkit_renorm::networks::formats::CLASS_RECORD_SCHEMA_V2;
/// The fields of a direct record a contracted line copies (the direct fields of `renormalize`'s admission).
pub use crate::commands::renormalize::DIRECT_FIELDS as DIRECT_LINE_FIELDS;

/// The fields of a record of option C a contracted line copies beside [`DIRECT_LINE_FIELDS`], defined with the
/// admission in `feynkit-renorm` ([`feynkit_renorm::direct_admission`]): admitted only on a direct record of
/// option C; a contracted line of option A or of the tagged form never carries them, and the `/1` reading strips
/// them with the direct fields (they were refused by name).
pub use feynkit_renorm::direct_admission::OPTION_C_LINE_FIELDS;

/// The `/1` reading of a contracted line: [`feynkit_renorm::direct_admission::contracted_line_v1`] (the forest gate
/// reads with the same one), its refusal as an error.
pub fn contracted_line_v1(v: &Value) -> Result<(Value, Option<DirectStamp>)> {
    feynkit_renorm::direct_admission::contracted_line_v1(v).map_err(|e| eyre!("{e}"))
}

/// A contracted line in the form of the loaded model, with its direct stamp if it is a direct run's.
fn read_contracted_line(
    v: &Value,
    form: ValueForm<'_>,
) -> Result<(ContractedLine, Option<DirectStamp>)> {
    match form {
        ValueForm::Plain => {
            let (plain, stamp) = contracted_line_v1(v)?;
            Ok((ContractedLine::read(&plain, form).map_err(|e| eyre!("{e}"))?, stamp))
        }
        ValueForm::Flavoured(_) => {
            let l = ContractedLine::read_any(v, form).map_err(|e| eyre!("{e}"))?.0;
            let stamped = feynkit_renorm::networks::formats::contracted_line_stamped(v);
            Ok((l, if stamped { contracted_line_v1(v)?.1 } else { None }))
        }
    }
}

/// The ONE external space of a class's contracted lines: `None` when no line states one (`d_dimensional`, the space
/// every record states by its absence), else the one value every line states.
///
/// # Errors
///
/// By name: `PhysicalOnlyFormNotAdmitted` (a line of the TAGGED form stating a space), `UnknownExternalSpace` (a
/// spelling other than `d_dimensional` and `four_dimensional`), `MixedExternalSpace` (two values, absence counting as
/// one: records of different external spaces are never added).
pub fn class_space<'a>(
    lines: impl IntoIterator<Item = &'a Value>,
    direct: bool,
) -> std::result::Result<Option<feynkit_renorm::direct::ExternalSpace>, String> {
    use feynkit_renorm::direct::{EXTERNAL_SPACE_FIELD, ExternalSpace};
    let mut spaces: BTreeSet<Option<ExternalSpace>> = BTreeSet::new();
    for line in lines {
        let space = match line.get(EXTERNAL_SPACE_FIELD) {
            None => None,
            Some(_) if !direct => {
                return Err(format!(
                    "[PhysicalOnlyFormNotAdmitted] graph {}: a line of the tagged form states {EXTERNAL_SPACE_FIELD}",
                    line["id"]
                ));
            }
            Some(s) => Some(ExternalSpace::from_json(s).map_err(|e| format!("graph {}: {e}", line["id"]))?),
        };
        spaces.insert(space);
    }
    match spaces.into_iter().collect::<Vec<_>>().as_slice() {
        [] => Ok(None),
        [one] => Ok(*one),
        more => Err(format!(
            "[MixedExternalSpace] the lines state the spaces {:?} (one space for every line of a class)",
            more.iter().map(|s| s.map_or("none (d_dimensional)", ExternalSpace::as_str)).collect::<Vec<_>>()
        )),
    }
}

/// The contraction's collection of step (1)'s per-(graph, labels) lines (`networks.jsonl`, `coordinates.jsonl`): one
/// line per `(graph, labels)`; a second one is refused by name (`duplicate_key`, the text naming
/// `DuplicateGraphLabels`: merge `ng-direct`), whatever its content, so the order of the lines changes nothing (before,
/// the later line silently replaced the earlier one, its coefficients and its zero flag included). The class sum joins
/// the two files ([`read_roster`]).
fn insert_once<T>(
    map: &mut BTreeMap<(String, Monomial), T>,
    file: &str,
    graph: String,
    labels: Monomial,
    line: T,
) -> Result<()> {
    match map.entry((graph, labels)) {
        std::collections::btree_map::Entry::Occupied(entry) => Err(eyre!(
            "REFUSED [{DUPLICATE_KEY}] DuplicateGraphLabels: {file}: a second line of graph {} with the labels {:?}",
            entry.key().0,
            entry.key().1
        )),
        std::collections::btree_map::Entry::Vacant(slot) => {
            slot.insert(line);
            Ok(())
        }
    }
}

fn refused(name: &str, graph: &str, detail: impl Into<String>) -> Refused {
    Refused {
        name: name.to_owned(),
        graph: graph.to_owned(),
        detail: detail.into(),
    }
}

/// The lines of a JSON-lines file, one by one (a class's files are larger than the memory a class sum may take).
fn json_lines(path: &Path) -> Result<impl Iterator<Item = Result<Value>> + '_> {
    let file = fs::File::open(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    Ok(json_lines_of(std::io::BufReader::new(file), path))
}

/// The lines of the open JSON-lines file `file`; `path` names it in an error.
fn json_lines_of<'a>(file: impl BufRead + 'a, path: &'a Path) -> impl Iterator<Item = Result<Value>> + 'a {
    file.lines().filter_map(move |line| match line {
        Ok(line) if line.trim().is_empty() => None,
        Ok(line) => Some(
            serde_json::from_str(&line).wrap_err_with(|| format!("{}: a line that is not JSON", path.display())),
        ),
        Err(error) => Some(Err(error).wrap_err_with(|| format!("could not read '{}'", path.display()))),
    })
}

fn read_jsonl(path: &Path) -> Result<Vec<Value>> {
    json_lines(path)?.collect()
}

/// The coefficients `V_m` of a key value per label monomial (every label of the monomial set to 1 in its terms).
pub fn split_by_monomial(value: &Atom) -> Result<BTreeMap<Monomial, Atom>> {
    let expanded = value.expand();
    let mut out: BTreeMap<Monomial, Atom> = BTreeMap::new();
    if expanded.is_zero() {
        return Ok(out);
    }
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        t => vec![t],
    };
    for t in terms {
        let labels = term_labels(t)?;
        let mut m: Monomial = Vec::new();
        for ((id, v), n) in labels {
            if n != 1 || id < 0 {
                return Err(eyre!("a term with lab({id},{v}) to the power {n}"));
            }
            m.push((id as u64, v));
        }
        m.sort();
        let coef = feynkit_renorm::label_probe::labels_to_one(&t.to_owned());
        let e = out.entry(m).or_insert(Atom::Zero);
        *e = &*e + &coef;
    }
    Ok(out)
}

fn qi_atom(q: &feynkit_renorm::index_model::Qi) -> Atom {
    Atom::num(q.re.clone()) + Atom::num(q.im.clone()) * Atom::i()
}

/// Inputs of `contract`.
#[derive(Clone, Debug)]
pub struct ContractInputs {
    /// The model file.
    pub model: PathBuf,
    /// The class.
    pub class: String,
    /// The chunk's DOT files (a directory searched recursively).
    pub dots: PathBuf,
    /// The chunk's raw records (`records.jsonl` or a directory).
    pub records: PathBuf,
    /// The DOT-only output directory of step (1) for these DOTs.
    pub networks: PathBuf,
    /// The output `contracted.jsonl`.
    pub out: PathBuf,
    /// The contraction tool's commit.
    pub tool_commit: String,
}

/// What `contract` did.
#[derive(Debug, Default)]
pub struct ContractOutcome {
    /// Contracted graphs.
    pub contracted: usize,
    /// Graphs without an `ok` record (not contracted; the chunk is not `Values`).
    pub not_ok: Vec<String>,
    /// Refused graphs.
    pub refused: Vec<Refused>,
    /// The elements closed by their momentum conservation, of the contracted graphs that have any.
    pub closed: closed::Closed,
}

/// Writes `text` at `path` through `tmp`: a reader sees the whole file or none.
fn write_whole(path: &Path, tmp: &Path, text: &str) -> Result<()> {
    fs::write(tmp, text).wrap_err_with(|| format!("could not write '{}'", tmp.display()))?;
    fs::rename(tmp, path).wrap_err_with(|| format!("could not write '{}'", path.display()))
}

/// The lines of [`refused_list`] of a direct chunk's outcome, the refused graphs first. `raw`: the sha256 of the `ok` raw
/// record of a graph.
fn refused_lines(class: &str, outcome: &ContractOutcome, raw: impl Fn(&str) -> Option<String>) -> Result<String> {
    let line = |graph: &str, name: &str, detail: &str| {
        let line = RefusedLine {
            schema: REFUSED_SCHEMA.into(),
            class: class.into(),
            graph: graph.into(),
            name: name.into(),
            detail: detail.into(),
            raw_line_sha256: raw(graph),
        };
        Ok(serde_json::to_string(&line)? + "\n")
    };
    let refused = outcome.refused.iter().map(|r| line(&r.graph, &r.name, &r.detail));
    let not_ok = outcome.not_ok.iter().map(|g| line(g, "no_ok_record", "no ok record (not contracted)"));
    refused.chain(not_ok).collect()
}

fn dot_files(dir: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    for e in fs::read_dir(dir).wrap_err_with(|| format!("could not list '{}'", dir.display()))? {
        let p = e?.path();
        if p.is_dir() {
            dot_files(&p, out)?;
        } else if p.extension().is_some_and(|x| x == "dot") {
            out.push(p);
        }
    }
    Ok(())
}

/// The mark `networks --plant` leaves in its output: the networks hold a planted error.
pub const PLANT_MARK: &str = "PLANT";

/// The one class line of a class in `class_bases.jsonl`, for every step that reads the networks. Refused
/// `PlantedNetworks`: networks with a planted error, which only `networks-verify` may read; `TwoClassLines`.
pub fn class_line(networks: &Path, class: &str) -> Result<ClassBasisLine> {
    let mark = networks.join(PLANT_MARK);
    if mark.try_exists().wrap_err_with(|| format!("'{}'", mark.display()))? {
        return Err(eyre!("REFUSED [PlantedNetworks] '{}': networks with a planted error", mark.display()));
    }
    let mut line = None;
    for v in read_jsonl(&networks.join("class_bases.jsonl"))? {
        let l = ClassBasisLine::read(&v).map_err(|e| eyre!("class_bases.jsonl: {e}"))?;
        if l.class == class && line.replace(l).is_some() {
            return Err(eyre!("REFUSED [TwoClassLines] class {class}: two lines in class_bases.jsonl"));
        }
    }
    line.ok_or_else(|| eyre!("class {class}: no line in class_bases.jsonl (a missing class)"))
}

/// The key of a contracted or summed value: (`j`, the unbound dimension factor, the flavour factor's text if
/// any).
type ValueKey = (usize, BTreeMap<String, u32>, Option<String>);

/// Step (2) on one chunk. The chunk's method is the ONE method its records files' journals declare in their `begin`
/// lines, read before any record ([`feynkit_renorm::records_read::scheme_of_files`]): a records file whose journal has
/// no readable `begin` line (`SchemeUndeclared`) and files of the two methods (`MixedSchemeLoad`) are refused by name,
/// a file at `out` (and its `.jsonl.tmp`) removed first, as on every refusal of the load (a directory without a records
/// file or a journal; a chunk's journal without its records file, `DirectRunNotFinished` or `RecordsMissing`; a records
/// file that cannot be read). A DIRECT chunk removes a file at `out` (or its `.jsonl.tmp`) from an earlier call as soon
/// as the scheme is decided, BEFORE its records are checked and read (`DirectRunNotFinished` on a run that is not
/// proven complete, every file of a directory), so that no later error (a DOT that cannot be read) leaves one. A record
/// that contradicts its journal is refused (`SchemeContradiction`). A DIRECT chunk writes the lines of the graphs
/// contracted, and names every other graph of the chunk, with its reason and its raw record, in the list
/// [`refused_list`] beside `out`, written BEFORE `out` and empty when there is none: a contracted file never exists
/// without its list, and [`class_sum`] refuses it (`IncompleteContraction`) until every listed graph is contracted in
/// another file of the sum ([`members`]). Two DOTs of one graph in it are an error (`TwoDots`) and nothing is written.
/// A TAGGED chunk writes the lines of the graphs contracted (an empty file when every graph is refused) and the caller
/// exits with failure. A graph without an `ok` record is not a refusal (it is named in [`ContractOutcome::not_ok`]).
pub fn contract(inputs: &ContractInputs) -> Result<ContractOutcome> {
    contract_with(inputs, None)
}

/// [`contract`], and with `second` the second decider's verdicts (`--second-verdicts PATH --second-verdicts-sha256
/// HEX`, read once by [`erasure::SecondVerdicts::read`]): a graph whose direct stamp is unresolved is contracted on THE
/// erasure's copy of its record ([`direct_flagged_constant`]) when both deciders erase every retained group, and
/// refused as before, the erasure's reason appended, otherwise. With `None`, every byte of [`contract`]'s behaviour as
/// before. `second` carries, beside the verdicts, the sha256 of the model file the run's ENGINE loaded
/// (`--engine-model-sha256`, run control's frozen `model_sha256`): the model of the record-level rule is loaded as the
/// engine loads it and bound by it ([`erasure::engine_model`]). With the class's gate as the source both programs'
/// words are those of its table ([`held::HeldGroups`]), and the model file is the one its verdict names.
pub fn contract_with(inputs: &ContractInputs, second: Option<erasure::Source<'_>>) -> Result<ContractOutcome> {
    // the contracted lines state the BUILD's commit; the caller's is checked against it (mu_join 1 (c))
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(&inputs.tool_commit).map_err(|e| eyre!(e))?;
    let text = fs::read_to_string(&inputs.model)
        .wrap_err_with(|| format!("could not read the model '{}'", inputs.model.display()))?;
    let m = NetModel::from_text(&text).map_err(|e| eyre!("REFUSED {e}"))?;
    // with the second decider's verdicts, the model file the ENGINE loaded (its sha256 the run's frozen one), loaded as
    // the engine loads it (`erasure::engine_model`), for the engine's record-level rule on an erased copy; without, not
    // read
    let engine_model = match second {
        Some(source) => Some(
            erasure::engine_model(&inputs.model, &text, source.engine_model_sha256())
                .map_err(|e| eyre!("REFUSED [engine_model] '{}': {e}", inputs.model.display()))?,
        ),
        None => None,
    };
    let second = second.zip(engine_model.as_ref());
    let fields = m.class_fields(&inputs.class).map_err(|e| eyre!("REFUSED {e}"))?;
    let cl = class_line(&inputs.networks, &inputs.class)?;
    if cl.status != "generated" {
        return Err(eyre!("class {}: status {} in class_bases.jsonl (nothing to contract)", inputs.class, cl.status));
    }
    let basis: Basis = cl
        .basis
        .clone()
        .ok_or_else(|| eyre!("class {}: no basis (a model without values is not contracted)", inputs.class))?;
    if cl.index_model_sha256 != m.fingerprint {
        return Err(eyre!("class_bases.jsonl: index model {} is not the model's {}", cl.index_model_sha256, m.fingerprint));
    }
    // the form of the LOADED MODEL: every file is read in it, the file never chooses its schema
    let words = FlavourCtx::new(&m, &cl.legs, &inputs.class).map_err(|e| eyre!("REFUSED {e}"))?;
    let form = value_form(&words);
    // step (1)'s outputs, by (graph, labels): one line each (insert_once)
    let mut nets: BTreeMap<(String, Monomial), NetworksLine> = BTreeMap::new();
    for v in read_jsonl(&inputs.networks.join(&inputs.class).join("networks.jsonl"))? {
        let l = NetworksLine::read(&v).map_err(|e| eyre!("networks.jsonl: {e}"))?;
        let (graph, labels) = (l.graph.clone(), l.labels.clone());
        insert_once(&mut nets, "networks.jsonl", graph, labels, l)?;
    }
    let mut coords: BTreeMap<(String, Monomial), CoordinatesLine> = BTreeMap::new();
    for v in read_jsonl(&inputs.networks.join(&inputs.class).join("coordinates.jsonl"))? {
        let l = CoordinatesLine::read(&v, form).map_err(|e| eyre!("coordinates.jsonl: {e}"))?;
        if l.basis_id != basis.id || l.basis_sha256 != basis.sha256 {
            return Err(eyre!("coordinates.jsonl: graph {} is on another basis", l.graph));
        }
        if let Some(c) = l.coordinates.iter().find(|c| c.j >= basis.elements.len()) {
            return Err(eyre!(
                "REFUSED [written_index] coordinates.jsonl: graph {} {:?}: element {} of a basis of {}",
                l.graph,
                l.labels,
                c.j,
                basis.elements.len()
            ));
        }
        let (graph, labels) = (l.graph.clone(), l.labels.clone());
        insert_once(&mut coords, "coordinates.jsonl", graph, labels, l)?;
    }
    // The chunk's scheme from its records files' journals (their `begin` lines), before any record is read; an
    // undeclared or mixed chunk is refused and a direct chunk's stale output is removed at once, BEFORE the
    // completion check of its files and before any line is parsed. A stale output is removed on every refusal of
    // the load (no records file; a journal without its records file, refused when the file is read), not only on a
    // refusal by the scheme
    let tmp = inputs.out.with_extension("jsonl.tmp");
    let list = refused_list(&inputs.out);
    let files = match records_files(&inputs.records) {
        Ok(files) => files,
        Err(error) => {
            remove_stale(&[&inputs.out, &tmp, &list])?;
            return Err(error);
        }
    };
    let scheme = match scheme_of_files(&files) {
        Ok(scheme) => scheme,
        Err(refusal) => {
            remove_stale(&[&inputs.out, &tmp, &list])?;
            return Err(eyre!("REFUSED {refusal}"));
        }
    };
    let direct = scheme == RecordsScheme::Direct;
    if direct {
        remove_stale(&[&inputs.out, &tmp, &list])?;
    }
    let LoadedRecords { records, line_sha256, record_sha256, .. } = match load_files(&files, scheme) {
        Ok(loaded) => loaded,
        Err(error) => {
            remove_stale(&[&inputs.out, &tmp, &list])?;
            return Err(error);
        }
    };
    let mut files = Vec::new();
    dot_files(&inputs.dots, &mut files)?;
    files.sort();
    let mut outcome = ContractOutcome::default();
    let mut lines = Vec::new();
    let mut seen = BTreeSet::new();
    // The model's couplings and parameters that carry a constant (each graph's own check in `contract_graph`)
    let carriers = feynkit_renorm::member_check::ConstantCarriers::of_model(&m.model);
    for f in &files {
        let dot = fs::read_to_string(f).wrap_err_with(|| format!("could not read '{}'", f.display()))?;
        let built = m.build_graph(&inputs.class, &fields, &dot);
        let graph = built.as_ref().map_or_else(|e| &e.graph, |g| &g.graph);
        if direct && !seen.insert(graph.clone()) {
            return Err(eyre!("REFUSED [TwoDots] '{}': a second DOT of the graph {graph}", f.display()));
        }
        let g = match built {
            Ok(g) => g,
            Err(e) => {
                outcome.refused.push(refused(&e.name, &e.graph, e.detail));
                continue;
            }
        };
        let Some(record) = records.get(&g.graph) else {
            outcome.not_ok.push(g.graph.clone());
            continue;
        };
        if record["status"] != "ok" {
            outcome.not_ok.push(g.graph.clone());
            continue;
        }
        let raw = (record, line_sha256[&g.graph].as_str(), record_sha256[&g.graph].as_str());
        match contract_graph(&m, &g, &dot, raw, &nets, &coords, &basis, tool_commit, form, second, &carriers) {
            Ok(line) => {
                let elements = closed_elements(&line["contraction"]).map_err(|e| eyre!("graph {}: {e}", g.graph))?;
                if !elements.is_empty() {
                    outcome.closed.insert(g.graph.clone(), elements);
                }
                lines.push(line);
                outcome.contracted += 1;
            }
            Err(r) => outcome.refused.push(r),
        }
    }
    // the graphs contracted are written whatever is refused beside them, an empty file when none is; a direct chunk's
    // list of the others comes FIRST (its stale output was removed above), so that no file lacks a graph silently
    if direct {
        let raw = |graph: &str| records.get(graph).filter(|r| r["status"] == "ok").map(|_| line_sha256[graph].clone());
        write_whole(&list, &tmp, &refused_lines(&inputs.class, &outcome, raw)?)?;
    }
    let mut out = String::new();
    for l in &lines {
        out.push_str(&serde_json::to_string(l)?);
        out.push('\n');
    }
    write_whole(&inputs.out, &tmp, &out)?;
    Ok(outcome)
}

/// Removes each of `paths` that exists (a direct chunk's stale output).
fn remove_stale(paths: &[&PathBuf]) -> Result<()> {
    for stale in paths {
        match fs::remove_file(stale) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                return Err(e).wrap_err_with(|| format!("could not remove '{}'", stale.display()));
            }
            _ => {}
        }
    }
    Ok(())
}

/// The flagged-group rule at the contraction: `Ok(None)` when the admitted RAW record's direct `stamp` is resolved
/// (the record is contracted as it is). An unresolved stamp is refused with the detail of the refusal
/// `direct_flagged_constant`, exactly as before, unless the second decider's verdicts `second` are given (with the
/// model as the engine loads it, for the engine's record-level rule): then THE erasure ([`erasure::erase_retained`])
/// returns the copy the graph is contracted on (`Ok(Some(copy))`), or its reason, appended to that detail after `; `.
///
/// # Errors
///
/// The refusal's detail.
pub fn direct_flagged_constant(
    record: &Value,
    stamp: &DirectStamp,
    second: Option<(erasure::Words<'_>, &gammalooprs::model::Model)>,
    tool_commit: &str,
) -> std::result::Result<Option<Value>, String> {
    if !stamp.unresolved() {
        return match second {
            Some((erasure::Words::Gate { held, .. }, _)) if record["id"].as_str().is_some_and(|id| held.holds(id)) => {
                Err("gate_group_foreign: the gate has groups of this graph, its record holds none".into())
            }
            _ => Ok(None),
        };
    }
    let detail = format!(
        "constant_flagged_groups {}, coloured_elements_clean {:?}, {} retained groups: not contracted",
        stamp.flagged,
        stamp.elements_clean,
        stamp.retained.len()
    );
    let Some((words, model)) = second else {
        return Err(detail);
    };
    erasure::erase_retained(record, words, tool_commit, model)
        .map(Some)
        .map_err(|reason| format!("{detail}; {reason}"))
}

/// The record's own admission context ([`gammalooprs::uv::admission::AdmissionContext::replay_record`]).
fn replayed(record: &Value, model: &Model) -> std::result::Result<gammalooprs::uv::admission::AdmissionContext, String> {
    gammalooprs::uv::admission::AdmissionContext::replay_record(record, model).map_err(|e| e.to_string())
}

#[allow(clippy::too_many_arguments)]
fn contract_graph(
    m: &NetModel,
    g: &feynkit_renorm::networks::build::GraphNets,
    dot: &str,
    (record, raw_line_sha256, record_sha256): (&Value, &str, &str),
    nets: &BTreeMap<(String, Monomial), NetworksLine>,
    coords: &BTreeMap<(String, Monomial), CoordinatesLine>,
    basis: &Basis,
    tool_commit: &str,
    form: ValueForm<'_>,
    second: Option<(erasure::Source<'_>, &gammalooprs::model::Model)>,
    carriers: &feynkit_renorm::member_check::ConstantCarriers,
) -> std::result::Result<Value, Refused> {
    let id = g.graph.as_str();
    let r = |name: &str, d: String| refused(name, id, d);
    // the stamp (the port's record_admission: its reader of the stamp and its constants)
    let (stamp_sha, stamp_state) = read_stamp(record)
        .map_err(|e| r(e.name(), e.to_string()))?
        .ok_or_else(|| r("unstamped_record", "a record without the stamp from a model with the block".into()))?;
    // the direct form's stamp: THE admission of a direct record; carried into the line, which is then schema /2; an
    // unresolved stamp (a retained flagged group of the constant, a coloured element whose checks failed) is
    // refused by name here, the gate (`direct_flagged_constant`). With the second decider's verdicts, the rest of
    // the graph's contraction runs on THE erasure's copy of the record
    let direct = crate::commands::renormalize::admit_direct_member(record, "key_form")
        .map_err(|e| r("direct_admission", e))?;
    let erased_copy: Value;
    let mut record = record;
    let mut erasure = false;
    if let Some(stamp) = direct.as_ref() {
        // The record's OWN flags first (a logarithm in a pole is refused whatever its groups say)
        own_flags::own_flags(record, stamp, || replayed(record, &m.model)).map_err(|(name, detail)| r(name, detail))?;
        let second = second.map(|(source, model)| (source.words(record_sha256, dot), model));
        if let Some(copy) = direct_flagged_constant(record, stamp, second, tool_commit)
            .map_err(|detail| r("direct_flagged_constant", detail))?
        {
            erased_copy = copy;
            record = &erased_copy;
            erasure = true;
        }
    }
    if stamp_sha != m.fingerprint {
        return Err(r("foreign_index_model", format!("stamp {stamp_sha} is not the block's {}", m.fingerprint)));
    }
    if stamp_state != STATE_RAW {
        return Err(r("not_raw", format!("state {stamp_state}")));
    }
    if record["id"] != id {
        return Err(r("leg_join", "the record is of another graph".into()));
    }
    // the loop count gives the sign of the graph's weight in every sum: the record's, the DOT's and the networks' are one
    if record["loops"] != g.loops {
        return Err(r("loop_count", format!("the record has {} loops, its DOT {}", record["loops"], g.loops)));
    }
    // the legs joined by edge
    let rlegs = record["legs"].as_array().ok_or_else(|| r("leg_join", "no legs".into()))?;
    let mut by_edge: BTreeMap<i64, &Value> = BTreeMap::new();
    for l in rlegs {
        let e = l["edge"].as_i64().ok_or_else(|| r("leg_join", "a leg without edge".into()))?;
        by_edge.insert(e, l);
    }
    let dot_edges: BTreeSet<i64> = g.legs.iter().map(|l| l.graph.as_ref().expect("join").edge).collect();
    if by_edge.keys().copied().collect::<BTreeSet<_>>() != dot_edges {
        return Err(r("leg_join", format!("record edges {:?}, DOT external edges {dot_edges:?}", by_edge.keys())));
    }
    // the networks of the DOT are those of step (1)
    let mut decorations = Vec::new();
    for d in &g.decorations {
        let key = (id.to_owned(), d.labels.clone());
        let n = nets
            .get(&key)
            .ok_or_else(|| r("stale_networks", format!("networks.jsonl has no line for {:?}", d.labels)))?;
        let c = coords
            .get(&key)
            .ok_or_else(|| r("stale_networks", format!("coordinates.jsonl has no line for {:?}", d.labels)))?;
        let sha = d.canonical.sha256();
        if n.network.sha256 != sha || c.network_sha256 != sha {
            return Err(r("stale_networks", format!("{:?}: the network of the DOT is not step (1)'s", d.labels)));
        }
        if n.loops != g.loops {
            return Err(r("loop_count", format!("{:?}: the network has {} loops, the DOT {}", d.labels, n.loops, g.loops)));
        }
        decorations.push((d.labels.clone(), sha, c));
    }
    let wanted: BTreeSet<Monomial> = decorations.iter().map(|(l, _, _)| l.clone()).collect();
    // one decoration per label monomial (the coefficients below are looked up by monomial)
    if wanted.len() != decorations.len() {
        return Err(r("duplicate_decoration", "two decorations of the DOT with the same labels".into()));
    }
    // labels in every field
    let dot_labels = feynkit_renorm::label_probe::check_dot(dot, &m.model, m.labels.as_ref(), false)
        .map_err(|e| r("dot_check", e.to_string()))?;
    label_check(record, &dot_labels.occurrences).map_err(|e| r("label_check", format!("{e:#}")))?;
    // input monomials = the DOT's decorations
    let mut input: BTreeSet<Monomial> = BTreeSet::new();
    let mut zero_decided: BTreeSet<Monomial> = BTreeSet::new();
    for x in record["input_monomials"].as_array().ok_or_else(|| r("input_monomials", "absent".into()))? {
        let m = feynkit_renorm::networks::formats::read_monomial(&x["labels"], "input_monomials")
            .map_err(|e| r("input_monomials", e.0))?;
        if x["all_keys_zero"] == Value::Bool(true) {
            zero_decided.insert(m.clone());
        } else if x["all_keys_zero"] != Value::Bool(false) {
            return Err(r("input_monomials", "all_keys_zero not a boolean".into()));
        }
        if !input.insert(m) {
            return Err(r("input_monomials", "a monomial twice".into()));
        }
    }
    if input != wanted {
        return Err(r(
            "input_monomials",
            format!("the record's input monomials {input:?} are not the DOT's decorations {wanted:?}"),
        ));
    }
    // the keys split by monomial
    let mut split: Vec<(u32, u32, BTreeMap<Monomial, Atom>)> = Vec::new();
    let mut in_keys: BTreeSet<Monomial> = BTreeSet::new();
    let mut seen_keys = BTreeSet::new();
    for key in record["keys"].as_array().ok_or_else(|| r("keys", "absent".into()))? {
        // the checked coordinate (never narrowed; each once)
        let (Some((rr, k)), Some(text)) = (crate::commands::renormalize::key_coordinate(key), key["value"].as_str())
        else {
            return Err(r("keys", format!("a key without a coordinate (r, k) of u32 or a value: {key}")));
        };
        if !seen_keys.insert((rr, k)) {
            return Err(r("keys", format!("the key ({rr}, {k}) twice")));
        }
        let value = parse_value(text).map_err(|e| r("keys", format!("({rr},{k}): {e}")))?;
        // The graph's OWN key before the contraction, whatever its flags say, under its scheme, ghost number (its
        // legs, and its direct certificate) and validated loop count (`AdmissionContext::replay_record`); on THE
        // erasure's copy when the flagged-group rule erased its retained groups (that exception is the erasure's own,
        // verified above, and is not widened here)
        crate::commands::renormalize::graph_key_check(
            &value,
            || crate::commands::renormalize::member_rule(record, &m.model),
            (rr, k),
            carriers,
        )
        .map_err(|e| r("graph_key", e))?;
        // Nothing flagged is contracted, whatever the record's flags say; the retained groups of (0, 0) are gone from
        // the erasure's copy
        if direct.is_some() {
            own_flags::key_flags(&value, (rr, k), || replayed(record, &m.model)).map_err(|(name, detail)| r(name, detail))?;
        }
        let parts = split_by_monomial(&value).map_err(|e| r("keys", format!("({rr},{k}): {e}")))?;
        in_keys.extend(parts.keys().cloned());
        split.push((rr, k, parts));
    }
    if !in_keys.is_disjoint(&zero_decided) {
        return Err(r("monomials", "a monomial both in the keys and decided all_keys_zero".into()));
    }
    let union: BTreeSet<Monomial> = in_keys.union(&zero_decided).cloned().collect();
    if union != input {
        return Err(r(
            "monomials",
            format!("keys {in_keys:?} with all_keys_zero {zero_decided:?} do not equal the input monomials {input:?} (a term lost or doubled)"),
        ));
    }
    let occ = &record["occurrence_labels"]["monomials"];
    let mut occ_set = BTreeSet::new();
    for x in occ.as_array().ok_or_else(|| r("occurrence_labels", "absent".into()))? {
        occ_set.insert(
            feynkit_renorm::networks::formats::read_monomial(x, "occurrence_labels")
                .map_err(|e| r("occurrence_labels", e.0))?,
        );
    }
    if occ_set != in_keys {
        return Err(r("occurrence_labels", format!("{occ_set:?} are not the keys' monomials {in_keys:?}")));
    }
    // the contraction: value_j = sum_m c_{m,j} V_m (per unbound dimension factor and, with a flavour group, per
    // flavour factor)
    let coord_of: BTreeMap<&Monomial, &CoordinatesLine> = decorations.iter().map(|(l, _, c)| (l, *c)).collect();
    let mut keys = Vec::new();
    for (rr, k, parts) in &split {
        let mut by: BTreeMap<ValueKey, Atom> = BTreeMap::new();
        for (mono, v) in parts {
            let c = coord_of[mono];
            for x in &c.coordinates {
                if x.value.is_zero() {
                    continue;
                }
                let e = by.entry((x.j, x.dimension_factor.clone(), x.flavour.clone())).or_insert(Atom::Zero);
                *e = &*e + &(qi_atom(&x.value) * v);
            }
        }
        let mut values = Vec::new();
        for ((j, dims, flavour), a) in by {
            let a = a.expand();
            if a.is_zero() {
                continue;
            }
            values.push(ContractedValue {
                j,
                dimension_factor: dims,
                flavour,
                value: a.to_canonical_string(),
            });
        }
        if !values.is_empty() {
            keys.push(ContractedKey {
                r: *rr,
                k: *k,
                by_invariant: values,
            });
        }
    }
    keys.sort_by_key(|k| (k.r, k.k));
    // the contracted line: the raw fields copied, the label-bearing ones removed
    let obj = record.as_object().ok_or_else(|| r("record", "not an object".into()))?;
    let mut raw = Map::new();
    let mut removed = Vec::new();
    for (key, x) in obj {
        if REMOVED_FIELDS.contains(&key.as_str()) {
            removed.push(key.clone());
        } else if ["schema", "id", "loops", "status", "legs", "c12"].contains(&key.as_str())
            || CONTRACTED_COPIED.contains(&key.as_str())
            || (direct.is_some() && DIRECT_LINE_FIELDS.contains(&key.as_str()))
            // a DIRECT record's external space travels with its stamp (a tagged record stating one is refused
            // below, as every field this format does not list)
            || (direct.is_some() && key.as_str() == feynkit_renorm::direct::EXTERNAL_SPACE_FIELD)
            || (direct.as_ref().is_some_and(|stamp| stamp.option == "C")
                && OPTION_C_LINE_FIELDS.contains(&key.as_str()))
            // The erased groups of THE erasure's copy travel with the direct stamp (a raw record never carries
            // them: the admission refuses `ErasedGroupsOnRawRecord`)
            || (erasure && key.as_str() == feynkit_renorm::direct_admission::ERASED_GROUPS_FIELD)
        {
            raw.insert(key.clone(), x.clone());
        } else if erasure && key == CLOSED_ELEMENTS_FIELD {
            // the elements of THE erasure's copy that it closed go into the line's `contraction` below
        } else if !["keys", "index_model", "key_form"].contains(&key.as_str()) {
            return Err(r("record_field", format!("a raw field {key} this format does not list (refused)")));
        }
    }
    let line = ContractedLine {
        raw,
        index_model_sha256: m.fingerprint.clone(),
        class_legs: g.legs.clone(),
        decorations: decorations.iter().map(|(l, s, _)| (l.clone(), s.clone())).collect(),
        tool_commit: tool_commit.to_owned(),
        basis_id: basis.id.clone(),
        basis_sha256: basis.sha256.clone(),
        removed_fields: removed,
        keys,
        version: form.version(),
    };
    let mut v = line.to_json();
    if direct.is_some() {
        // the direct stamp: the value form and the schema /2 (the direct fields are in `raw`); and which raw record
        // this is, the one read and not its copy after an erasure
        v["contraction"][RAW_LINE_FIELD] = json!(raw_line_sha256);
        if let Some(closed) = record.get(CLOSED_ELEMENTS_FIELD) {
            v["contraction"][CLOSED_ELEMENTS_FIELD] = closed.clone();
        }
        v["value_form"] = json!(DIRECT_VALUE_FORM);
        v["contraction"]["schema"] = json!(CONTRACTED_SCHEMA_V2);
    }
    match form {
        ValueForm::Plain => {
            let (plain, _) = contracted_line_v1(&v).map_err(|e| r("format_key", format!("{e}")))?;
            ContractedLine::read(&plain, form)
                .map_err(|e| r("format_key", format!("the contracted line does not read back: {e}")))?;
        }
        // a model with a flavour group: an unstamped line is the N_g form; a stamped one is read by the same direct
        // admission and the strict reader in the flavour `/2`
        ValueForm::Flavoured(_) => {
            ContractedLine::read_any(&v, form)
                .map_err(|e| r("format_key", format!("the contracted line does not read back: {e}")))?;
        }
    }
    // The line of an erased record reads back RESOLVED through the same admission (the one flagged-group rule:
    // its `erased_groups` cover its retained groups, each a complete two-decider erasure)
    if erasure {
        let resolved = crate::commands::renormalize::admit_direct_member(&v, "value_form")
            .map_err(|e| r("format_key", format!("the contracted line does not read back: {e}")))?
            .is_some_and(|stamp| !stamp.unresolved());
        if !resolved {
            return Err(r(
                "direct_flagged_constant",
                "erasure_not_resolved: the contracted line of the erased record does not read back resolved"
                    .into(),
            ));
        }
    }
    // the ONE admission: every contracted line written must be admitted
    admit_record(Some(&m.fingerprint), &v).map_err(|e| r(e.name(), format!("the contracted line is not admitted: {e}")))?;
    Ok(v)
}

/// The lines [`class_sum`] holds at a time: a class of any size is summed in parts of this many lines.
const SUM_PART: usize = 256;

/// What a sum is made with.
struct SumContext<'a> {
    inputs: &'a ClassSumInputs,
    model: &'a NetModel,
    engine_model: &'a Model,
    settings: &'a UVgenerationSettings,
    roster: Roster,
}

/// A graph's decoration as step (1) wrote it.
struct Decoration {
    network_sha256: String,
    /// The loop count of its network.
    loops: u32,
    /// Its coordinates are all zero.
    zero: bool,
}

/// The class's graphs of step (1), each with its decorations by their labels.
type Roster = BTreeMap<String, BTreeMap<Monomial, Decoration>>;

/// The roster of the class of `line`: `networks.jsonl` and `coordinates.jsonl` hold the same decorations, of the same
/// networks, as many and of as many graphs as `line` counts ([`check_join`]).
fn read_roster(networks: &Path, line: &ClassBasisLine, form: ValueForm<'_>) -> Result<Roster> {
    let file = |name: &str| networks.join(&line.class).join(name);
    let nets = json_lines(&file("networks.jsonl"))?
        .map(|v| NetworksLine::read(&v?).map_err(|e| eyre!("networks.jsonl: {e}")))
        .collect::<Result<Vec<_>>>()?;
    let coords = json_lines(&file("coordinates.jsonl"))?
        .map(|v| CoordinatesLine::read(&v?, form).map_err(|e| eyre!("coordinates.jsonl: {e}")))
        .collect::<Result<Vec<_>>>()?;
    let joined = check_join(line, &nets, &coords).map_err(|e| eyre!("REFUSED {e}"))?;
    let mut roster = Roster::new();
    for c in &coords {
        let loops = joined[&(c.graph.as_str(), &c.labels)].loops;
        let decoration = Decoration { network_sha256: c.network_sha256.clone(), loops, zero: c.zero };
        roster.entry(c.graph.clone()).or_default().insert(c.labels.clone(), decoration);
    }
    Ok(roster)
}

/// A line of the current part: its reading, the line itself, its direct stamp.
type PartLine = (ContractedLine, Value, Option<DirectStamp>);

/// The parts summed so far: the graphs' entries of the class record, what every line of a class must share (or the
/// distinct values met, judged once every line is read), and per invariant and key the sum of the parts' sums.
#[derive(Default)]
struct PartSums {
    /// How many parts were added.
    parts: usize,
    graphs: BTreeMap<String, ClassGraph>,
    /// The line of the smallest graph id (the header's legs are read from it).
    first: Option<(String, ContractedLine)>,
    /// Lines without a direct stamp exist.
    tagged: bool,
    /// The direct stamps by graph id, but for a stamp without groups that equals one kept: it adds nothing to a join.
    stamps: BTreeMap<String, DirectStamp>,
    /// One line `{id, external_space}` for each distinct statement of the external space.
    spaces: Vec<Value>,
    momentum_eliminated: Option<Option<i64>>,
    loop_ratios: BTreeSet<Option<String>>,
    /// Per graph id `{id, c12}`, as [`group_c12`] reads them.
    witnesses: BTreeMap<String, Value>,
    unclean: u64,
    cleaned: u64,
    sums: BTreeMap<InvariantKey, BTreeMap<(u32, u32), Atom>>,
}

/// Whether a contracted line counts as cleaned in its sum's `c12.cleaned`: the engine's exact reduction ran on its
/// record's keys ([`gammaloop_renorm_forest::groups::record_cleaned`]) or the line carries erased groups. The second
/// adds a line whose groups were erased on coloured elements only, where the record itself states no exact reduction.
/// The end gate counts the same graphs itself, from the raw records and the lines (`direct_readers`).
fn line_cleaned(line: &Value) -> bool {
    gammaloop_renorm_forest::groups::record_cleaned(line)
        || line[feynkit_renorm::direct_admission::ERASED_GROUPS_FIELD].as_array().is_some_and(|groups| !groups.is_empty())
}

impl PartSums {
    /// Adds a part: every line's shared facts, and per invariant the engine's own `group_sum` of the part.
    fn add(&mut self, cx: &SumContext, part: BTreeMap<String, PartLine>) -> Result<()> {
        self.parts += 1;
        for (id, (l, v, stamp)) in &part {
            self.keep(cx, id, l, v, stamp.as_ref())?;
        }
        let mut coordinates: BTreeSet<InvariantKey> = part
            .values()
            .flat_map(|(l, ..)| l.keys.iter().flat_map(|k| k.by_invariant.iter().map(|x| x.key())))
            .collect();
        if coordinates.is_empty() {
            // every key zero for every j: the members are checked by a call without a key
            coordinates.insert(InvariantKey { j: usize::MAX, dimension_factor: BTreeMap::new(), flavour: None });
        }
        for coordinate in coordinates {
            let flat: Vec<Value> = part.values().map(|line| flatten(line, &coordinate)).collect();
            for f in &flat {
                admit_record(Some(&cx.model.fingerprint), f)
                    .map_err(|e| eyre!("REFUSED [{}] before group_sum: {e}", e.name()))?;
            }
            let refs: Vec<&Value> = flat.iter().collect();
            let sum = group_sum(&refs, Some(cx.inputs.order), cx.settings, cx.engine_model)?;
            for (key, value) in sum.keys {
                *self.sums.entry(coordinate.clone()).or_default().entry(key).or_insert(Atom::Zero) += value;
            }
            for key in sum.keys_zero_in_sum {
                self.sums.entry(coordinate.clone()).or_default().entry(key).or_insert(Atom::Zero);
            }
        }
        Ok(())
    }

    /// Keeps what the class record and the checks over all lines need of one line.
    fn keep(&mut self, cx: &SumContext, id: &str, l: &ContractedLine, v: &Value, stamp: Option<&DirectStamp>) -> Result<()> {
        // `group_sum` compares the legs within a part
        if let Some((other, _)) = self.first.as_ref().filter(|(_, first)| first.raw["legs"] != l.raw["legs"]) {
            return Err(eyre!("no group record: graph '{id}' has other legs than '{other}'"));
        }
        if self.first.as_ref().is_none_or(|(first, _)| id < first.as_str()) {
            self.first = Some((id.to_owned(), l.clone()));
        }
        match stamp {
            None => self.tagged = true,
            Some(stamp) => {
                let plain = |s: &DirectStamp| s.retained.is_empty() && s.erased.is_none();
                if !(plain(stamp) && self.stamps.values().any(|kept| kept == stamp)) {
                    self.stamps.insert(id.to_owned(), stamp.clone());
                }
            }
        }
        let space = v.get(feynkit_renorm::direct::EXTERNAL_SPACE_FIELD);
        if !self.spaces.iter().any(|s| s.get(feynkit_renorm::direct::EXTERNAL_SPACE_FIELD) == space) {
            let mut line = json!({"id": id});
            if let Some(space) = space {
                line[feynkit_renorm::direct::EXTERNAL_SPACE_FIELD] = space.clone();
            }
            self.spaces.push(line);
        }
        let eliminated = l.raw.get("momentum_eliminated").and_then(Value::as_i64);
        if *self.momentum_eliminated.get_or_insert(eliminated) != eliminated {
            return Err(eyre!("momentum_eliminated differs between records"));
        }
        self.loop_ratios
            .insert(l.raw.get("loop_ratio").map(|v| v.as_str().map(str::to_owned).unwrap_or_else(|| v.to_string())));
        let mut witness = json!({"id": id});
        if let Some(c12) = l.raw.get("c12") {
            witness["c12"] = c12.clone();
        }
        self.witnesses.insert(id.to_owned(), witness);
        self.unclean += u64::from(gammaloop_renorm_forest::groups::record_unclean(v));
        self.cleaned += u64::from(line_cleaned(v));
        self.graphs.insert(id.to_owned(), class_graph(cx, id, l)?);
        Ok(())
    }

    /// The class's values and the keys whose sum is zero. The sum of ONE part is `group_sum`'s and stands as it is: a
    /// second pass of the engine's canonical form keeps a value but not always its text (seen on W_L_Lbar, an open
    /// spinor line beside a Levi-Civita tensor, the exception of `renormalize`'s KEY_MEANING). The sums of several
    /// parts are added and brought to that form.
    fn finish(&self, cx: &SumContext) -> Result<(Vec<ClassKey>, Vec<ZeroKey>)> {
        let mut keys: BTreeMap<(u32, u32), Vec<InvariantValue>> = BTreeMap::new();
        let mut zeros = Vec::new();
        for (coordinate, sums) in &self.sums {
            let canonical: BTreeMap<(u32, u32), Atom> = if self.parts == 1 {
                sums.iter().filter(|(_, value)| !value.is_zero()).map(|(key, value)| (*key, value.clone())).collect()
            } else {
                let sums = sums.iter().map(|(key, value)| (*key, value.expand())).collect();
                gammalooprs::uv::lorentz::canonical_keys_of(cx.settings, cx.engine_model, &sums)?
            };
            for &(r, k) in sums.keys() {
                let InvariantKey { j, dimension_factor, flavour } = coordinate.clone();
                match canonical.get(&(r, k)) {
                    Some(value) => keys.entry((r, k)).or_default().push(InvariantValue {
                        j,
                        dimension_factor,
                        flavour,
                        value: value.to_canonical_string(),
                        terms: match value.as_view() {
                            AtomView::Add(add) => add.get_nargs() as u64,
                            _ => 1,
                        },
                    }),
                    None => zeros.push(ZeroKey { r, k, j, dimension_factor, flavour }),
                }
            }
        }
        let keys = keys.into_iter().map(|((r, k), by_invariant)| ClassKey { r, k, by_invariant }).collect();
        Ok((keys, zeros))
    }
}

/// A member of `group_sum`: the line's `/1` reading, its direct stamp, and for option C its six fields, which the `/1`
/// reading strips with the direct fields and which are REQUIRED on an option-C document at every graph boundary:
/// copied from the admitted `/2` line.
fn flatten((l, line, stamp_of_line): &PartLine, coordinate: &InvariantKey) -> Value {
    let mut o = l.raw.clone();
    match stamp_of_line {
        Some(stamp) => {
            o.insert("key_form".into(), json!(DIRECT_VALUE_FORM));
            for (field, value) in stamp.fields() {
                o.insert(field.into(), value);
            }
            // the line's external space, which group_sum compares (`MixedExternalSpace`)
            if let Some(space) = line.get(feynkit_renorm::direct::EXTERNAL_SPACE_FIELD) {
                o.insert(feynkit_renorm::direct::EXTERNAL_SPACE_FIELD.into(), space.clone());
            }
            if stamp.option == "C" {
                for field in OPTION_C_LINE_FIELDS {
                    if let Some(value) = line.get(field) {
                        o.insert(field.into(), value.clone());
                    }
                }
            }
        }
        None => {
            o.insert("key_form".into(), json!("bmhv_blocks/2"));
        }
    }
    o.insert(STAMP_FIELD.into(), stamp(&l.index_model_sha256, STATE_CONTRACTED));
    let keys: Vec<Value> = l
        .keys
        .iter()
        .filter_map(|k| {
            k.by_invariant
                .iter()
                .find(|x| x.key() == *coordinate)
                .map(|x| json!({"r": k.r, "k": k.k, "value": x.value}))
        })
        .collect();
    o.insert("keys".into(), json!(keys));
    Value::Object(o)
}

/// The constant of the line `line` of `graph` is resolved by the line alone, every group it retains or erases is the
/// graph's, and every erasure is the line's own: with this build's second decider, by the line's engine and contraction.
/// Tested before lines are joined: the join puts the groups of all lines in one list, where the groups that one line
/// erases would stand for those that another retains.
fn own_groups(graph: &str, line: &Value, stamp: &DirectStamp) -> Result<()> {
    if stamp.unresolved() {
        return Err(eyre!(
            "REFUSED [UnresolvedDirectConstant] graph {graph}: constant_flagged_groups {}, coloured_elements_clean {}, {} \
             retained and {} erased groups",
            stamp.flagged,
            stamp.elements_clean,
            stamp.retained.len(),
            stamp.erased.as_ref().map_or(0, Vec::len)
        ));
    }
    let entries = stamp.erased.as_deref().unwrap_or_default();
    let erased = erased_contents(entries).map_err(|e| eyre!("graph {graph}: {e}"))?;
    if !entries.is_empty() {
        let decider = json!(erasure::second_decider_sha256());
        let own = [
            ("second_decider_sha256", &decider),
            ("engine_commit", &line["gammaloop_id"]),
            ("contraction_tool_commit", &line["contraction"]["tool_commit"]),
        ];
        for (entry, (of, is)) in entries.iter().flat_map(|entry| own.map(|of| (entry, of))) {
            if entry["identity"][of] != *is {
                return Err(eyre!(
                    "REFUSED [OtherErasure] graph {graph}: the group {} is erased with the {of} {}, not {is}",
                    entry["group"],
                    entry["identity"][of]
                ));
            }
        }
    }
    let retained = stamp.retained.iter().map(|group| group["graph"].as_str().unwrap_or_default());
    match retained.chain(erased.iter().map(|group| group.graph.as_str())).find(|of| *of != graph) {
        Some(of) => Err(eyre!("REFUSED [GroupOfAnotherGraph] graph {graph}: its line holds a group of {of:?}")),
        None => Ok(()),
    }
}

/// A graph's entry of the class record. The line names the decorations of the graph in step (1), all of them, each by its
/// network, and has the loop count of those networks, which gives the sign of its weight.
fn class_graph(cx: &SumContext, id: &str, l: &ContractedLine) -> Result<ClassGraph> {
    let own = cx.roster.get(id).ok_or_else(|| {
        eyre!("REFUSED [GraphNotInRoster] class {}: graph {id} has no line in coordinates.jsonl", cx.inputs.class)
    })?;
    let stated: BTreeMap<_, _> = l.decorations.iter().map(|(labels, sha256)| (labels, sha256)).collect();
    if stated.len() != l.decorations.len() || !own.iter().map(|(labels, d)| (labels, &d.network_sha256)).eq(stated) {
        return Err(eyre!(
            "REFUSED [OtherDecorations] graph {id}: the line has the decorations {:?}, coordinates.jsonl has {:?}",
            l.decorations,
            own.iter().map(|(labels, d)| (labels, &d.network_sha256)).collect::<Vec<_>>()
        ));
    }
    // exact integers: a graph without an integer loop count is refused, never read as 0
    let loops = l.raw["loops"].as_i64().ok_or_else(|| {
        eyre::Report::new(feynkit_renorm::exact_int::ExactIntError::new(
            "contract_networks::class_sum",
            "a graph without an integer loop count",
            format!("{id}: {}", l.raw["loops"]),
        ))
    })?;
    if let Some(d) = own.values().find(|d| i64::from(d.loops) != loops) {
        return Err(eyre!("REFUSED [OtherLoopCount] graph {id}: the line has {loops} loops, its network {}", d.loops));
    }
    let order = cx.inputs.order;
    let decorations: Vec<DecorationRef> = l
        .decorations
        .iter()
        .map(|(labels, sha)| DecorationRef {
            labels: labels.clone(),
            network_sha256: sha.clone(),
            computed_zero: own[labels].zero,
        })
        .collect();
    Ok(ClassGraph {
        id: id.to_owned(),
        loops: feynkit_renorm::exact_int::narrow("contract_networks::class_sum", "a loop count", loops)?,
        weight: if feynkit_renorm::exact_int::checked(
            "contract_networks::class_sum",
            "an order minus a loop count",
            "-",
            order,
            loops,
            order.checked_sub(loops),
        )? % 2
            == 0
        {
            1
        } else {
            -1
        },
        computed_zero: !decorations.is_empty() && decorations.iter().all(|d| d.computed_zero),
        decorations,
    })
}

/// Inputs of `class-sum`.
#[derive(Clone, Debug)]
pub struct ClassSumInputs {
    /// The model file.
    pub model: PathBuf,
    /// The class.
    pub class: String,
    /// The class order.
    pub order: i64,
    /// The chunks' `contracted.jsonl`.
    pub contracted: Vec<PathBuf>,
    /// The DOT-only output directory (its `class_bases.jsonl` and the class's `coordinates.jsonl`).
    pub networks: PathBuf,
    /// The engine's commit.
    pub engine_commit: String,
    /// The tool's commit.
    pub tool_commit: String,
    /// The run's row form setting.
    pub row_form: Option<String>,
    /// The output `class_record.json`.
    pub out: PathBuf,
    /// A sum over ONE chunk's contracted lines (`--chunk`; a class of the direct form only): the roster check is not
    /// made and the header's constant is written `partial`, which no final reader takes. `false`: the class's sum
    /// over its whole roster.
    pub chunk: bool,
    /// The graphs to sum, each exactly once: of the class, or with [`ClassSumInputs::chunk`] of the part.
    pub expected: Expected,
}

/// The refusal name of a record written by another engine build than the one a class or a run is made with
/// (`gammaloop_id` against the engine commit; mu_join 1 (e)).
pub const FOREIGN_ENGINE_BUILD: &str = "ForeignEngineBuild";

/// The refusal name of a direct contracted line whose own flags (`checks`) are not clear, as
/// [`gammaloop_renorm_forest::groups::record_unclean`] reads them. A value flagged under clear flags is refused where it is
/// added (`own_flags::key_flags` in `renormalize::group_sum`).
pub const UNCLEAN_LINE: &str = "UncleanLine";

/// The class sum (the barrier): the class record. Every contracted line is admitted, read strictly, and written by the
/// engine build `engine_commit` (its `gammaloop_id`; else `REFUSED [ForeignEngineBuild]`); each key holds each
/// invariant coordinate ([`InvariantKey`]: every field of a contracted value but the value) once, in both methods
/// (`DuplicateInvariantCoordinate`). For the direct form: the summed graphs are the class's step-1 roster, the graphs
/// of `coordinates.jsonl`, exactly (`IncompleteClassRoster`), and the header's `constant` is the join of the members'
/// certificates; with [`ClassSumInputs::chunk`] the roster is not checked and the constant is `partial`; the members'
/// regularization digest is the model's (`ForeignRegularization`).
///
/// In both, the summed graphs are those of [`ClassSumInputs::expected`], each once: `GraphNotSummed`,
/// `GraphNotExpected`, and what [`members`] refuses in the files' lists of refusals. With [`Expected::Gate`] they are
/// the graphs of a class that the end gate of a campaign let pass, and every line is the contraction of the raw record
/// that passed, by this build; the header then states the verdict, the lists and the records
/// ([`feynkit_renorm::campaign`]), and no value depends on them. The refusals are those of [`gated::GatedClass::read`],
/// [`gated::GatedClass::records`] and [`gated::GatedRecords::admit`], and `CampaignMember` for a sum over one chunk.
///
/// Beside the class record of a direct class stands the list of the elements that the contraction closed
/// ([`closed::ClosedInClass`]), written first.
pub fn class_sum(inputs: &ClassSumInputs) -> Result<ClassSum> {
    class_sum_in_parts(inputs, SUM_PART)
}

/// [`class_sum`] with `lines` contracted lines held at a time. The values do not depend on `lines`, nor does the
/// record's text, except in a key with an open spinor line beside a Levi-Civita tensor, whose canonical form is not the
/// only text of its value (`tests/class_sum_parts.rs` compares such a class by value). A class of at most `lines`
/// lines is one `group_sum`.
///
/// # Errors
///
/// As [`class_sum`].
pub fn class_sum_in_parts(inputs: &ClassSumInputs, lines: usize) -> Result<ClassSum> {
    // the class header states the BUILD's commit; the caller's is checked against it (mu_join 1 (c))
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(&inputs.tool_commit).map_err(|e| eyre!(e))?;
    let text = fs::read_to_string(&inputs.model)
        .wrap_err_with(|| format!("could not read the model '{}'", inputs.model.display()))?;
    let m = NetModel::from_text(&text).map_err(|e| eyre!("REFUSED {e}"))?;
    // the graphs to sum, for a campaign with the verdict and the packs, before any line
    let model_sha256 = feynkit_renorm::group_graphs::sha256_hex(text.as_bytes());
    let (expected, gated) = match &inputs.expected {
        Expected::List(path) => (members::listed(path, &inputs.class)?, None),
        Expected::Gate(_) if inputs.chunk => {
            return Err(eyre!("REFUSED [CampaignMember] class {}: the gate judges a class, not one chunk of it", inputs.class));
        }
        Expected::Gate(files) => {
            let class = gated::GatedClass::read(files, &inputs.class, inputs.order, &model_sha256)?;
            let records = class.records()?;
            (records.graphs().cloned().collect(), Some((class, records)))
        }
    };
    let engine_model = load_model(&inputs.model)?;
    let settings = bmhv_settings();
    let cl = class_line(&inputs.networks, &inputs.class)?;
    // the header states the model file of step (1): of a campaign it is the run's and this sum's
    if gated.is_some() && cl.model_file_sha256 != model_sha256 {
        return Err(eyre!("REFUSED [OtherModel] class {}: its networks were built from the model file {}", cl.class, cl.model_file_sha256));
    }
    let basis = cl.basis.clone().ok_or_else(|| eyre!("class {}: no basis", inputs.class))?;
    let concrete = cl.concrete_model.clone().ok_or_else(|| eyre!("class {}: no concrete model", inputs.class))?;
    // the form of the LOADED MODEL: every contracted line, every coordinates line and the class record read in it; a
    // line of another schema, a value without its flavour factor in a model with a flavour group, a word not of the
    // model or not on the class's legs, a repeated key: refused
    let words = FlavourCtx::new(&m, &cl.legs, &inputs.class).map_err(|e| eyre!("REFUSED {e}"))?;
    let form = value_form(&words);
    // before any line: a roster that is short of the class line's counts would hide a graph that no line has
    let roster = read_roster(&inputs.networks, &cl, form)?;
    let cx = SumContext { inputs, model: &m, engine_model: &engine_model, settings: &settings, roster };
    // the contracted records, in parts: memory grows with the class's graphs only by their entries of the class record
    let mut sums = PartSums::default();
    let mut part: BTreeMap<String, PartLine> = BTreeMap::new();
    let mut closed = closed::Closed::new();
    let refusals = members::Refusals::read(&inputs.contracted, &inputs.class)?;
    for (n, p) in inputs.contracted.iter().enumerate() {
        let mut tagged = false;
        for v in json_lines(p)? {
            let v = v?;
            // the ONE admission first (a raw or foreign line refused by its name), then the format
            admit_record(Some(&m.fingerprint), &v)
                .map_err(|e| eyre!("REFUSED [{}] {}: {e}", e.name(), p.display()))?;
            // the form of the LOADED MODEL: without a flavour group, the direct stamp of a /2 line read as /1 with
            // its stamp kept beside; with one, ContractedLine::read_any: an unstamped line is the N_g form, its
            // stamp None (unchanged); a STAMPED line (the one predicate `contracted_line_stamped`) keeps its stamp,
            // from the same admission read_any runs
            let (l, stamp) = read_contracted_line(&v, form).map_err(|e| eyre!("REFUSED {}: {e}", p.display()))?;
            let id = l.raw["id"].as_str().unwrap_or("?").to_owned();
            // a record whose own flags are not clear is never summed: `group_sum` reads the values, not the flags
            if stamp.is_some() && gammaloop_renorm_forest::groups::record_unclean(&v) {
                return Err(eyre!("REFUSED [{UNCLEAN_LINE}] graph {id} ({}): checks {}", p.display(), v["checks"]));
            }
            // the ENGINE IDENTITY of the record (its build, `gammaloop_id`) is the class's engine (mu_join 1 (e))
            let build = v["gammaloop_id"].as_str().unwrap_or("");
            if build != inputs.engine_commit {
                return Err(eyre!(
                    "REFUSED [{FOREIGN_ENGINE_BUILD}] graph {id} ({}): written by the engine build {build:?}, the class \
                     is summed for the engine {:?}",
                    p.display(),
                    inputs.engine_commit
                ));
            }
            match &gated {
                Some((_, records)) => records.admit(&id, &v, tool_commit)?,
                None => held::of_gate(&id, &v, None)?,
            }
            tagged |= stamp.is_none();
            stamp.as_ref().map_or(Ok(()), |stamp| own_groups(&id, &v, stamp))?;
            refusals.admit(n, &id, &v)?;
            if !expected.contains(&id) {
                return Err(eyre!("REFUSED [GraphNotExpected] class {}: '{}' holds {id}", inputs.class, p.display()));
            }
            if l.index_model_sha256 != m.fingerprint {
                return Err(eyre!("graph {id}: contracted with index model {}, the model's is {}", l.index_model_sha256, m.fingerprint));
            }
            if l.basis_id != basis.id || l.basis_sha256 != basis.sha256 {
                return Err(eyre!("graph {id}: contracted on another basis"));
            }
            // A contracted key holds each invariant coordinate (EVERY field of a value but the value, the extensible
            // `InvariantKey`) once, in both methods; a repeated one is refused by the line's reader above
            // (ContractedLine::read: `duplicate_key`, the seam) before the flattening (this sum's own check was
            // unreachable and is deleted)
            if sums.graphs.contains_key(&id) || part.contains_key(&id) {
                return Err(eyre!("graph {id}: two contracted records"));
            }
            let elements = closed_elements(&v["contraction"]).map_err(|e| eyre!("REFUSED {}: {e}", p.display()))?;
            if !elements.is_empty() {
                closed.insert(id.clone(), elements);
            }
            part.insert(id, (l, v, stamp));
            if part.len() >= lines {
                sums.add(&cx, std::mem::take(&mut part))?;
            }
        }
        if !tagged {
            refusals.has_list(n)?;
        }
    }
    if !part.is_empty() {
        sums.add(&cx, part)?;
    }
    refusals.repaired(&inputs.class, &sums.graphs)?;
    let not_summed: Vec<&String> = expected.iter().filter(|graph| !sums.graphs.contains_key(*graph)).collect();
    if let Some(graph) = not_summed.first() {
        return Err(eyre!(
            "REFUSED [GraphNotSummed] class {}: {} of {} expected graphs have no contracted line, the first: {graph}",
            inputs.class,
            not_summed.len(),
            expected.len()
        ));
    }
    // the class's direct stamp: one form for every line, and the class-certificate JOIN of the lines' stamps (the
    // header's; group_sum checks the same join on every sum); the roster is checked below
    if sums.tagged && !sums.stamps.is_empty() {
        return Err(eyre!("class {}: contracted lines of the tagged and of the direct form in one class", inputs.class));
    }
    let direct = if !sums.tagged {
        let members: Vec<DirectStamp> = sums.stamps.values().cloned().collect();
        let joined = crate::commands::renormalize::join_direct_stamps(&members)
            .map_err(|refusal| eyre!("REFUSED class {}: {refusal}", inputs.class))?;
        // the members' symbols are the model's
        let own = crate::commands::renormalize::regularization_sha256(&engine_model)?;
        if joined.regularization_sha256 != own {
            return Err(eyre!(
                "REFUSED [ForeignRegularization] class {}: the members state the regularization digest {}, the model's \
                 is {own}",
                inputs.class,
                joined.regularization_sha256
            ));
        }
        // the roster: a class's sum is the sum over EVERY graph of its step-1 roster, the graphs of
        // `coordinates.jsonl`; a sum over one chunk says so (`--chunk`) and is written `partial`
        if !inputs.chunk {
            let roster: BTreeSet<&String> = cx.roster.keys().collect();
            let summed: BTreeSet<&String> = sums.graphs.keys().collect();
            if roster != summed {
                return Err(eyre!(
                    "REFUSED [IncompleteClassRoster] class {}: the roster's graphs {:?} are not summed, the summed graphs \
                     {:?} are not in the roster (coordinates.jsonl); a sum over one chunk passes --chunk",
                    inputs.class,
                    roster.difference(&summed).collect::<Vec<_>>(),
                    summed.difference(&roster).collect::<Vec<_>>()
                ));
            }
        }
        // A class whose sum would be unresolved (a retained flagged group of a constant, a coloured element whose
        // checks failed) is refused by name; the header states the joined stamp's three flagged-group fields
        if joined.unresolved() {
            return Err(eyre!(
                "REFUSED [UnresolvedDirectConstant] class {}: constant_flagged_groups {}, coloured_elements_clean {:?}, \
                 {} retained groups",
                inputs.class,
                joined.flagged,
                joined.elements_clean,
                joined.retained.len()
            ));
        }
        Some(joined)
    } else {
        if inputs.chunk {
            return Err(eyre!(
                "REFUSED [ChunkOfTaggedClass] class {}: --chunk marks a sum over one chunk of a class of the direct form; \
                 a tagged class record has no constant to mark",
                inputs.class
            ));
        }
        None
    };
    // ONE external space for every line of a direct class, the header's (`None`: every line states none,
    // `d_dimensional`); a mix, an unknown spelling and a tagged line stating one are refused by name
    let space = class_space(&sums.spaces, direct.is_some())
        .map_err(|refusal| eyre!("REFUSED class {}: {refusal}", inputs.class))?;
    let (keys, keys_zero_in_sum) = sums.finish(&cx)?;
    let summary = group_c12(&sums.witnesses.values().collect::<Vec<_>>()).unwrap_or(Value::Null);
    // the header legs, joined to the records by edge
    let (_, first) = sums.first.as_ref().expect("one");
    let rlegs: BTreeMap<i64, &Value> = first.raw["legs"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|l| l["edge"].as_i64().map(|e| (e, l)))
        .collect();
    let mut legs: Vec<ClassLeg> = Vec::new();
    // a record with another number of class legs than the class: refused by name, never an index panic
    if first.class_legs.len() != cl.legs.len() {
        return Err(eyre!(
            "REFUSED [class_legs] graph {}: {} class legs, the class has {}",
            first.raw["id"],
            first.class_legs.len(),
            cl.legs.len()
        ));
    }
    for (k, l) in first.class_legs.iter().enumerate() {
        let edge = l.graph.as_ref().expect("join").edge;
        let rl = rlegs.get(&edge).ok_or_else(|| eyre!("leg {}: edge {edge} not in the record's legs", k + 1))?;
        let mut c = cl.legs[k].clone();
        c.record = Some(RecordJoin {
            edge,
            momentum: rl["momentum"].as_i64().unwrap_or(-1),
            hedge: rl["hedge"].as_i64().unwrap_or(-1),
        });
        legs.push(c);
    }
    // the loop ratio: read from the records (all equal) or, when no record carries it (today's engine), computed from
    // the engine's BMHV settings by the runner's function; the weight (-1)^(order - loops) assumes -1
    let ratios = &sums.loop_ratios;
    let (loop_ratio, loop_ratio_from) = match (ratios.contains(&None), ratios.iter().flatten().collect::<Vec<_>>().as_slice()) {
        (true, []) => (
            gammalooprs::uv::bmhv_order1::loop_ratio(&settings.vakint).to_canonical_string(),
            "engine_settings".to_owned(),
        ),
        (false, [one]) => ((*one).clone(), "records".to_owned()),
        (false, _) => return Err(eyre!("REFUSED [loop_ratio]: the records' loop ratios differ: {ratios:?}")),
        (true, _) => return Err(eyre!("REFUSED [loop_ratio]: some records carry a loop_ratio, others not")),
    };
    if loop_ratio != "-1" {
        return Err(eyre!(
            "REFUSED [loop_ratio]: the loop ratio is {loop_ratio} ({loop_ratio_from}); the weight (-1)^(order - loops) assumes -1"
        ));
    }
    let dimensions: BTreeMap<String, i64> = m
        .block()
        .values
        .as_ref()
        .and_then(|v| v.get(&concrete))
        .map(|cv| {
            cv.dimensions
                .iter()
                .map(|(s, n)| {
                    Ok((
                        s.clone(),
                        feynkit_renorm::exact_int::narrow(
                            "contract_networks::class_sum",
                            "a concrete dimension",
                            *n,
                        )?,
                    ))
                })
                .collect::<std::result::Result<
                    BTreeMap<String, i64>,
                    feynkit_renorm::exact_int::ExactIntError,
                >>()
        })
        .transpose()?
        .unwrap_or_default();
    let record = ClassRecord {
        header: ClassHeader {
            class: inputs.class.clone(),
            order: feynkit_renorm::exact_int::narrow(
                "contract_networks::class_sum",
                "an order",
                inputs.order,
            )?,
            legs,
            model_fingerprint: cl.model_fingerprint.clone(),
            model_file_sha256: cl.model_file_sha256.clone(),
            index_model_sha256: m.fingerprint.clone(),
            concrete_model: concrete,
            engine_commit: inputs.engine_commit.clone(),
            contraction_tool_commit: tool_commit.to_owned(),
            conventions: cl.conventions.clone(),
            heads: cl.heads.clone(),
            momentum_eliminated: sums.momentum_eliminated.flatten(),
            dimensions,
            row_form: inputs.row_form.clone(),
            loop_ratio,
            loop_ratio_from,
            // the direct stamp (feynkit_renorm::direct): none here
            direct: None,
            // its external space too: written into the /2 header below, read by ClassRecord::read_any
            external_space: None,
        },
        basis,
        keys,
        keys_zero_in_sum,
        graphs: sums.graphs.into_values().collect(),
        c12: C12Counts {
            summary,
            unclean: sums.unclean,
            cleaned: sums.cleaned,
        },
        version: form.version(),
    };
    let mut v = record.to_json()?;
    ClassRecord::read(&v, form).map_err(|e| eyre!("the class record does not read back: {e}"))?;
    // the direct stamp in the header and the schema /2 (the option, the constant and the three flagged-group
    // fields), after the /1 reading of the tagged part above
    if let Some(stamp) = &direct {
        v["schema"] = json!(CLASS_RECORD_SCHEMA_V2);
        if let Some(header) = v["header"].as_object_mut() {
            header.insert("value_form".into(), json!(DIRECT_VALUE_FORM));
            header.insert("direct_option".into(), json!(stamp.option));
            // a sum over one chunk is `partial`: no final reader takes it
            let constant = if inputs.chunk {
                feynkit_renorm::networks::formats::PARTIAL_CONSTANT
            } else {
                stamp.constant.as_str()
            };
            header.insert("constant".into(), json!(constant));
            // the joined stamp's three flagged-group fields (the gate reads them on the class record)
            for (field, value) in stamp.d21_fields() {
                header.insert(field.into(), value);
            }
            // Beside them, the union of the members' erased groups (the join's), read by
            // `admit_direct_class_record` with the one flagged-group rule
            if let Some((field, value)) = stamp.erased_field() {
                header.insert(field.into(), value);
            }
            // the lines' external space, only when they state one (every other header unchanged)
            if let Some(space) = space {
                header.insert(feynkit_renorm::direct::EXTERNAL_SPACE_FIELD.into(), json!(space.as_str()));
            }
            if let Some((class, records)) = &gated {
                header.insert(CAMPAIGN_FIELD.into(), json!(class.campaign(records)?));
                header.insert(VALUES_OF_FIELD.into(), json!(class.values_of()));
            }
        }
        // the writer admits its own document with THE admission of the /2 class document (order K for G)
        let mode = if inputs.chunk {
            feynkit_renorm::direct_admission::ClassDocumentMode::ChunkSum
        } else {
            feynkit_renorm::direct_admission::ClassDocumentMode::ClassRecord
        };
        feynkit_renorm::direct_admission::admit_direct_class_document(&v, mode, stamp, form)
            .map_err(|refusal| eyre!("REFUSED class {}: {refusal}", inputs.class))?;
    }
    let text = serde_json::to_string(&v)? + "\n";
    let counts = closed::Counts::of(&closed);
    if direct.is_some() {
        let list = closed::ClosedInClass {
            schema: closed::CLOSED_SCHEMA.into(),
            class: inputs.class.clone(),
            class_record_sha256: feynkit_renorm::group_graphs::sha256_hex(text.as_bytes()),
            counts,
            graphs: closed,
        };
        let path = closed::closed_list(&inputs.out);
        write_whole(&path, &path.with_extension("json.tmp"), &(serde_json::to_string(&list)? + "\n"))?;
    }
    write_whole(&inputs.out, &inputs.out.with_extension("json.tmp"), &text)?;
    Ok(ClassSum { record, document: v, closed: counts })
}

/// The result of [`class_sum`]: the typed class record (its fields through `Deref`) and the FINAL document written to
/// the file, which [`ClassSum::to_json`] returns: for a class of the direct form the `/2` document with the value
/// form, the option and the certificate in its header (the typed record has no field for them).
#[derive(Debug, Clone)]
pub struct ClassSum {
    record: ClassRecord,
    document: Value,
    closed: closed::Counts,
}

impl ClassSum {
    /// The document written to the class record's file.
    pub fn to_json(&self) -> Value {
        self.document.clone()
    }

    /// The elements that the contraction closed, as the list beside the class record counts them.
    pub fn closed(&self) -> closed::Counts {
        self.closed
    }

    /// The typed class record (its tagged part).
    pub fn record(&self) -> &ClassRecord {
        &self.record
    }
}

impl std::ops::Deref for ClassSum {
    type Target = ClassRecord;

    fn deref(&self) -> &ClassRecord {
        &self.record
    }
}

#[cfg(test)]
mod cleaned_tests {
    use serde_json::json;

    use super::line_cleaned;

    /// The class sum's `cleaned` count: the engine's exact reduction on the record's keys, or erased groups on the line.
    #[test]
    fn a_line_with_erased_groups_counts_as_cleaned() {
        let group = json!([{"group": "element:2 ..."}]);
        for (line, cleaned) in [
            (json!({"id": "g"}), false),
            (json!({"id": "g", "erased_groups": []}), false),
            (json!({"id": "g", "erased_groups": group}), true),
            (json!({"id": "g", "exact_reduction": {"groups_tested": 1}}), true),
            (json!({"id": "g", "exact_reduction": {"groups_tested": 1}, "erased_groups": group}), true),
        ] {
            assert_eq!(line_cleaned(&line), cleaned, "{line}");
        }
    }
}

#[cfg(test)]
mod external_space_tests {
    use serde_json::json;

    use super::class_space;
    use feynkit_renorm::direct::ExternalSpace;

    /// A class's lines carry ONE external space into its header; absence is `d_dimensional` and counts against
    /// `four_dimensional`; an unknown spelling and a tagged line stating one are refused by name.
    #[test]
    fn a_class_carries_one_external_space() {
        let none = json!({"id": "g1"});
        let four = json!({"id": "g2", "external_space": "four_dimensional"});
        let full = json!({"id": "g3", "external_space": "d_dimensional"});
        assert_eq!(class_space([&none, &none], true), Ok(None));
        assert_eq!(class_space([&four, &four], true), Ok(Some(ExternalSpace::FourDimensional)));
        assert_eq!(class_space([&full], true), Ok(Some(ExternalSpace::DDimensional)));
        let mixed = class_space([&none, &four], true).unwrap_err();
        assert!(mixed.starts_with("[MixedExternalSpace]") && mixed.contains("none (d_dimensional)"), "{mixed}");
        assert!(class_space([&full, &four], true).unwrap_err().starts_with("[MixedExternalSpace]"));
        let bad = json!({"id": "g4", "external_space": "4d"});
        assert!(class_space([&bad], true).unwrap_err().contains("UnknownExternalSpace"));
        assert!(class_space([&four], false).unwrap_err().starts_with("[PhysicalOnlyFormNotAdmitted]"));
        assert_eq!(class_space([&none], false), Ok(None));
    }
}
