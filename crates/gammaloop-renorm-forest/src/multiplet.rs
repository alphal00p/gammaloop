//! The MULTIPLET route of the groups back-end.
//!
//! For a model whose file has the block `extensions.hepkit_renorm.index_model` (labelled or not) a raw record
//! is NEVER summed: each graph's record needs its tensor network first. So, for such a model:
//!
//! - THE ROUTE is decided by ONE test, [`formulation_of`] (the model has the block), at planning, in every
//!   worker and at the barrier; it must agree with the plan (block + `gamma5-twoloop-plan/3`, or no block +
//!   `/2`) and with the back-end table (`row_form` set exactly for the multiplet route), else
//!   `FormulationMismatch`. A model without the block takes the component route, which this module does not
//!   touch.
//! - THE CONTRACTING UNIT ([`MultipletWorker`]): the engine WITHOUT `--group-record` over the chunk's graphs (raw
//!   records, stamped `raw` by the engine); then STEP (1), the DOT-only mode
//!   (`feynkit_renorm::networks::dotonly::run_class`, in process, one thread) on the chunk's own graph files, every
//!   line of which is compared BY VALUE with the FROZEN run-wide DOT-only outputs (`DotOnlyMismatch`); then STEP (2),
//!   the contraction tool's `contract` (a frozen binary, a run input) on the chunk's raw records with the chunk's
//!   step-(1) outputs; every contracted line is admitted by the ONE admission function
//!   (`feynkit_renorm::record_admission::admit_record`, state `contracted` only: a raw line is refused `RawRecord`)
//!   and must be the chunk's graphs exactly (`ContractedNotTheChunk`). The unit's ROWS are the keys of the tool's
//!   `class-sum` over the chunk's OWN contracted records (`group_sum` on contracted records only), one row per `(r,
//!   k, j, dimension factor)`, `j` in `Row.invariant`.
//! - THE UNIT IN TWO STEPS. `compute` is the evaluation above, in its order and with its failures (a refusal or an
//!   error of the route is a `UnitFailure` at its stage, never a result), up to the class sum. A file compute WRITES
//!   is named by the bytes in memory at the write; a file of the engine, of step (1) or of a tool is read ONCE when
//!   its producer has ended, into the buffer that its decisions use and that names it; then `usage.json` (the graph
//!   ids as read, the timings), the sync and the names. [`unit_checks`] verifies the named files first, then makes
//!   again, in the evaluation's order and by the same helpers, the decisions on them and the final block; a sealed
//!   input is read where the evaluation reads it. Compute and the checks read every named file and sealed input (the
//!   frozen DOT-only outputs, the frozen key form) by ONE reader from the run's root, no link followed at any
//!   component ([`Root`]; compute's typed outcome `Computed::Fault`); outside it are the components above the root,
//!   the tools' executables, and what the generator, step (1) and the tools read themselves (the model, the DOT
//!   files, the tools' logs): there is no integrity guarantee for a producer's by-path inputs during its execution.
//!   The root is accepted in ONE form (absolute, normalised; any other spelling refused by name, `RootForm`, before
//!   anything is parsed or opened) and opened with no link followed at its own name; a path below it is ONE type
//!   ([`RootRel`]), made from a receipt's name as it is or from a full path by removing the root once. A REPLAY gives
//!   the same KIND of outcome on the same named bytes in every process, and the same NAME of a refusal, EXCEPT for a
//!   refusal by the admission of a record whose text the strict reader cannot parse: its name may depend on what the
//!   process parsed before (the process-wide symbol registry; so before the split too). That the work directory the
//!   caller gives is this unit's of this attempt is the CALLER's obligation. The sync of the ancestors of a new work
//!   directory is not made here: the named files alone do not make a unit durable.
//! - THE BARRIER ([`barrier`]): per class of status `generated` whose chunks are all `Values`, the tool's
//!   `class-sum` over every chunk's `contracted.jsonl` (each checked by its sha256 against its unit's record,
//!   each line admitted, the union of the graphs equal to the class's generated graphs: a missing chunk is
//!   refused `MissingChunk`) with the frozen run-wide DOT-only outputs, written to
//!   `merged/<phase>/classes/<class>/class_record.json` and read back strictly (`ClassRecord::read`), its
//!   header compared with the frozen identifiers (`ClassRecordHeader`). The engine's re-sum of raw records is
//!   not run. Classes `proved empty` and `refused` in the plan have no unit and carry their status.
//! - THE FROZEN IDENTIFIERS ([`multiplet_identity`], [`check_frozen`]): written to `RUN/frozen.json` at the first
//!   plan and compared at every plan, worker start and barrier; every identifier that differs is refused BY NAME
//!   (`FrozenIdentifier <name>`). a new identity records the five engine switches ([`ENGINE_SWITCHES`],
//!   [`check_frozen_sealed`]); an earlier identity, frozen without them, is compared as before.
//!
//! The refusal names of this module are [`REFUSALS`]; each message starts with `REFUSED [<name>]`.

use std::collections::{BTreeMap, BTreeSet};
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::direct_admission::{DirectStamp, admit_direct_member, contracted_line_v1, join_direct_stamps};
use feynkit_renorm::group_graphs::{Scheme, sha256_hex};
use feynkit_renorm::group_plan::plan3::{PLAN3_FORMAT, Plan3};
use feynkit_renorm::group_plan::vertex_cut::{VERTEX_ABOVE_CUT, VERTEX_CUT_OVERLAP, VertexCut};
use feynkit_renorm::group_plan::{StageScope, plans_equal_but_scope};
use feynkit_renorm::networks::build::NetModel;
use feynkit_renorm::networks::flavour::{FlavourCtx, value_form};
use feynkit_renorm::networks::formats::{ClassBasisLine, ClassRecord, ContractedLine, ValueForm};
use feynkit_renorm::record_admission::{STATE_CONTRACTED, admit_record, read_stamp};
use gammaloop_renorm::backend::{
    BarrierContext, BarrierOutcome, Computed, DeltaStore, FilesFault, NamedFile, Row, UnitEvaluator, UnitFailure,
    UnitOutcome, UnitSpec, WorkerContext,
};
// the refusal of a root given in another form than the one accepted and the predicate of a plain path are
// run control's: ONE spelling for the driver's command line, its workers and this reader
use gammaloop_renorm::fsutil::{ROOT_FORM, append_line, create_exclusive, plain_path, utc_stamp, write_atomic};
use gammaloop_renorm::packed::source::ExternalSpace;
use serde_json::{Value, json};

use crate::direct_scheme::DirectDeclared;
use crate::groups::{
    CheckedGraph, DotListing, EngineRun, GRAPHS_NOT_CHECKED, LedgerLine, EngineUse, Payload, PlannedGroup, checked_graphs, checked_graphs_path, dots_dir, ensure_dots_cut,
    file_sha256, load_generator, record_cleaned,
    record_unclean, unit_id,
};

/// The run inputs the multiplet route adds to the component route's four (`engine`, `plan`, `rules`,
/// `settings`): the contraction tool binary, the run-wide DOT-only outputs (their `class_bases.jsonl`; the
/// per-class files beside it) and the writer's rank table.
pub const MULTIPLET_INPUTS: [&str; 3] = ["contract_tool", "dot_only", "rank_table"];

/// The row forms of the writer's rank table.
pub const ROW_FORMS: [&str; 3] = ["exact_rank", "default", "basis"];

/// The closed list of this module's refusal names (the admission's names, `RawRecord` and the others, are
/// `feynkit_renorm::record_admission`'s and pass through unchanged).
pub const REFUSALS: [&str; 38] = [
    "FormulationMismatch",
    "ModelFileNameDash",
    "RowFormUnknown",
    "RowFormMismatch",
    "PlanMismatch",
    "ClassBasesMismatch",
    "DotOnlyMismatch",
    "DotOnlyRefused",
    "FrozenIdentifier",
    "ContractRefused",
    "ContractedNotTheChunk",
    "ContractedChanged",
    "MissingChunk",
    "ClassRecordHeader",
    "ForeignEngineBuild",
    "UnidentifiedBinary",
    "UnknownRecordFormat",
    // A direct class record's key coordinate that does not fit a row (rows_of_checked)
    "RowCoordinateOutOfRange",
    // A graph file with a vertex above the run's cut, refused before the engine starts (compute)
    VERTEX_ABOVE_CUT,
    VERTEX_CUT_OVERLAP,
    // a raw record of a direct run under a vertex cut in another external space than its class's ([`space_of_class`])
    EXTERNAL_SPACE_NOT_THE_CLASS,
    // a run of the counterterm graphs without its freeze ([`check_frozen_sealed`]); a graph file or a list of graphs that
    // is not the one that was checked ([`freeze_with_graphs`], compute)
    NOT_FROZEN,
    GRAPHS_NOT_CHECKED,
    // step 4d: a direct run's documents through THE admissions the gate calls, under the gate's own names
    // (`direct_readers`): a raw record, a contracted line, the chunk's class sum
    "DirectRecordNotAdmitted",
    "ContractedNotAdmitted",
    crate::direct_readers::DIRECT_CLASS_NOT_ADMITTED,
    // The pinned side file is not the file at its path ([`with_pins`]); a seed not admitted ([`admit_seed`]);
    // seeded records the engine changed (compute)
    "SecondVerdictsMismatch",
    "SeedRefused",
    "SeedChanged",
    // the gate's checks of a unit's usage against the run's frozen seed ([`usage_engine_step`])
    "ReplayedWithoutSeed",
    "EngineRunInSeededRun",
    "ReplayedUsageMalformed",
    // The sealed seed partition ([`seal_seed_partition`]) refused at the plan or not the unit's seed; a replayed usage
    // of an unseeded unit; a unit outside the partition ([`partition_place`])
    "SeedPartitionMismatch",
    "ReplayedUnseededUnit",
    "UnitOutsideSeedPartition",
    // the switch freeze: a switch value the engine refuses; a production run off the engine's production defaults; a
    // sealed switch record the engine's resolvers do not admit ([`check_frozen_sealed`], [`with_recorded_switches`])
    "EngineSwitchInvalid",
    "EngineSwitchNotProduction",
    "EngineSwitchRecord",
];

/// On the TAGGED path: a record whose EXPLICIT format value is not the base's tagged value is refused under ONE
/// name. The tagged reader never learns another format's spellings; an absent (or `null`) value keeps the base
/// behaviour.
pub const UNKNOWN_RECORD_FORMAT: &str = "UnknownRecordFormat";

/// The kind of a record whose format values [`foreign_format`] reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RecordKind {
    /// A raw record of the engine (`records.jsonl`).
    Raw,
    /// A contracted line (`contracted.jsonl`).
    Contracted,
    /// A class record or a chunk's class sum (`class_record.json`, `chunk_sum.json`).
    Class,
}

/// The format values of a record of each kind (a JSON path) and the base's tagged value of each: the record schema of
/// the engine (`engine_sets::RECORD_SCHEMA`) and the constants of `networks::formats`. The raw record's `key_form` of
/// the tagged multiplet route is the blocks form, `VALUE_FORM`.
fn tagged_format_values(kind: RecordKind) -> &'static [(&'static [&'static str], &'static str)] {
    use feynkit_renorm::engine_sets::RECORD_SCHEMA;
    use feynkit_renorm::networks::formats::{CLASS_RECORD_SCHEMA, CONTRACTED_SCHEMA, KEY_FORM, VALUE_FORM};
    const RAW: [(&[&str], &str); 2] = [(&["schema"], RECORD_SCHEMA), (&["key_form"], VALUE_FORM)];
    const CONTRACTED: [(&[&str], &str); 4] = [
        (&["schema"], RECORD_SCHEMA),
        (&["contraction", "schema"], CONTRACTED_SCHEMA),
        (&["key_form"], KEY_FORM),
        (&["value_form"], VALUE_FORM),
    ];
    const CLASS: [(&[&str], &str); 3] = [
        (&["schema"], CLASS_RECORD_SCHEMA),
        (&["header", "key_form"], KEY_FORM),
        (&["header", "value_form"], VALUE_FORM),
    ];
    match kind {
        RecordKind::Raw => &RAW,
        RecordKind::Contracted => &CONTRACTED,
        RecordKind::Class => &CLASS,
    }
}

/// The format check on the tagged path: the first format value PRESENT in `v` that is not the base's tagged value,
/// as `<field> <value> (the tagged value is <tagged>)` (the value cut at 200 characters); `None` when every format
/// value present is the tagged one. Only an ABSENT member keeps the base behaviour: a present `null` is refused
/// (strict decoding). Reading records from their bytes, use [`foreign_format_bytes`], which also refuses a
/// duplicated member.
pub fn foreign_format(kind: RecordKind, v: &Value) -> Option<String> {
    for (path, tagged) in tagged_format_values(kind) {
        let Some(got) = path.iter().try_fold(v, |x, k| x.get(*k)) else { continue };
        if got.as_str() != Some::<&str>(tagged) {
            let shown: String = got.to_string().chars().take(200).collect();
            return Some(format!("{} {shown} (the tagged value is {tagged:?})", path.join(".")));
        }
    }
    None
}

/// The format check, read STRICTLY from a record's BYTES (a duplicate member is refused BEFORE any map is built,
/// since a map keeps the last of two members and would erase a foreign first one). The format members of `kind` and
/// the objects holding them are visited member by member; a format member (or a holding object) that occurs twice
/// in its object is refused; then the values as [`foreign_format`]. `None` also for bytes that are not a JSON
/// object: the base reader decides those.
pub fn foreign_format_bytes(kind: RecordKind, bytes: &[u8]) -> Option<String> {
    use serde::de::DeserializeSeed;
    let twice = std::cell::RefCell::new(Vec::new());
    let seed = FormatLevel { paths: tagged_format_values(kind), parent: None, twice: &twice };
    let mut de = serde_json::Deserializer::from_slice(bytes);
    let Ok(Some(v)) = seed.deserialize(&mut de) else { return None };
    if let Some(name) = twice.into_inner().into_iter().next() {
        return Some(format!("{name}: the member occurs more than once (refused before any map is built)"));
    }
    foreign_format(kind, &v)
}

/// One object level of [`foreign_format_bytes`]: at the top (`parent` `None`) the format members and the objects that
/// hold one; inside such an object (`parent` its name) its format members. Every other member is skipped unread;
/// the first occurrence of a member is kept, a second one recorded in `twice`. `None`: not an object.
struct FormatLevel<'a> {
    paths: &'static [(&'static [&'static str], &'static str)],
    parent: Option<&'a str>,
    twice: &'a std::cell::RefCell<Vec<String>>,
}

impl FormatLevel<'_> {
    /// (a format member of this level, an object of this level holding format members)
    fn wanted(&self, name: &str) -> (bool, bool) {
        let leaf = self.paths.iter().any(|(p, _)| match self.parent {
            None => p.len() == 1 && p[0] == name,
            Some(parent) => p.len() == 2 && p[0] == parent && p[1] == name,
        });
        let holder = self.parent.is_none() && self.paths.iter().any(|(p, _)| p.len() == 2 && p[0] == name);
        (leaf, holder)
    }
}

impl<'de> serde::de::DeserializeSeed<'de> for FormatLevel<'_> {
    type Value = Option<Value>;
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> std::result::Result<Option<Value>, D::Error> {
        d.deserialize_any(self)
    }
}

impl<'de> serde::de::Visitor<'de> for FormatLevel<'_> {
    type Value = Option<Value>;

    fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("a JSON value")
    }

    fn visit_map<A: serde::de::MapAccess<'de>>(self, mut m: A) -> std::result::Result<Option<Value>, A::Error> {
        let mut out = serde_json::Map::new();
        let mut seen = BTreeSet::new();
        while let Some(name) = m.next_key::<String>()? {
            let (leaf, holder) = self.wanted(&name);
            if !leaf && !holder {
                m.next_value::<serde::de::IgnoredAny>()?;
                continue;
            }
            if !seen.insert(name.clone()) {
                let shown = self.parent.map_or_else(|| name.clone(), |p| format!("{p}.{name}"));
                self.twice.borrow_mut().push(shown);
            }
            let value = if holder {
                m.next_value_seed(FormatLevel { paths: self.paths, parent: Some(&name), twice: self.twice })?
            } else {
                Some(m.next_value::<Value>()?)
            };
            if let Some(value) = value {
                out.entry(name).or_insert(value);
            }
        }
        Ok(Some(Value::Object(out)))
    }

    fn visit_seq<A: serde::de::SeqAccess<'de>>(self, mut s: A) -> std::result::Result<Option<Value>, A::Error> {
        while s.next_element::<serde::de::IgnoredAny>()?.is_some() {}
        Ok(None)
    }

    fn visit_bool<E>(self, _: bool) -> std::result::Result<Option<Value>, E> {
        Ok(None)
    }

    fn visit_i64<E>(self, _: i64) -> std::result::Result<Option<Value>, E> {
        Ok(None)
    }

    fn visit_u64<E>(self, _: u64) -> std::result::Result<Option<Value>, E> {
        Ok(None)
    }

    fn visit_f64<E>(self, _: f64) -> std::result::Result<Option<Value>, E> {
        Ok(None)
    }

    fn visit_str<E>(self, _: &str) -> std::result::Result<Option<Value>, E> {
        Ok(None)
    }

    fn visit_unit<E>(self) -> std::result::Result<Option<Value>, E> {
        Ok(None)
    }
}

/// The source of THE admission function compiled into this binary (its sha256 is a frozen identifier: the
/// guard's code on the runner's side; the engine's side is the engine binary's commit).
pub const ADMISSION_SOURCE: &str = include_str!("../../feynkit-renorm/src/record_admission.rs");

/// The formulation name written into the frozen identifiers and the status.
pub const FORMULATION: &str = "multiplet";

fn refused(name: &str, detail: impl std::fmt::Display) -> eyre::Report {
    debug_assert!(REFUSALS.contains(&name), "{name}");
    eyre!("REFUSED [{name}] {detail}")
}

/// THE test of the route: the index-model sha256 of the model file's block (`Some`: the multiplet route).
pub fn formulation_of(model: &Path) -> Result<Option<String>> {
    let text = std::fs::read_to_string(model)
        .wrap_err_with(|| format!("reading the model {}", model.display()))?;
    let v: Value = serde_json::from_str(&text).wrap_err("the model is not JSON")?;
    Ok(feynkit_renorm::index_model::model_fingerprint(&v))
}

/// The route of a run, checked against the plan's format and the back-end table: `Ok(None)` the component
/// route (no block, plan `/2`, no `row_form`), `Ok(Some(index sha))` the multiplet route (block, plan `/3`,
/// `row_form`); anything else `FormulationMismatch`.
pub fn route(model: &Path, plan: &Path, row_form: Option<&str>) -> Result<Option<String>> {
    let index = formulation_of(model)?;
    let text =
        std::fs::read_to_string(plan).wrap_err_with(|| format!("reading the plan {}", plan.display()))?;
    let format = serde_json::from_str::<Value>(&text)
        .ok()
        .and_then(|v| v["format"].as_str().map(str::to_owned))
        .unwrap_or_default();
    route_of(index, &format, row_form)
}

/// [`route`] on its three facts.
pub fn route_of(index: Option<String>, plan_format: &str, row_form: Option<&str>) -> Result<Option<String>> {
    let plan3 = plan_format == PLAN3_FORMAT;
    match (&index, plan3, row_form.is_some()) {
        (None, false, false) => Ok(None),
        (Some(_), true, true) => Ok(index),
        _ => Err(refused(
            "FormulationMismatch",
            format!(
                "the model {} an index-model block, the plan has format {plan_format:?}, the back-end table {} \
                 row_form: the multiplet route needs all three (block, {PLAN3_FORMAT}, row_form), the component \
                 route none",
                if index.is_some() { "has" } else { "has no" },
                if row_form.is_some() { "sets" } else { "does not set" }
            ),
        )),
    }
}

/// No model file of a run has a `-` in its name (the engine's `import model` reads a restriction from
/// it).
pub fn check_model_file_name(model: &Path) -> Result<()> {
    let name = model
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    if name.contains('-') {
        return Err(refused(
            "ModelFileNameDash",
            format!(
                "the model file name {name:?} has a '-' (the engine's import model reads a restriction from it)"
            ),
        ));
    }
    Ok(())
}

/// The row form of the run is a setting; the model's block must hold that form for every rule of the rank
/// table (its `rows` count equal to the table's count of that form), and no other rule.
pub fn check_row_form(model: &Value, rank_table: &Value, form: &str) -> Result<()> {
    if !ROW_FORMS.contains(&form) {
        return Err(refused(
            "RowFormUnknown",
            format!("row_form {form:?} is not one of {ROW_FORMS:?}"),
        ));
    }
    let rules = model["extensions"]["hepkit_renorm"]["index_model"]["rules"]
        .as_object()
        .ok_or_else(|| refused("RowFormMismatch", "the model's block has no rules object"))?;
    let table = rank_table["layouts"]["multiplet"]["rules"]
        .as_array()
        .ok_or_else(|| refused("RowFormMismatch", "the rank table has no layouts.multiplet.rules"))?;
    let mut differ = Vec::new();
    let mut seen = BTreeSet::new();
    for t in table {
        let name = t["rule"].as_str().unwrap_or("?");
        seen.insert(name.to_owned());
        let want = t["rows"][form].as_u64();
        let have = rules
            .get(name)
            .and_then(|r| r["rows"].as_array())
            .map(|a| a.len() as u64);
        if want.is_none() || have != want {
            differ.push(format!("{name}: model {have:?} rows, table {form} {want:?}"));
        }
    }
    for name in rules.keys() {
        if !seen.contains(name) {
            differ.push(format!("{name}: in the model, not in the rank table"));
        }
    }
    if differ.is_empty() {
        Ok(())
    } else {
        Err(refused(
            "RowFormMismatch",
            format!(
                "the model is not in the row form {form:?} of the rank table ({} rules): {}",
                differ.len(),
                differ.iter().take(8).cloned().collect::<Vec<_>>().join("; ")
            ),
        ))
    }
}

fn input<'a>(inputs: &'a BTreeMap<String, PathBuf>, name: &str) -> Result<&'a PathBuf> {
    inputs
        .get(name)
        .ok_or_else(|| eyre!("the multiplet route needs the run input {name:?}"))
}

/// `<binary>.commit` beside a binary (or `<binary with extension .commit>`), trimmed.
pub fn commit_of(binary: &Path) -> Option<String> {
    std::fs::read_to_string(format!("{}.commit", binary.display()))
        .ok()
        .or_else(|| std::fs::read_to_string(binary.with_extension("commit")).ok())
        .map(|s| s.trim().to_owned())
}

/// The directory of the run-wide DOT-only outputs (the `dot_only` input is its `class_bases.jsonl`).
pub fn dot_only_dir(inputs: &BTreeMap<String, PathBuf>) -> Result<PathBuf> {
    Ok(input(inputs, "dot_only")?
        .parent()
        .ok_or_else(|| eyre!("the dot_only input has no directory"))?
        .to_path_buf())
}

/// The sha256 of a manifest of every per-class file of the DOT-only outputs (`<class>/networks.jsonl` and
/// `<class>/coordinates.jsonl`, sorted): the identity of the outputs beside `class_bases.jsonl`.
pub fn dot_only_manifest_sha256(dir: &Path) -> Result<String> {
    let mut classes: Vec<PathBuf> = std::fs::read_dir(dir)
        .wrap_err_with(|| format!("listing {}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.is_dir())
        .collect();
    classes.sort();
    let mut lines = String::new();
    for c in classes {
        let name = c.file_name().expect("name").to_string_lossy().into_owned();
        for f in ["networks.jsonl", "coordinates.jsonl"] {
            let p = c.join(f);
            if p.exists() {
                lines.push_str(&format!("{name}/{f} {}\n", file_sha256(&p)?));
            }
        }
    }
    Ok(sha256_hex(lines.as_bytes()))
}

/// The model's identity: (file sha256, parsed file, index-model sha256, FeynKit fingerprint).
fn model_identity(model: &Path) -> Result<(String, Value, String, String)> {
    let model_text = std::fs::read_to_string(model)?;
    let model_value: Value = serde_json::from_str(&model_text)?;
    let index = feynkit_renorm::index_model::model_fingerprint(&model_value)
        .ok_or_else(|| refused("FormulationMismatch", "the model has no index-model block"))?;
    let fk = feynkit_model::Model::from_json(&model_text)
        .map_err(|e| eyre!("FeynKit does not load the model: {e}"))?
        .fingerprint()
        .to_string();
    Ok((file_sha256(model)?, model_value, index, fk))
}

/// The identifiers a multiplet run is frozen to, computed from its inputs (no check: [`check_consistency`]).
pub fn multiplet_identity(inputs: &BTreeMap<String, PathBuf>, row_form: &str) -> Result<Value> {
    multiplet_identity_of_runner(inputs, row_form, || {
        // the runner's commit is its BUILD's (`GAMMALOOP_ID` at build time; mu_join 1 (c)), not a file beside it
        Ok((file_sha256(Path::new("/proc/self/exe"))?, feynkit_renorm::build_identity::build_commit().to_owned()))
    })
}

/// [`multiplet_identity`] with the runner's sha256 and commit given by `runner` (the gate computes the identifiers
/// of a run made by ANOTHER runner, the configured worker, and never hashes itself).
pub fn multiplet_identity_of_runner(
    inputs: &BTreeMap<String, PathBuf>,
    row_form: &str,
    runner: impl FnOnce() -> Result<(String, String)>,
) -> Result<Value> {
    let engine = input(inputs, "engine")?;
    let model = input(inputs, "rules")?;
    let plan = input(inputs, "plan")?;
    let tool = input(inputs, "contract_tool")?;
    let dot_only = input(inputs, "dot_only")?;
    let (model_sha, _, index, fk) = model_identity(model)?;
    let pv: Value = serde_json::from_str(&std::fs::read_to_string(plan)?).wrap_err("the plan is not JSON")?;
    let engine_commit = commit_of(engine);
    let mut identity = json!({
        "formulation": FORMULATION,
        "engine_sha256": file_sha256(engine)?,
        "engine_commit": engine_commit,
        "guard": {"engine_commit": engine_commit, "admission_source_sha256": sha256_hex(ADMISSION_SOURCE.as_bytes())},
        "model_sha256": model_sha,
        "model_file_name": model.file_name().map(|n| n.to_string_lossy().into_owned()),
        "model_fingerprint": fk,
        "index_model_sha256": index,
        "plan_sha256": file_sha256(plan)?,
        "plan_format": pv["format"],
        "plan_class_bases_sha256": pv["class_bases_sha256"],
        "settings_sha256": file_sha256(input(inputs, "settings")?)?,
        "dot_only_class_bases_sha256": file_sha256(dot_only)?,
        "dot_only_manifest_sha256": dot_only_manifest_sha256(&dot_only_dir(inputs)?)?,
        "row_form": row_form,
        "rank_table_sha256": file_sha256(input(inputs, "rank_table")?)?,
        "contraction_tool_sha256": file_sha256(tool)?,
        "contraction_tool_commit": commit_of(tool),
    });
    let (runner_sha256, runner_commit) = runner()?;
    identity["runner_sha256"] = json!(runner_sha256);
    identity["runner_commit"] = json!(runner_commit);
    Ok(identity)
}

/// A multiplet run is FROZEN only to IDENTIFIED binaries (mu_join 1 (c), (e)): the engine's and the contraction
/// tool's commits (their `.commit` files) and the runner's build must each be a full commit id; else
/// `UnidentifiedBinary` naming each (an engine without its build identity writes `gammaloop_id: "unidentified"`,
/// and a run frozen to it could not tell its records from another build's). The component route freezes without
/// this check (its byte-identity gate runs delivered binaries without the identity).
pub fn check_identified(identity: &Value) -> Result<()> {
    let bad: Vec<String> = ["engine_commit", "contraction_tool_commit", "runner_commit"]
        .iter()
        .filter(|k| !identity[**k].as_str().is_some_and(feynkit_renorm::build_identity::is_full_commit))
        .map(|k| format!("{k} = {}", identity[*k]))
        .collect();
    if bad.is_empty() {
        Ok(())
    } else {
        Err(refused(
            "UnidentifiedBinary",
            format!(
                "a multiplet run is frozen only to binaries built with their identity (GAMMALOOP_ID = the full commit, \
                 and the `.commit` file beside the engine and the tool): {}",
                bad.join("; ")
            ),
        ))
    }
}

/// THE ENGINE IDENTITY OF A RECORD (mu_join 1 (e)): its `gammaloop_id` (the engine's build) must be the run's
/// frozen `engine_commit`; a record of another build, or of an unidentified one, is refused `ForeignEngineBuild`.
pub fn check_engine_build(record: &Value, engine_commit: &str, at: &str) -> Result<()> {
    let build = record["gammaloop_id"].as_str().unwrap_or("");
    if build == engine_commit {
        Ok(())
    } else {
        Err(refused(
            "ForeignEngineBuild",
            format!(
                "{at}: graph {}: written by the engine build {build:?}, the run is frozen to the engine {engine_commit:?}",
                record["id"].as_str().unwrap_or("?")
            ),
        ))
    }
}

/// The checks of the route on the inputs, each refused by name: the model file name (`ModelFileNameDash`), the
/// row form against the rank table (`RowFormUnknown`, `RowFormMismatch`), the plan's header against the model
/// (`PlanMismatch`) and against the DOT-only outputs (`ClassBasesMismatch`), every class line of the DOT-only
/// outputs against the model (`DotOnlyMismatch`).
pub fn check_consistency(inputs: &BTreeMap<String, PathBuf>, row_form: &str) -> Result<()> {
    let model = input(inputs, "rules")?;
    check_model_file_name(model)?;
    let (model_sha, model_value, index, fk) = model_identity(model)?;
    let rt: Value = serde_json::from_str(&std::fs::read_to_string(input(inputs, "rank_table")?)?)
        .wrap_err("the rank table is not JSON")?;
    check_row_form(&model_value, &rt, row_form)?;
    let pv: Value = serde_json::from_str(&std::fs::read_to_string(input(inputs, "plan")?)?)
        .wrap_err("the plan is not JSON")?;
    let dot_only = input(inputs, "dot_only")?;
    let dot_sha = file_sha256(dot_only)?;
    let mut bad = Vec::new();
    if pv["model"]["sha256"].as_str() != Some(model_sha.as_str()) {
        bad.push(format!("model.sha256 {} (the model file's is {model_sha})", pv["model"]["sha256"]));
    }
    if pv["model"]["fingerprint"].as_str() != Some(fk.as_str()) {
        bad.push(format!("model.fingerprint {} (FeynKit's is {fk})", pv["model"]["fingerprint"]));
    }
    if pv["index_model_sha256"].as_str() != Some(index.as_str()) {
        bad.push(format!("index_model_sha256 {} (the block's is {index})", pv["index_model_sha256"]));
    }
    if !bad.is_empty() {
        return Err(refused("PlanMismatch", format!("the plan /3: {}", bad.join("; "))));
    }
    if pv["class_bases_sha256"].as_str() != Some(dot_sha.as_str()) {
        return Err(refused(
            "ClassBasesMismatch",
            format!(
                "the plan read class_bases.jsonl {}, the run's DOT-only outputs are {dot_sha}",
                pv["class_bases_sha256"]
            ),
        ));
    }
    for (i, l) in std::fs::read_to_string(dot_only)?.lines().filter(|l| !l.trim().is_empty()).enumerate() {
        let v: Value = serde_json::from_str(l)?;
        let line = ClassBasisLine::read(&v).map_err(|e| eyre!("class_bases.jsonl line {}: {}", i + 1, e.0))?;
        if line.model_file_sha256 != model_sha || line.model_fingerprint != fk || line.index_model_sha256 != index {
            return Err(refused(
                "DotOnlyMismatch",
                format!(
                    "class_bases.jsonl class {}: made from model file {} / fingerprint {} / index model {}, the run's \
                     are {model_sha} / {fk} / {index}",
                    line.class, line.model_file_sha256, line.model_fingerprint, line.index_model_sha256
                ),
            ));
        }
    }
    Ok(())
}

/// The names of the identifiers that differ between a frozen set and the current one (every key of either),
/// each with both values.
pub fn frozen_differences(was: &Value, now: &Value) -> Vec<String> {
    let keys: BTreeSet<&String> = was
        .as_object()
        .into_iter()
        .flat_map(|o| o.keys())
        .chain(now.as_object().into_iter().flat_map(|o| o.keys()))
        .collect();
    keys.into_iter()
        .filter(|k| was[k.as_str()] != now[k.as_str()])
        .map(|k| format!("{k}: frozen {} now {}", was[k.as_str()], now[k.as_str()]))
        .collect()
}

/// The key of a frozen identity holding the engine switches, an allow-listed map of exactly the five
/// (`gammalooprs::engine_switches::NAMES`) to their effective values. Nothing else of an environment is recorded.
pub const ENGINE_SWITCHES: &str = "engine_switches";

/// The key a CONTROL run's frozen identity carries (`[backend] control_switches = true`, [`RunPins`]); a
/// production identity has none.
pub const ENGINE_SWITCHES_CONTROL: &str = "engine_switches_control";

/// The five engine switches as THIS process's environment holds them, resolved by the engine's own resolvers
/// (`gammalooprs::engine_switches::resolve`), defaults included; only the five names are read. In the worker this is
/// the environment the engine inherits ([`run_tool`] sets none of the five), so the worker's check compares what the
/// engine sees.
///
/// # Errors
///
/// `EngineSwitchInvalid`: every switch whose value the engine refuses, by name (never the value).
pub fn engine_switches_now() -> Result<gammalooprs::engine_switches::EffectiveSwitches> {
    engine_switches_of(|name| std::env::var_os(name))
}

/// [`engine_switches_now`] on the environment `lookup` (a switch's name to its value, `None` when unset).
///
/// # Errors
///
/// `EngineSwitchInvalid`, as [`engine_switches_now`].
pub fn engine_switches_of(
    lookup: impl Fn(&str) -> Option<std::ffi::OsString>,
) -> Result<gammalooprs::engine_switches::EffectiveSwitches> {
    gammalooprs::engine_switches::resolve(lookup).map_err(|e| refused("EngineSwitchInvalid", e))
}

/// `identity` with the engine switches `switches` recorded ([`ENGINE_SWITCHES`]; a control run's
/// [`ENGINE_SWITCHES_CONTROL`] too). A production run (`pins.control_switches` false, the default) admits only the
/// engine's production defaults: Off/Shadow and every diagnostic setting run on the controls only.
///
/// # Errors
///
/// `EngineSwitchNotProduction`: a production run with a switch off its default, each such switch named with its
/// effective value and its default.
pub fn with_engine_switches(
    mut identity: Value,
    switches: &gammalooprs::engine_switches::EffectiveSwitches,
    pins: &RunPins,
) -> Result<Value> {
    if !pins.control_switches {
        let off = gammalooprs::engine_switches::non_production(switches);
        if !off.is_empty() {
            return Err(refused(
                "EngineSwitchNotProduction",
                format!(
                    "a production run admits only the engine's production defaults: {} (Off/Shadow and every \
                     diagnostic setting run on the controls only, `[backend] control_switches = true`)",
                    off.join("; ")
                ),
            ));
        }
    }
    identity[ENGINE_SWITCHES] = json!(switches);
    if pins.control_switches {
        identity[ENGINE_SWITCHES_CONTROL] = json!(true);
    }
    Ok(identity)
}

/// The identity to compare with the frozen one `was`, or to freeze (`was` `None`): `now` with the engine switches
/// recorded ([`with_engine_switches`]), unless `was` is an EARLIER identity, frozen without them, which is compared
/// as before, byte for byte (the record applies to new identities only).
///
/// # Errors
///
/// [`with_engine_switches`]'s.
pub fn identity_with_switches(
    was: Option<&Value>,
    now: Value,
    switches: &gammalooprs::engine_switches::EffectiveSwitches,
    pins: &RunPins,
) -> Result<Value> {
    match was {
        Some(was) if was.get(ENGINE_SWITCHES).is_none() => Ok(now),
        _ => with_engine_switches(now, switches, pins),
    }
}

/// The refusal of a run whose identifiers `now` differ from those it was frozen to (`was`): every one that differs
/// named with both values ([`frozen_differences`]).
///
/// # Errors
///
/// `FrozenIdentifier`.
pub fn refuse_changed_identity(was: &Value, now: &Value) -> Result<()> {
    let differ = frozen_differences(was, now);
    if differ.is_empty() {
        return Ok(());
    }
    Err(refused(
        "FrozenIdentifier",
        format!(
            "the run's identifiers differ from those it was frozen to: {} (a changed input needs a new run directory)",
            differ.join("; ")
        ),
    ))
}

/// The gate's recomputation (`groups_gate`): the engine switches are no file, so the SEALED record of a new identity
/// is admitted again, by the engine's own resolvers (`gammalooprs::engine_switches::admit_recorded`: exactly the five
/// names, each value canonical) and by the run's role ([`with_engine_switches`]), and then stands as sealed; an
/// identity sealed without the record (an earlier one) is returned as it is.
///
/// # Errors
///
/// `EngineSwitchRecord`: a record that is not a map of names to values, or one the engine's resolvers do not admit
/// (never a value quoted); [`with_engine_switches`]'s.
pub fn with_recorded_switches(identity: Value, sealed: &Value, pins: &RunPins) -> Result<Value> {
    let Some(record) = sealed.get(ENGINE_SWITCHES) else {
        return Ok(identity);
    };
    let record: BTreeMap<String, String> = serde_json::from_value(record.clone())
        .map_err(|_| refused("EngineSwitchRecord", "the sealed engine switches are not a map of names to values"))?;
    let admitted =
        gammalooprs::engine_switches::admit_recorded(&record).map_err(|e| refused("EngineSwitchRecord", e))?;
    with_engine_switches(identity, &admitted, pins)
}

/// Freezes a multiplet run's identifiers at its first call (after [`check_consistency`]); at every later call (plan,
/// worker start, barrier) the identifiers are compared FIRST and every one that differs is refused BY NAME
/// (`FrozenIdentifier <name>: frozen. now ..`), then the consistency checks run again. Returns the frozen set. The
/// identifiers carry run control's `pins` ([`with_pins`]: `second_verdicts_sha256`, `seed_source`), each only when
/// pinned (without pins, `frozen.json` byte-identical to before). [`check_frozen_sealed`] without a seal's binding,
/// so it NEVER makes a seeded run's first freeze (`SeedPartitionMismatch`, nothing written): that freeze is
/// published only by the seal's caller (the plan, `groups-frozen`), bound to what the seal derived.
pub fn check_frozen(
    run_dir: &Path,
    inputs: &BTreeMap<String, PathBuf>,
    row_form: &str,
    pins: &RunPins,
) -> Result<Value> {
    check_frozen_sealed(run_dir, inputs, row_form, pins, None)
}

/// [`check_frozen`] at a run's first plan and `groups-frozen`, with `seal`, what the seal of the run's seed partition
/// derived ([`seal_seed_partition_bound`]). Only a SEEDED run's FIRST freeze (`pins.seed`, no `frozen.json`) changes:
/// it is published only when the identifiers computed now name the seal's partition bytes, results digest and barrier
/// digest or marker of a source without one ([`SeedSealBinding`]), all three compared BEFORE anything is written, so a
/// source changed between the seal and the freeze (a result replaced, the marker of a source without a barrier record
/// constant) never freezes a results digest the partition was not derived from; without a binding it is refused. An
/// existing freeze is compared as before (the binding unused), and an unseeded run freezes as before.
///
/// FIRST the five engine switches of this process's environment are resolved by the engine's own resolvers
/// ([`engine_switches_now`]); a first freeze records them ([`identity_with_switches`]), and every later call resolves
/// them again and compares them with every other identifier, refused by name on any effective mismatch, before any
/// work. An identity frozen without them (an earlier one) is compared as before.
///
/// A run of the counterterm graphs is compared only: it is frozen by [`freeze_with_graphs`], and without that freeze
/// nothing starts.
///
/// # Errors
///
/// [`NOT_FROZEN`]; [`check_frozen`]'s; a seeded run's first freeze without a binding or of another binding: `SeedPartitionMismatch`,
/// naming each differing field with both values (no `frozen.json` written); `EngineSwitchInvalid`,
/// `EngineSwitchNotProduction` ([`with_engine_switches`]).
pub fn check_frozen_sealed(
    run_dir: &Path,
    inputs: &BTreeMap<String, PathBuf>,
    row_form: &str,
    pins: &RunPins,
    seal: Option<&SeedSealBinding>,
) -> Result<Value> {
    let path = crate::groups::frozen_path(run_dir);
    if pins.vertex_cut == VertexCut::Counterterms && !path.exists() {
        return Err(refused(NOT_FROZEN, format!("{}: there is none; `groups-frozen` with the table of the checked graphs makes it, once", path.display())));
    }
    frozen_or_first(run_dir, inputs, row_form, pins, seal)
}

/// The refusal of a run of the counterterm graphs that has no freeze.
pub const NOT_FROZEN: &str = "NotFrozen";

/// The key of a frozen identity with the digest of the table of the checked graphs ([`checked_graphs_path`]).
pub const CHECKED_GRAPHS_SHA256: &str = "checked_graphs_sha256";

/// The one freeze of a run of the counterterm graphs, after its graph files were checked: `table` is what that check
/// wrote, `sha256` its digest as the check's document states it. The table is kept in the run and its digest is one of
/// the identifiers, so that every later step compares it. The classes with a folder of graph files must be those of the
/// table; each file and each list is compared by the worker that takes it.
///
/// # Errors
///
/// A run of other graphs, or one that is frozen; [`GRAPHS_NOT_CHECKED`]; those of [`check_frozen_sealed`].
pub fn freeze_with_graphs(run_dir: &Path, inputs: &BTreeMap<String, PathBuf>, row_form: &str, pins: &RunPins, table: &Path, sha256: &str) -> Result<Value> {
    let frozen = crate::groups::frozen_path(run_dir);
    if pins.vertex_cut != VertexCut::Counterterms || frozen.exists() {
        return Err(eyre!("{}: it exists, or the run is not one of the counterterm graphs (nothing written)", frozen.display()));
    }
    let bytes = std::fs::read(table).wrap_err_with(|| format!("{}", table.display()))?;
    let have = sha256_hex(&bytes);
    if have != sha256 {
        return Err(refused(GRAPHS_NOT_CHECKED, format!("{}: sha256 {have}, the check states {sha256}", table.display())));
    }
    let mut folders = BTreeSet::new();
    let dots = run_dir.join("dots");
    for entry in std::fs::read_dir(&dots).wrap_err_with(|| format!("{}", dots.display()))? {
        let entry = entry?;
        if entry.file_type()?.is_dir() {
            folders.insert(entry.file_name().to_string_lossy().into_owned());
        }
    }
    let classes: BTreeSet<String> = checked_graphs(&bytes, None)?.into_keys().collect();
    if folders != classes {
        let other: Vec<_> = folders.symmetric_difference(&classes).collect();
        return Err(refused(GRAPHS_NOT_CHECKED, format!("{}: these classes have graph files or were checked, but not both: {other:?}", dots.display())));
    }
    let kept = checked_graphs_path(run_dir);
    if !create_exclusive(&kept, &bytes)? && std::fs::read(&kept)? != bytes {
        return Err(refused(GRAPHS_NOT_CHECKED, format!("{}: another table than {}", kept.display(), table.display())));
    }
    frozen_or_first(run_dir, inputs, row_form, pins, None)
}

/// [`check_frozen_sealed`], the first freeze included.
fn frozen_or_first(
    run_dir: &Path,
    inputs: &BTreeMap<String, PathBuf>,
    row_form: &str,
    pins: &RunPins,
    seal: Option<&SeedSealBinding>,
) -> Result<Value> {
    // The engine switches resolved FIRST, so a value the engine refuses is refused before launch or resume
    let switches = engine_switches_now()?;
    let now = with_pins(multiplet_identity(inputs, row_form)?, pins, run_dir)?;
    // The plan's order is the config's, BEFORE the route's sealed-order exemption (which reads the config's
    // order) and before any freeze is written
    plan_order_is_the_runs(&now, inputs, pins)?;
    // the pre-use route decided and its record checked on the bytes this identity hashes, before the first freeze and
    // before every later comparison (plan, start, resume, worker open, barrier). The run's OWN freeze decides the
    // phase, never a caller's argument: before it the record's composition is read and checked against the trusted
    // digest ([`with_model_admission_before_seal`]); after it the frozen identity, which carries that digest, is
    // compared and no file of the maker is read ([`with_model_admission`])
    let path = crate::groups::frozen_path(run_dir);
    let sealed = path.exists();
    let now = if sealed { with_model_admission(now, inputs, pins)? } else { with_model_admission_before_seal(now, inputs, pins)? };
    if sealed {
        let was: Value = serde_json::from_str(&std::fs::read_to_string(&path)?)
            .wrap_err_with(|| format!("{}", path.display()))?;
        // The switches resolved again and compared with every other identifier, before any work
        let now = identity_with_switches(Some(&was), now, &switches, pins)?;
        refuse_changed_identity(&was, &now)?;
        check_consistency(inputs, row_form)?;
        return Ok(was);
    }
    let now = identity_with_switches(None, now, &switches, pins)?;
    if pins.seed.is_some() {
        seal_binds_first_freeze(&path, &now, seal)?;
    }
    check_consistency(inputs, row_form)?;
    check_identified(&now)?;
    let text = serde_json::to_string_pretty(&now)?;
    if create_exclusive(&path, text.as_bytes())? {
        return Ok(now);
    }
    // another process froze it meanwhile: compare with it
    frozen_or_first(run_dir, inputs, row_form, pins, seal)
}

/// A seeded run's first freeze `now` against its seal's binding ([`check_frozen_sealed`]): the frozen
/// `seed_source`'s `partition_sha256`, `results_digest` and `barrier_record_sha256` must be the seal's.
///
/// # Errors
///
/// `SeedPartitionMismatch`: no binding (the caller is not the seal's); each field that differs, with both values.
fn seal_binds_first_freeze(path: &Path, now: &Value, seal: Option<&SeedSealBinding>) -> Result<()> {
    let Some(seal) = seal else {
        return Err(refused(
            "SeedPartitionMismatch",
            format!(
                "{}: not frozen yet, and a seeded run's first freeze is published only by its seal (the plan or \
                 `groups-frozen`, which seal the seed partition first)",
                path.display()
            ),
        ));
    };
    let pinned = &now["seed_source"];
    let differ: Vec<String> = seal
        .fields()
        .into_iter()
        .filter(|(k, sealed)| pinned[*k] != *sealed)
        .map(|(k, sealed)| format!("{k}: sealed {} now {}", json!(sealed), pinned[k]))
        .collect();
    if differ.is_empty() {
        return Ok(());
    }
    Err(refused(
        "SeedPartitionMismatch",
        format!(
            "{}: the seed source changed between the seal of the partition and the run's first freeze: {} (no freeze \
             written; the next plan derives the partition again)",
            path.display(),
            differ.join("; ")
        ),
    ))
}

/// The second decider's side file, pinned in run control's own config (`[backend] second_verdicts = {path,
/// sha256}` of `config.in.toml`; NOT the engine's settings, so no record-producing identifier changes). Frozen as
/// `second_verdicts_sha256` ([`with_pins`]); every `contract` call of the run gets `--second-verdicts PATH
/// --second-verdicts-sha256 HEX --engine-model-sha256 HEX` (the last: the frozen `model_sha256`).
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SecondVerdictsPin {
    /// The side file.
    pub path: PathBuf,
    /// Its sha256.
    pub sha256: String,
}

/// The run's PRE-USE model admission record (`feynkit_renorm::model_admission`, kind `pre_use`), pinned in run
/// control's own config like [`SecondVerdictsPin`] (`[backend] model_admission = {path, sha256}`; NOT the engine's
/// settings). The pin enters the science text and so the plan hash, every reader of the run reads it through
/// [`RunPins`], and [`with_model_admission`] checks the record and freezes its digest as `model_admission_sha256`.
/// Absent: as before (a run off the pre-use route).
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModelAdmissionPin {
    /// The record file.
    pub path: PathBuf,
    /// Its sha256: the plan's `model_admission_sha256`.
    pub sha256: String,
    /// The TRUSTED composition of the run's record (`[backend] model_admission.composition_producer_sha256`): the
    /// sha256 of the composition's producer report, stated here, outside the record. Required on the pre-use route:
    /// the run's first freeze reads the composition's report by it and its store, checked against the record; every
    /// later reader compares it with the record and the frozen identity only ([`MODEL_ADMISSION_COMPOSITION`]).
    /// Absent: a config as before (refused on the route,
    /// `ModelAdmissionCompositionAnchorOwed`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub composition_producer_sha256: Option<String>,
}

/// The identity key under which a run on the pre-use route freezes its TRUSTED composition: the composition producer
/// report's sha256 its first freeze checked the record's composition files against
/// ([`ModelAdmissionPin::composition_producer_sha256`]). Absent off the route (every other identity as before).
pub const MODEL_ADMISSION_COMPOSITION: &str = "model_admission_composition_producer_sha256";

/// The run whose kept raw records seed this run's units (`[backend] seed = {source_run}`; [`admit_seed`]). Frozen as
/// `seed_source` ([`with_pins`]).
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SeedPin {
    /// The source run's directory.
    pub source_run: PathBuf,
    /// THE EXPECTED unseeded units (the double entry), `[{group, chunk}, ...]`: exactly the units the source run
    /// did not seal, as its own barrier record names them ([`source_unfinished`]). Required with every seed (no
    /// default): the plan refuses a computed list that differs (`SeedPartitionMismatch`), so a missing kept record
    /// never silently becomes an engine run.
    pub unseeded_units: Vec<UnitRef>,
}

/// One unit of a run by its group and chunk.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct UnitRef {
    /// The group (class).
    pub group: String,
    /// The chunk.
    pub chunk: usize,
}

/// A SEEDED unit of a run's sealed partition: the admitted source unit ([`admit_seed`]) whose records and journal
/// the unit replays.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SeededUnit {
    /// The group.
    pub group: String,
    /// The chunk.
    pub chunk: usize,
    /// The sha256 of the chunk's graph list (the source's sealed `graph_ids_sha256`).
    pub graph_ids_sha256: String,
    /// The source unit's work directory, relative to the source run.
    pub work_dir: String,
    /// The sha256 of the source unit's `records.jsonl` (its sealed `records_sha256`).
    pub records_sha256: String,
    /// The sha256 of the source unit's journal, as admitted (frozen here).
    pub journal_sha256: String,
    /// The sha256 of the source unit's `usage.json`.
    pub usage_sha256: String,
}

/// THE SEALED SEED PARTITION of a seeded run: every planned unit of the run in exactly one of `seeded_units` (an
/// admitted sealed source unit) and `unseeded_units` (exactly the source's unfinished units, [`source_unfinished`]),
/// written once at the run's first plan ([`seal_seed_partition`], `RUN/` [`SEED_PARTITION`]) and bound by its sha256 in
/// the frozen `seed_source.partition_sha256` ([`with_pins`]).
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SeedPartition {
    /// The source run's directory, as the seed pin names it.
    pub source_run: String,
    /// The `record_sha256` of the source's sealed barrier record the unseeded units were read from.
    pub source_barrier_record_sha256: String,
    /// The seeded units, by (group, chunk).
    pub seeded_units: Vec<SeededUnit>,
    /// The unseeded units, by (group, chunk): each runs the engine fresh, the run's frozen engine.
    pub unseeded_units: Vec<UnitRef>,
    /// The seed-route scope extension ([`scope_extension`]), when this run's plan widens the source's stage scope;
    /// absent otherwise, and then not written (the partition's bytes are exactly those without it).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scope_extension: Option<ScopeExtension>,
}

/// THE SEED-ROUTE SCOPE EXTENSION of a seeded run: a COMPLETED, SEALED direct `stages_1_2` source seeds a SEPARATE
/// direct `no_stage5` run of the same plan up to the `stage_scope` stamp. Its units are EXACTLY the planned units
/// the run's scope adds (their stage excluded by the source's scope, admitted by the run's): the run's
/// `unseeded_units`, each run by the engine, and required in the pin's `unseeded_units` (the double entry stays).
/// Every other planned unit (a primary one) is seeded from the source's sealed evidence.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScopeExtension {
    /// The source's frozen `plan_sha256`, verified against the bytes of the source's configured plan.
    pub source_plan_sha256: String,
    /// The sha256 of this run's plan.
    pub plan_sha256: String,
    /// The sha256 of the two plans without their `stage_scope` stamp (`group_plan::plans_equal_but_scope`).
    pub plans_without_stamp_sha256: String,
    /// The source's stage scope (`stages_1_2`).
    pub source_scope: String,
    /// This run's stage scope (`no_stage5`).
    pub scope: String,
    /// The added units, by (group, chunk).
    pub units: Vec<UnitRef>,
}

/// The file of a seeded run's sealed partition, in its run directory.
pub const SEED_PARTITION: &str = "seed_partition.json";

/// `RUN/seed_partition.json` ([`SEED_PARTITION`]).
pub fn seed_partition_path(run_dir: &Path) -> PathBuf {
    run_dir.join(SEED_PARTITION)
}

/// The fixed text of the source's barrier record digest when the source's drive stopped BEFORE its barrier (no
/// `merged/<phase>/barrier.json`): the partition's `source_barrier_record_sha256` and the frozen
/// `seed_source.barrier_record_sha256` hold it ([`with_pins`], [`seal_seed_partition`]'s derived mode). A source that
/// writes its barrier record later changes the frozen identity, so the run refuses (`FrozenIdentifier`).
pub const SOURCE_STOPPED_BEFORE_BARRIER: &str = "none: source stopped before its barrier (L5)";

/// The place of a unit in its run's sealed partition ([`partition_place`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PartitionPlace {
    /// A seeded unit: replayed from this admitted source unit, no engine.
    Seeded(SeededUnit),
    /// An unseeded unit: the engine runs fresh.
    Unseeded,
}

/// Run control's own pins of a multiplet run, from `[backend]`: none by default, and then every behaviour and
/// every byte as before.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RunPins {
    /// The second decider's side file.
    pub second_verdicts: Option<SecondVerdictsPin>,
    /// The seed source.
    pub seed: Option<SeedPin>,
    /// `[backend] control_switches = true` declares a CONTROL run, whose engine switches may hold any value the engine
    /// admits; `false` (the default, absent): a production run, admitted only with the engine's production defaults
    /// ([`with_engine_switches`]).
    pub control_switches: bool,
    /// The run's pre-use record ([`ModelAdmissionPin`], `[backend] model_admission`); `None`: none given.
    pub model_admission: Option<ModelAdmissionPin>,
    /// The run's order as its config states it (`[backend] order`, read exactly), the order the pre-use route
    /// is decided at ([`with_model_admission`]), never a plan's. `None` only for pins built without a config (test
    /// fixtures): a SYMBOLIC run model is then refused (`PreUseOrderNotStated`).
    pub run_order: Option<u32>,
    /// The vertex cut the run's config states (`[backend] max_vertex_loop_order = 0`); it must be the plan's
    /// ([`cut_is_the_runs`]), so neither document turns the cut on alone.
    pub vertex_cut: VertexCut,
}

impl RunPins {
    /// The pins of a run's `[backend]` table (the gate reads the run's own config with it; the back-end reads the
    /// same keys in its own config, `GroupsConfig::pins`).
    ///
    /// # Errors
    ///
    /// A pin of another shape; an order that is not an exact `u32`.
    pub fn of_backend(backend: &toml::Table) -> Result<Self> {
        Ok(Self {
            model_admission: backend
                .get("model_admission")
                .cloned()
                .map(|v| v.try_into::<ModelAdmissionPin>())
                .transpose()
                .wrap_err("[backend] model_admission")?,
            run_order: match backend.get("order") {
                None => None,
                Some(_) => Some(crate::groups_gate::config_order(backend, "multiplet::RunPins::of_backend")?),
            },
            vertex_cut: VertexCut::read_table(backend).map_err(|e| eyre!("[backend]: {e}"))?,
            second_verdicts: backend
                .get("second_verdicts")
                .cloned()
                .map(|v| v.try_into::<SecondVerdictsPin>())
                .transpose()
                .wrap_err("[backend] second_verdicts")?,
            seed: backend
                .get("seed")
                .cloned()
                .map(|v| v.try_into::<SeedPin>())
                .transpose()
                .wrap_err("[backend] seed")?,
            control_switches: backend
                .get("control_switches")
                .cloned()
                .map(|v| v.try_into::<bool>())
                .transpose()
                .wrap_err("[backend] control_switches")?
                .unwrap_or(false),
        })
    }
}

/// The frozen identity with run control's pins ([`check_frozen`] and the gate's recomputation, `groups_gate`):
/// `second_verdicts_sha256`, the pin's sha256 once the file at its path is checked to have it
/// (`SecondVerdictsMismatch` otherwise), and `seed_source = {run_dir, results_digest, barrier_record_sha256,
/// partition_sha256}` ([`seed_results_digest`]; the source's barrier record, [`source_unfinished`], or
/// [`SOURCE_STOPPED_BEFORE_BARRIER`] without one, with no probe here: the sha256 of the run's sealed partition
/// `run_dir/`[`SEED_PARTITION`], which must exist: the plan seals it BEFORE the run's first freeze,
/// [`seal_seed_partition`]), each ONLY when pinned: without pins the identity, and so `frozen.json`, is
/// byte-identical to before. A run of the counterterm graphs has [`CHECKED_GRAPHS_SHA256`] in it. A partition with
/// a [`ScopeExtension`] (read from the same bytes as `partition_sha256`) binds the destination plan it was derived
/// on: its `plan_sha256` must be the identity's.
///
/// # Errors
///
/// The side file unreadable or of another sha256; the seed source's results or barrier record unreadable; the
/// partition absent, not a seed partition, or with a scope extension derived on another plan than the identity's
/// `plan_sha256` (`SeedPartitionMismatch`, naming both digests), or unreadable.
pub fn with_pins(mut identity: Value, pins: &RunPins, run_dir: &Path) -> Result<Value> {
    if pins.vertex_cut == VertexCut::Counterterms {
        let table = checked_graphs_path(run_dir);
        let bytes = std::fs::read(&table).map_err(|e| refused(GRAPHS_NOT_CHECKED, format!("{}: {e}", table.display())))?;
        identity[CHECKED_GRAPHS_SHA256] = json!(sha256_hex(&bytes));
    }
    if let Some(pin) = &pins.second_verdicts {
        let sha = file_sha256(&pin.path)?;
        if sha != pin.sha256 {
            return Err(refused(
                "SecondVerdictsMismatch",
                format!("{}: sha256 {sha}, the config pins {}", pin.path.display(), pin.sha256),
            ));
        }
        identity["second_verdicts_sha256"] = json!(pin.sha256);
    }
    if let Some(seed) = &pins.seed {
        let partition = seed_partition_path(run_dir);
        let mismatch = |why: String| refused("SeedPartitionMismatch", format!("{}: {why}", partition.display()));
        let bytes = match std::fs::read(&partition) {
            Ok(bytes) => bytes,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                return Err(mismatch(
                    "no sealed seed partition (the plan seals it before the run's first freeze)".to_owned(),
                ));
            }
            Err(e) => return Err(eyre!("{}: {e}", partition.display())),
        };
        // The partition's scope extension, read from the SAME bytes as its digest below, binds the destination plan
        // it was derived on: that plan must be the one this identity hashes, so a plan replaced between the seal and
        // the first freeze is refused here, before any freeze is accepted or written
        let part: SeedPartition =
            serde_json::from_slice(&bytes).map_err(|e| mismatch(format!("not a seed partition: {e}")))?;
        if let Some(ext) = &part.scope_extension
            && identity["plan_sha256"].as_str() != Some(ext.plan_sha256.as_str())
        {
            return Err(mismatch(format!(
                "its scope extension was derived on the plan of sha256 {}, the run's plan has sha256 {} (a plan \
                 changed after the seal needs a new run directory)",
                ext.plan_sha256, identity["plan_sha256"]
            )));
        }
        let partition_sha256 = sha256_hex(&bytes);
        identity["seed_source"] = json!({
            "run_dir": seed.source_run.display().to_string(),
            "results_digest": seed_results_digest(&seed.source_run)?,
            "barrier_record_sha256": source_unfinished(&seed.source_run)?
                .map_or_else(|| SOURCE_STOPPED_BEFORE_BARRIER.to_owned(), |(sha256, _)| sha256),
            "partition_sha256": partition_sha256,
        });
    }
    Ok(identity)
}

/// A pre-use refusal of `feynkit_renorm` (its names pass through unchanged, like the admission's: they are not this
/// module's [`REFUSALS`]).
fn pre_use_refused(r: feynkit_renorm::model_admission::Refusal) -> eyre::Report {
    eyre!("REFUSED [{}] {}", r.name, r.detail)
}

/// The bytes of a run input read ONCE, refused unless they are the bytes the run's identity hashes (`sha`, the
/// identity's digest of that input, computed just before).
fn read_bound(path: &Path, sha: &Value, what: &str) -> Result<Vec<u8>> {
    let bytes = std::fs::read(path).wrap_err_with(|| format!("reading the {what} {}", path.display()))?;
    let have = sha256_hex(&bytes);
    if sha.as_str() == Some(have.as_str()) {
        return Ok(bytes);
    }
    Err(pre_use_refused(feynkit_renorm::model_admission::Refusal {
        name: feynkit_renorm::pre_use_route::INPUT_CHANGED,
        detail: format!("the {what} {} has sha256 {have}, the run's identity hashed {sha}", path.display()),
    }))
}

/// THE pre-use binding of a multiplet run, on the identity `identity` just computed from the run's inputs
/// ([`check_frozen_sealed`] at the first freeze and at every plan, start, resume, worker open and barrier; the gate's
/// recomputation, `groups_gate`). The route is decided from the RUN, independently of the plan it checks:
/// - the order is the run's config order (`pins.run_order`); at a sealed order nothing is read and the identity is
///   returned as it is (every sealed, historical, target-two and tagged run byte-identical); a configured record
///   there is refused;
/// - the symbolic decision is `feynkit_renorm::pre_use_route::admit`'s: the plan's port model (a missing one
///   refused) by its builtin specification, which must agree with the RUN MODEL'S OWN BYTES (a flavour space of
///   symbolic dimension), so a relabelled or missing port cannot downgrade a symbolic run;
/// - on the route the plan's `model_admission_sha256` (an older `/3` plan has none: refused), the configured record
///   pin (`[backend] model_admission`, the same digest) and the record itself are checked by the check against the
///   very bytes the identity hashes: the run model (`model_sha256`), the plan's port model, the config order and the
///   run's rank table (`rank_table_sha256`). The admitted digest is frozen as `model_admission_sha256`; the existing
///   `plan_sha256` binds the plan bytes that carry it, so the gate's recomputation sees both;
/// - a SEEDED run on the route is refused (no seeded use without verified source provenance; a scoped refusal);
/// - a run under a vertex cut (`[backend] max_vertex_loop_order = 0` and the plan's header alike, [`cut_is_the_runs`])
///   needs no record: none of its graphs has a counterterm vertex. A record stated for it is refused, and so is a
///   seed; the identity is returned as it is (its `plan_sha256` binds the header with the cut);
/// - THE TRUSTED COMPOSITION (`[backend] model_admission. composition_producer_sha256`, held outside the record) is
///   required on the route and the record must name it; it is frozen as [`MODEL_ADMISSION_COMPOSITION`]. THIS function
///   is the SEALED reader: it reads no file of the maker (the composition's report and store may have moved), so it
///   serves only a run whose seal is verified by its caller (an existing `frozen.json` compared with the identity it
///   returns, [`check_frozen_sealed`], [`admit_before_dots`]; the gate's sealed copy, `groups_gate`). Before the run's
///   seal [`with_model_admission_before_seal`] reads and checks the composition's files; nothing freezes an identity
///   this function made for a run not yet frozen.
///
/// Without a pin, a numeric run at any order returns the identity as it is.
///
/// # Errors
///
/// The pre-use refusals of `feynkit_renorm::pre_use_route` and `model_admission` (`REFUSED [<name>] ..`).
pub fn with_model_admission(identity: Value, inputs: &BTreeMap<String, PathBuf>, pins: &RunPins) -> Result<Value> {
    admitted_identity(identity, inputs, pins, true)
}

/// [`with_model_admission`] BEFORE the run's seal: the same decisions, and the record's composition read and checked
/// against the trusted digest (`model_admission::check_pre_use_anchored` under `CompositionAnchor::BeforeSeal`: the
/// report by that digest at the record's path, its store, the direct composition of the order, the lower's origin the
/// record's). Called by the run's first freeze ([`check_frozen_sealed`] without a `frozen.json`) and by `groups-dots`
/// before any freeze ([`admit_before_dots`]).
///
/// # Errors
///
/// As [`with_model_admission`]; the anchored check's.
pub(crate) fn with_model_admission_before_seal(identity: Value, inputs: &BTreeMap<String, PathBuf>, pins: &RunPins) -> Result<Value> {
    admitted_identity(identity, inputs, pins, false)
}

/// The body of [`with_model_admission`] (`sealed`) and [`with_model_admission_before_seal`].
fn admitted_identity(mut identity: Value, inputs: &BTreeMap<String, PathBuf>, pins: &RunPins, sealed: bool) -> Result<Value> {
    use feynkit_renorm::group_plan::plan3::{MODEL_ADMISSION_FIELD, is_sha256_hex};
    use feynkit_renorm::model_admission::Refusal;
    use feynkit_renorm::pre_use_route::{self as route, Stated};
    let refusal = |name: &'static str, detail: String| pre_use_refused(Refusal { name, detail });
    if let Some(order) = pins.run_order
        && !route::on_route(order)
    {
        // a sealed order: nothing read, the identity as before
        if pins.model_admission.is_some() {
            return Err(refusal(
                route::STATED_NOT_REQUIRED,
                format!("[backend] model_admission at order {order}: the route reads a record above the sealed orders only"),
            ));
        }
        return Ok(identity);
    }
    let model_bytes = read_bound(input(inputs, "rules")?, &identity["model_sha256"], "run model")?;
    let Some(order) = pins.run_order else {
        // pins built without a config: a symbolic run model needs its config's order
        if route::run_model_symbolic(&model_bytes).map_err(pre_use_refused)? {
            return Err(refusal(
                route::ORDER_NOT_STATED,
                "the run model is symbolic and the run's order is not stated by its config".to_owned(),
            ));
        }
        if pins.model_admission.is_some() {
            return Err(refusal(route::STATED_NOT_REQUIRED, "[backend] model_admission without a run order".to_owned()));
        }
        return Ok(identity);
    };
    let plan_bytes = read_bound(input(inputs, "plan")?, &identity["plan_sha256"], "plan")?;
    let plan: Value = serde_json::from_slice(&plan_bytes).wrap_err("the plan is not JSON")?;
    let port = plan["port_model"]
        .as_str()
        .ok_or_else(|| refusal(route::PORT_NOT_STATED, format!("the plan's port_model is {}", plan["port_model"])))?;
    let plan_pin = match plan.get(MODEL_ADMISSION_FIELD) {
        None => None,
        Some(Value::String(h)) if is_sha256_hex(h) => Some(h.as_str()),
        Some(other) => {
            return Err(refusal(
                route::PIN_NOT_STATED,
                format!("the plan's {MODEL_ADMISSION_FIELD} is {other}, not a lower-case sha256"),
            ));
        }
    };
    if let (Some(pin), Some(cfg)) = (plan_pin, &pins.model_admission)
        && cfg.sha256 != pin
    {
        return Err(refusal(
            route::PIN_NOT_THE_PLAN,
            format!("[backend] model_admission pins {}, the plan states {pin}", cfg.sha256),
        ));
    }
    let vertex_cut = cut_is_the_runs(&plan, pins)?;
    if vertex_cut.is_cut() && pins.seed.is_some() {
        return Err(refusal(route::SEEDED, "a seeded run under a vertex cut: not supported".to_owned()));
    }
    let rank_table = read_bound(input(inputs, "rank_table")?, &identity["rank_table_sha256"], "rank table")?;
    let stated = Stated {
        pin: plan_pin,
        record: pins.model_admission.as_ref().map(|p| p.path.as_path()),
        composition_producer: pins.model_admission.as_ref().and_then(|p| p.composition_producer_sha256.as_deref()),
        sealed,
        vertex_cut,
    };
    let Some(admitted) = route::admit(order, port, &model_bytes, Some(&rank_table), stated).map_err(pre_use_refused)?
    else {
        return Ok(identity);
    };
    if pins.seed.is_some() {
        return Err(refusal(
            route::SEEDED,
            "a seeded run on the pre-use route: its seed source's provenance is not verified against the record".to_owned(),
        ));
    }
    identity[MODEL_ADMISSION_FIELD] = json!(admitted.pin);
    // The trusted composition the record was bound to (the check refused a record naming another), frozen so that
    // every later comparison (and the gate's) requires the same one
    identity[MODEL_ADMISSION_COMPOSITION] = json!(stated.composition_producer);
    Ok(identity)
}

/// The plan `/3`'s order must be the run's config order (`pins.run_order`), read from the very plan bytes the identity
/// `identity` hashes (`plan_sha256`). [`check_frozen_sealed`] checks it BEFORE the pre-use route's sealed-order
/// exemption (which reads the config's order) and before any freeze is written, so a copied order-two config with an
/// order-three plan freezes nothing and a corrected config can freeze afterwards (the plan reader refuses the same
/// mismatch, `read_plan3`, but only after the freeze). Pins built without a config (`run_order` `None`, test fixtures)
/// check nothing here. The identity is not changed: every accepted identity stays as it was. The plan's vertex cut
/// must be the config's in the same way ([`cut_is_the_runs`]), at every order.
///
/// # Errors
///
/// `PlanMismatch` (the name `read_plan3` gives the same mismatch); `PreUseInputChanged` (the plan changed since it was
/// hashed); a plan that is not JSON.
fn plan_order_is_the_runs(identity: &Value, inputs: &BTreeMap<String, PathBuf>, pins: &RunPins) -> Result<()> {
    let Some(order) = pins.run_order else {
        return Ok(());
    };
    let bytes = read_bound(input(inputs, "plan")?, &identity["plan_sha256"], "plan")?;
    let plan: Value = serde_json::from_slice(&bytes).wrap_err("the plan is not JSON")?;
    if plan["order"].as_u64() == Some(u64::from(order)) {
        return cut_is_the_runs(&plan, pins).map(|_| ());
    }
    Err(refused(
        "PlanMismatch",
        format!("the plan's order {} (the run's {order}), refused before the run's first freeze", plan["order"]),
    ))
}

/// The vertex cut of the plan document `plan` must be the one the run's config states (`[backend]
/// max_vertex_loop_order`, `pins.vertex_cut`); returns it.
///
/// # Errors
///
/// `PlanMismatch`: another cut, or a stated value that is no cut.
fn cut_is_the_runs(plan: &Value, pins: &RunPins) -> Result<VertexCut> {
    let cut = VertexCut::read_stamp(plan).map_err(|e| refused("PlanMismatch", format!("the plan: {e}")))?;
    if cut == pins.vertex_cut {
        return Ok(cut);
    }
    Err(refused(
        "PlanMismatch",
        format!(
            "the plan states {}, the run's [backend] {}",
            cut.describe(),
            pins.vertex_cut.describe()
        ),
    ))
}

/// A record of a direct run under a vertex cut in another external space than [`space_of_class`] gives its class.
pub const EXTERNAL_SPACE_NOT_THE_CLASS: &str = "ExternalSpaceNotTheClass";

/// The external space of a class of ghost number `ghost` (the sealed plan's) in a direct run under a vertex cut: the
/// rule of the packed campaign ([`ExternalSpace::of_ghost_number`]) for either half, so that the two halves of one
/// class can be added. `None`: a run without a cut or a tagged one, whose space is the settings' for every class.
///
/// # Errors
///
/// A ghost number without a rule.
pub fn space_of_class(cut: VertexCut, direct: bool, ghost: u64) -> Result<Option<ExternalSpace>> {
    if cut.is_cut() && direct { ExternalSpace::of_ghost_number(ghost).map(Some) } else { Ok(None) }
}

/// The engine's options of a unit: the run's `options`, and `--external-space` where the class's space is not the
/// engine's own default (as the packed campaign's command file writes it).
pub fn options_of_unit(options: &[String], space: Option<ExternalSpace>) -> Vec<String> {
    let mut out = options.to_vec();
    if space == Some(ExternalSpace::FourDimensional) {
        out.extend(["--external-space".to_owned(), ExternalSpace::FourDimensional.option().to_owned()]);
    }
    out
}

/// `groups-dots` writes the DOT cache the workers reuse (`groups::ensure_dots`), so on the multiplet route it runs THE
/// shared admission of the run first, before any generation, reuse or cache write (`groups_status::dots_main`). It
/// writes nothing itself: the first freeze stays the plan's and `groups-frozen`'s.
/// - On the bytes hashed now (the run model, the plan, the rank table): the plan's order against the config's
///   ([`plan_order_is_the_runs`]), then the pre-use route decided and its record checked with the configured pin
///   against the run model, the plan's port and pin and the rank table ([`with_model_admission`]). A missing pin or
///   record, a record that is not its pin, a configured pin that is not the plan's are refused by their names.
/// - A FROZEN run is then compared as every later call compares it ([`check_frozen_sealed`]'s comparison: every
///   identifier recomputed with the admitted digest and the engine switches, refused by name), and its consistency
///   checked: a record, rank table or plan replaced after the freeze is refused (`FrozenIdentifier`).
/// - before the freeze the record's composition is read and checked against the trusted digest
///   ([`with_model_admission_before_seal`]); a frozen run is admitted by the sealed reader ([`with_model_admission`]),
///   reading no file of the maker: on the hashed inputs first (a replaced record refused before the frozen identifiers
///   are recomputed, as before) and on the full identity it then compares with the freeze.
///
/// # Errors
///
/// [`with_model_admission`]'s; `PlanMismatch`; `FrozenIdentifier`; [`check_consistency`]'s.
pub fn admit_before_dots(
    run_dir: &Path,
    inputs: &BTreeMap<String, PathBuf>,
    row_form: &str,
    pins: &RunPins,
) -> Result<()> {
    let mut hashed = json!({});
    for (key, name) in [("model_sha256", "rules"), ("plan_sha256", "plan"), ("rank_table_sha256", "rank_table")] {
        hashed[key] = json!(file_sha256(input(inputs, name)?)?);
    }
    plan_order_is_the_runs(&hashed, inputs, pins)?;
    let path = crate::groups::frozen_path(run_dir);
    if !path.exists() {
        // before the run's seal: the record's composition read and checked against the trusted digest
        with_model_admission_before_seal(hashed, inputs, pins)?;
        return Ok(());
    }
    // a frozen run: the sealed reader, no file of the maker; first on the hashed inputs, so that a replaced record is
    // refused before the frozen identifiers are recomputed, then on the full identity compared with the freeze
    with_model_admission(hashed, inputs, pins)?;
    let switches = engine_switches_now()?;
    let now = with_pins(multiplet_identity(inputs, row_form)?, pins, run_dir)?;
    let now = with_model_admission(now, inputs, pins)?;
    let was: Value =
        serde_json::from_str(&std::fs::read_to_string(&path)?).wrap_err_with(|| format!("{}", path.display()))?;
    let now = identity_with_switches(Some(&was), now, &switches, pins)?;
    refuse_changed_identity(&was, &now)?;
    check_consistency(inputs, row_form)
}

/// A SEEDED multiplet run whose run model is symbolic at an order on the pre-use route is refused BEFORE its seed
/// partition is sealed (nothing written), whatever its plan or pins state (`groups::seal_seed_partition_of`).
///
/// # Errors
///
/// `PreUseSeededRunUnsupported`; `PreUseRunModelUnreadable`.
pub fn refuse_seed_on_pre_use_route(inputs: &BTreeMap<String, PathBuf>, pins: &RunPins) -> Result<()> {
    use feynkit_renorm::pre_use_route as route;
    if pins.seed.is_none() || pins.run_order.is_some_and(|o| !route::on_route(o)) {
        return Ok(());
    }
    let model = input(inputs, "rules")?;
    let bytes = std::fs::read(model).wrap_err_with(|| format!("reading the run model {}", model.display()))?;
    if route::run_model_symbolic(&bytes).map_err(pre_use_refused)? {
        return Err(pre_use_refused(feynkit_renorm::model_admission::Refusal {
            name: route::SEEDED,
            detail: "a seeded run of a symbolic run model at an order on the pre-use route (refused before its seal)"
                .to_owned(),
        }));
    }
    Ok(())
}

/// The arguments of a `contract` call for the pinned side file of the second decider (seam 3): `--second-verdicts
/// PATH --second-verdicts-sha256 HEX --engine-model-sha256 HEX`, or none (the call as before). `model_sha256` is
/// the run's frozen `model_sha256`, the sha256 of the model file its engine loads (and the one passed as
/// `--model`); the tool refuses another model file (`engine_context_refused`). The ONE builder of the arguments of a
/// contract call.
fn second_verdicts_args(pin: Option<&SecondVerdictsPin>, model_sha256: &str) -> Vec<String> {
    match pin {
        None => Vec::new(),
        Some(pin) => vec![
            "--second-verdicts".to_owned(),
            pin.path.display().to_string(),
            "--second-verdicts-sha256".to_owned(),
            pin.sha256.clone(),
            "--engine-model-sha256".to_owned(),
            model_sha256.to_owned(),
        ],
    }
}

/// The unit records of the source run's VERIFIED results of the phase [`crate::groups::PHASE`] (selected by the
/// source's OWN manifest, build, input hashes, proofs and unit membership), only the class `group`'s when given, in the
/// order of their files' paths:
/// - THE SOURCE'S READ-ONLY PHASE VALIDATION ([`crate::groups_status::driver_scan`]: `phase::scan` under the source's
///   own configuration and projection, its `RUN/build.json` (else its configured worker's build), the sha256 of its
///   inputs now; nothing deleted or marked): a result file is selected only if the scan verifies it (its input hash and
///   its proof those of the source's units; a stale or foreign file is not a result of the source). No passing barrier
///   and not this run's worker build are required; a failed-check unit is a verified result like any other, a deferred
///   or quarantined unit has none;
/// - WHEN THE SOURCE HAS A BARRIER RECORD (`merged/<phase>/barrier.json`): the scan's state hash and input sha256 are
///   the record's (as the gate checks a run's own, `groups_gate::check_barrier`); without a record: the scan alone;
/// - each selected file read again with its trailer check, its sha256 the one the scan verified, and each unit record
///   in it naming its own unit (`<group>#<chunk>` = the unit id).
///
/// # Errors
///
/// `SeedRefused`, naming the reason: the source's configuration, projection or scan fails, it has no manifest of the
/// phase, its verified state or inputs are not its barrier record's, a verified file changed or does not read, a record
/// of another unit.
fn seed_records(source_run: &Path, group: Option<&str>) -> Result<Vec<Value>> {
    let no = |why: String| refused("SeedRefused", format!("seed source {}: {why}", source_run.display()));
    let cfg = gammaloop_renorm::config::RunConfig::load(source_run).map_err(|e| no(format!("{e:#}")))?;
    let science = crate::groups_status::run_projection(&cfg).map_err(|e| no(format!("{e:#}")))?;
    let scan = crate::groups_status::driver_scan(source_run, &cfg, &science)
        .map_err(|e| no(format!("its phase scan: {e:#}")))?
        .ok_or_else(|| no(format!("no manifest of the phase {}", crate::groups::PHASE)))?;
    let barrier = gammaloop_renorm::config::Layout::new(source_run).merged_dir(crate::groups::PHASE).join("barrier.json");
    if let Some(rec) = gammaloop_renorm::driver::read_barrier_record(&barrier).map_err(no)? {
        if rec.state_hash != scan.state_hash {
            return Err(no(format!(
                "its verified results are not those of its barrier record {} (state hash)",
                barrier.display()
            )));
        }
        if rec.input_shas != scan.shas {
            return Err(no(format!("its inputs changed since its barrier record {}", barrier.display())));
        }
    }
    let files: BTreeSet<(PathBuf, String)> = scan.scan.verified.values().cloned().collect();
    let mut out = Vec::new();
    for (path, sha256) in files {
        let file = gammaloop_renorm::chunkfile::read_result(&path, None)
            .map_err(|e| no(format!("the verified result file {}: {e:?}", path.display())))?;
        if file.file_sha256 != sha256 {
            return Err(no(format!("the verified result file {} changed since the scan", path.display())));
        }
        for unit in file.units {
            let UnitOutcome::Values { record, .. } = unit.outcome;
            let named = match (record["group"].as_str(), record["chunk"].as_u64()) {
                (Some(g), Some(k)) => format!("{g}#{k}"),
                _ => String::new(),
            };
            if named != unit.unit {
                return Err(no(format!("{}: the unit {} holds the record of {named:?}", path.display(), unit.unit)));
            }
            if group.is_none_or(|g| record["group"] == g) {
                out.push(record);
            }
        }
    }
    Ok(out)
}

/// THE digest of a seed source's kept records (frozen as `seed_source.results_digest`): over the unit records of the
/// source run's VERIFIED results ([`seed_records`]: the result files the source's own read-only phase validation
/// verifies, each read again with its trailer check), one line per record that states a `records_sha256`,
/// `<group>\t<chunk>\t<graph_ids_sha256>\t <records_sha256>\t<work_dir>\n` (each field as the record states it, a
/// number in decimal, an absent field empty), the lines sorted and each once; the digest is the sha256 (lower-case
/// hex) of their concatenation. A source run that changes (a unit finished or computed again) changes it, so a run
/// frozen to it refuses at its next check (`FrozenIdentifier seed_source`): a seed source is a FINISHED run.
///
/// ONE digest function ([`results_digest_of`]) for this frozen value and the seal's binding ([`SeedSealBinding`]),
/// both over EVERY verified record of the source (whether the seal seeds its unit or not), so the first freeze,
/// [`check_frozen_sealed`], compares the digest of the records the partition was derived from with this one, and a
/// source with extra unselected units needs no special case. THE DOCUMENTED LIMIT: the digest has five fields per
/// record, so without one, after a consistent freeze, a change to ONLY `engine_rc`, `engine_signal` or
/// `records_journal_sha256` ([`SEALED_JOURNAL_FIELD`]) in a result that is still verified leaves it unchanged; the
/// sealed partition still protects the replayed bytes (the seeded unit's records, journal and usage against its
/// entry).
///
/// # Errors
///
/// A result file of the source that is corrupt or cannot be read (`SeedRefused`).
pub fn seed_results_digest(source_run: &Path) -> Result<String> {
    Ok(results_digest_of(&seed_records(source_run, None)?))
}

/// [`seed_results_digest`]'s digest of the unit records `records` (all of [`seed_records`]'s, no group), pure: the
/// frozen value's and the seal's binding's.
fn results_digest_of(records: &[Value]) -> String {
    let field = |r: &Value, k: &str| match &r[k] {
        Value::String(s) => s.clone(),
        Value::Number(n) => n.to_string(),
        _ => String::new(),
    };
    let lines: BTreeSet<String> = records
        .iter()
        .filter(|r| r["records_sha256"].is_string())
        .map(|r| {
            ["group", "chunk", "graph_ids_sha256", "records_sha256", "work_dir"]
                .iter()
                .map(|&k| field(r, k))
                .collect::<Vec<_>>()
                .join("\t")
                + "\n"
        })
        .collect();
    sha256_hex(lines.into_iter().collect::<String>().as_bytes())
}

/// `usage.json`'s `engine_step` of a unit whose engine did NOT run, its records and journal replayed from an admitted
/// seed ([`replayed_usage`]); an engine-run usage has no `engine_step` (as before).
pub const ENGINE_STEP_REPLAYED: &str = "replayed";

/// The statement of a replayed usage's engine fields (`engine`; each of [`ENGINE_USAGE_FIELDS`] is `null`): never a
/// value, never copied from the source.
pub const ENGINE_NOT_RUN: &str = "not run";

/// The engine's fields of [`USAGE_FIELDS`] (`null` in a replayed usage); the step-1 and contraction fields stay real.
pub const ENGINE_USAGE_FIELDS: [&str; 5] = ["cpu_seconds", "wall_seconds", "peak_rss_bytes", "engine_rc", "engine_signal"];

/// The keys of a replayed usage's `seed_source`, exactly: the source run, its unit's work directory, the sha256 of the
/// records and of the journal copied, the sha256 of the source unit's `usage.json` (referenced by digest).
pub const REPLAYED_SOURCE_FIELDS: [&str; 5] = ["run_dir", "work_dir", "records_sha256", "journal_sha256", "usage_sha256"];

/// The field of a SEALED unit record that carries the sha256 of the unit's `records.jsonl.journal`, beside
/// `records_sha256`: the journal is a named file of every unit ([`unit_file_names`], [`RECORDS_JOURNAL`]) and
/// [`checks_of`] writes its sha256 into the record of every NEW run. A unit record of an older run has no such field:
/// every reader accepts it, and it is admissible as a seed source only under [`admit_seed`]'s condition (1).
pub const SEALED_JOURNAL_FIELD: &str = "records_journal_sha256";

/// The journal of a unit's `records.jsonl`, in its work directory: `feynkit_renorm::direct_completion::journal_path`
/// of the records file, the journal the engine writes beside it.
pub const RECORDS_JOURNAL: &str = "records.jsonl.journal";

/// An admitted seed: the bytes the unit copies into its fresh work (the records and their journal, each verified
/// against the source's seal) and the replayed usage's `seed_source` ([`REPLAYED_SOURCE_FIELDS`]).
#[derive(Debug, Clone, PartialEq)]
pub struct AdmittedSeed {
    /// The source unit's `records.jsonl`, byte for byte.
    pub records: Vec<u8>,
    /// Its `records.jsonl.journal`, byte for byte (its terminal `finished` line binds the records).
    pub journal: Vec<u8>,
    /// The replayed usage's `seed_source`.
    pub source: Value,
}

/// SEED ADMISSION of one SEEDED unit
/// (a) to (c)): the source unit's direct outputs that `entry`, the unit's entry of the run's SEALED SEED PARTITION
/// ([`partition_place`]), names, admitted only if ALL hold, else `SeedRefused` naming the first that fails:
/// - the source's frozen `engine_sha256`, `model_sha256` and `settings_sha256` equal this run's (`frozen`), and its
///   science engine options ([`crate::groups::engine_options_of_run`]) equal this run's (`options`): the parts of the
///   work digest that produce records;
/// - the source's engine switch binding, its role and its provenance this run's ([`seed_binding_agrees`], against
///   `frozen`, the run's frozen identity, which the worker's open compared with its effective environment before any
///   unit);
/// - THE FILE CHECKS, the seal's own ([`admit_files`]): the entry's `work_dir` a relative path of plain components;
///   `sha256(<source>/<work_dir>/records.jsonl)` equal to the entry's `records_sha256`; THE JOURNAL (a seed of the
///   records alone is refused): the completion check of the records with their journal
///   (`feynkit_renorm::direct_completion::verify_direct_bytes`: its terminal `finished` line binds these records), the
///   journal read before and after it equal; THE GROUP FILE: a journal that binds one is refused; THE SOURCE'S USAGE:
///   `<source>/<work_dir>/usage.json`, its `graph_ids` the graphs `ids_sha`, its `engine_rc` `0` and `engine_signal`
///   `null` (the records of an engine that ran and ended normally), referenced by its sha256, never copied.
///
/// THE SOURCE-WIDE SELECTION is the SEAL's and is not repeated per unit (it hashes all of the source's inputs, which
/// may be large): [`seal_seed_partition`] admits every entry through [`seed_records`] (the source's own read-only phase
/// validation and its barrier reconciliation) and [`admit_kept`] (exactly one kept unit of the graphs, its sealed
/// `engine_rc` `0` and `engine_signal` `null`, its [`SEALED_JOURNAL_FIELD`] when it carries one), and every frozen
/// check ([`with_pins`]: each plan, worker start and barrier) runs that validation again over the whole source. THE
/// CALLER binds the rest to the entry: the admitted `work_dir`, `records_sha256`, `journal_sha256`, `usage_sha256` and
/// graphs must be the entry's (`SeedPartitionMismatch`, compute). THE DOCUMENTED LIMIT: a seeded journal is bound by
/// its terminal finished line to the sealed records; its body is checked only through the fill's raw-vs-journal
/// categories.
///
/// Returns the admitted seed: the records and the journal, which the unit copies into its fresh work in place of the
/// engine, and the replayed usage's `seed_source`.
///
/// # Errors
///
/// `SeedRefused`.
pub fn admit_seed(
    seed: &SeedPin,
    frozen: &Value,
    options: &[String],
    entry: &SeededUnit,
    ids_sha: &str,
) -> Result<AdmittedSeed> {
    // This run's runner is the one its frozen identity names
    let runner = || {
        frozen["runner_sha256"]
            .as_str()
            .map(str::to_owned)
            .ok_or_else(|| eyre!("no runner_sha256 in its frozen identity"))
    };
    seed_source_agrees(seed, frozen, options, runner)?;
    admit_files(seed, &entry.group, ids_sha, &entry.work_dir, &entry.records_sha256, None)
}

/// The first conditions of [`admit_seed`], once per source: the source's frozen `engine_sha256`, `model_sha256` and
/// `settings_sha256` equal this run's (`frozen`), then its engine switch binding, its role and its provenance
/// ([`seed_binding_agrees`]; `runner` gives this run's runner sha256, asked only for a source that was itself
/// seeded), then its science engine options equal this run's (`options`).
fn seed_source_agrees(
    seed: &SeedPin,
    frozen: &Value,
    options: &[String],
    runner: impl FnOnce() -> Result<String>,
) -> Result<()> {
    let source = &seed.source_run;
    let no = |why: String| refused("SeedRefused", format!("seed source {}: {why}", source.display()));
    let frozen_file = crate::groups::frozen_path(source);
    let text = std::fs::read_to_string(&frozen_file).map_err(|e| no(format!("{}: {e}", frozen_file.display())))?;
    let old: Value = serde_json::from_str(&text).map_err(|e| no(format!("{}: not JSON: {e}", frozen_file.display())))?;
    for k in ["engine_sha256", "model_sha256", "settings_sha256"] {
        if !old[k].is_string() || old[k] != frozen[k] {
            return Err(no(format!("its frozen {k} {} is not this run's {}", old[k], frozen[k])));
        }
    }
    seed_binding_agrees(&old, frozen, runner).map_err(no)?;
    let old_options = crate::groups::engine_options_of_run(source).map_err(|e| no(format!("its engine options: {e:#}")))?;
    if old_options != options {
        return Err(no(format!("its engine options {old_options:?} are not this run's {options:?}")));
    }
    Ok(())
}

/// The seed source's frozen identity `source` against this run's `frozen` (at the unit, the run's frozen identity; at
/// the seal, the destination's EFFECTIVE switches and role, [`record_identity`]), after the three digests:
/// - BOTH bindings: each side's [`ENGINE_SWITCHES`] a map admitted by the engine's own resolvers
///   (`gammalooprs::engine_switches::admit_recorded`: exactly the five names, each its canonical value); a missing or
///   malformed binding is refused, never read as the defaults;
/// - BOTH roles canonical: [`ENGINE_SWITCHES_CONTROL`] absent (a production identity) or exactly `true` (a control);
///   any other value is malformed and refused, never read as production;
/// - the two maps equal (each differing switch named with both canonical values), then the two roles equal: a control
///   seeds only a control, a production run only a production run;
/// - PROVENANCE: a source that was itself seeded (its frozen identity carries `seed_source`) only with a
///   `runner_sha256` equal to this run's (`runner`, asked only then): that runner checked its own admissions; any other
///   seeded source is refused (no grandfathering).
///
/// The texts name keys, roles and canonical values only.
///
/// # Errors
///
/// The first condition that fails, as text (the caller's `SeedRefused`).
fn seed_binding_agrees(
    source: &Value,
    frozen: &Value,
    runner: impl FnOnce() -> Result<String>,
) -> std::result::Result<(), String> {
    use gammalooprs::engine_switches::{EffectiveSwitches, NAMES, admit_recorded};
    let binding = |side: &str, identity: &Value| -> std::result::Result<EffectiveSwitches, String> {
        let Some(record) = identity.get(ENGINE_SWITCHES) else {
            return Err(format!(
                "{side} frozen identity records no {ENGINE_SWITCHES} (a missing binding never counts as the defaults)"
            ));
        };
        let record: BTreeMap<String, String> = serde_json::from_value(record.clone())
            .map_err(|_| format!("{side} {ENGINE_SWITCHES} are not a map of names to values"))?;
        admit_recorded(&record).map_err(|e| format!("{side} {ENGINE_SWITCHES} are not admitted by the engine: {e}"))
    };
    let role = |side: &str, identity: &Value| -> std::result::Result<&'static str, String> {
        match identity.get(ENGINE_SWITCHES_CONTROL) {
            None => Ok("production"),
            Some(Value::Bool(true)) => Ok("control"),
            Some(_) => Err(format!(
                "{side} {ENGINE_SWITCHES_CONTROL} is malformed (absent on a production identity, exactly true on a \
                 control)"
            )),
        }
    };
    let (theirs, ours) = (binding("the seed source's", source)?, binding("this run's", frozen)?);
    let (their_role, our_role) = (role("the seed source's", source)?, role("this run's", frozen)?);
    let differ: Vec<String> = NAMES
        .into_iter()
        .filter(|n| theirs.get(*n) != ours.get(*n))
        .map(|n| {
            let value = |m: &EffectiveSwitches| m.get(n).map_or("unset", String::as_str).to_owned();
            format!("{n}: the source {}, this run {}", value(&theirs), value(&ours))
        })
        .collect();
    if !differ.is_empty() {
        return Err(format!("its frozen {ENGINE_SWITCHES} are not this run's: {}", differ.join("; ")));
    }
    if their_role != our_role {
        return Err(format!(
            "the seed source is a {their_role} run and this run a {our_role} run (a control seeds only a control, a \
             production run only a production run)"
        ));
    }
    if source.get("seed_source").is_some() {
        let our_runner = runner().map_err(|e| format!("this run's runner_sha256: {e:#}"))?;
        if source["runner_sha256"].as_str() != Some(our_runner.as_str()) {
            return Err(format!(
                "the seed source was itself seeded (its frozen identity carries seed_source) and its runner_sha256 {} \
                 is not this run's {our_runner}: a seeded source is admitted only from this run's runner (no \
                 grandfathering)",
                source["runner_sha256"]
            ));
        }
    }
    Ok(())
}

/// The other conditions of [`admit_seed`] at THE SEAL ([`seal_seed_partition`]), on the source's sealed unit records
/// `sealed` ([`seed_records`]): the ONE kept unit of the group and the graphs, then its files with its sealed record
/// ([`admit_files`]).
fn admit_kept(seed: &SeedPin, sealed: Vec<Value>, group: &str, ids_sha: &str) -> Result<AdmittedSeed> {
    let source = &seed.source_run;
    let no = |why: String| refused("SeedRefused", format!("seed source {}, group {group}: {why}", source.display()));
    let mut kept: BTreeMap<(String, String), Value> = BTreeMap::new();
    for r in sealed {
        if r["group"] != group || r["graph_ids_sha256"] != ids_sha {
            continue;
        }
        let key = (
            r["records_sha256"].as_str().unwrap_or_default().to_owned(),
            r["work_dir"].as_str().unwrap_or_default().to_owned(),
        );
        if let Some(was) = kept.get(&key).filter(|was| **was != r) {
            return Err(no(format!("two sealed records of the kept unit {key:?} differ ({was} and {r})")));
        }
        kept.insert(key, r);
    }
    let [((records_sha256, work_dir), record)]: [((String, String), Value); 1] =
        kept.into_iter().collect::<Vec<_>>().try_into().map_err(|v: Vec<((String, String), Value)>| {
            no(format!("{} kept units of the graphs {ids_sha} (exactly one is admitted)", v.len()))
        })?;
    admit_files(seed, group, ids_sha, &work_dir, &records_sha256, Some(&record))
}

/// THE FILE CHECKS of a seed (ONE copy, for the seal and for each seeded unit): the source unit at `work_dir`, whose
/// records have the sha256 `records_sha256`, of the group `group` and the graphs `ids_sha`: its `work_dir` a relative
/// path of plain components; its `records.jsonl` of that sha256; its journal through the completion check, read before
/// and after it; no group file; its `usage.json` of these graphs. `sealed`:
/// - `Some(record)`, THE SEAL ([`admit_kept`]): the unit's sealed record. Its `engine_rc` is `0` and its
///   `engine_signal` `null`; when it carries [`SEALED_JOURNAL_FIELD`], the journal's sha256 is that; the usage's
///   `engine_rc` and `engine_signal` are the record's. A unit record WITHOUT the field (an older run) is admitted only
///   under CONDITION (1): its terminal `finished` line binds the sealed `records_sha256` AND its sealed `engine_rc` is
///   0 and `engine_signal` null;
/// - `None`, A SEEDED UNIT ([`admit_seed`]): the usage's own `engine_rc` is `0` and its `engine_signal` `null` (an
///   absent field reads as `null`, as a sealed record's does); the journal and the usage are bound by the caller to the
///   unit's partition entry, whose digests the seal took through these same checks with the sealed record.
///
/// # Errors
///
/// `SeedRefused`, naming the first that fails.
fn admit_files(
    seed: &SeedPin,
    group: &str,
    ids_sha: &str,
    work_dir: &str,
    records_sha256: &str,
    sealed: Option<&Value>,
) -> Result<AdmittedSeed> {
    let source = &seed.source_run;
    let no = |why: String| refused("SeedRefused", format!("seed source {}, group {group}: {why}", source.display()));
    let plain = !work_dir.is_empty()
        && Path::new(work_dir).components().all(|c| matches!(c, std::path::Component::Normal(_)));
    if !plain {
        return Err(no(format!("the kept unit's work_dir {work_dir:?} is not a relative path of plain components")));
    }
    if let Some(record) = sealed
        && (record["engine_rc"] != json!(0) || !record["engine_signal"].is_null())
    {
        return Err(no(format!(
            "the kept unit's sealed engine_rc {} and engine_signal {} (a seed is the records of an engine that ran and \
             ended with 0)",
            record["engine_rc"], record["engine_signal"]
        )));
    }
    let path = source.join(work_dir).join("records.jsonl");
    let bytes = std::fs::read(&path).map_err(|e| no(format!("{}: {e}", path.display())))?;
    let sha = sha256_hex(&bytes);
    if sha != records_sha256 {
        return Err(no(format!("{}: sha256 {sha}, the sealed result's records_sha256 {records_sha256:?}", path.display())));
    }
    // THE JOURNAL: read before and after the completion check, which reads it itself, so the bytes admitted are the
    // bytes checked
    let journal_path = feynkit_renorm::direct_completion::journal_path(&path);
    let journal = std::fs::read(&journal_path).map_err(|e| no(format!("{}: {e}", journal_path.display())))?;
    let completion = feynkit_renorm::direct_completion::verify_direct_bytes(&path, &bytes)
        .map_err(|e| no(format!("the completion check of the source's records with their journal: {e}")))?;
    if std::fs::read(&journal_path).map_err(|e| no(format!("{}: {e}", journal_path.display())))? != journal {
        return Err(no(format!("{}: the journal changed while it was checked", journal_path.display())));
    }
    // the terminal `finished` line binds the SEALED records (their bytes are the sealed records_sha256's, above)
    if completion.records_sha256 != records_sha256 {
        return Err(no(format!(
            "the journal's finished line binds the records {}, the sealed result's records_sha256 {records_sha256:?}",
            completion.records_sha256
        )));
    }
    if let Some((group_file, _)) = &completion.group {
        return Err(no(format!(
            "its journal binds the group file {} (the multiplet route's units write none, and no source run seals a \
             digest of one)",
            group_file.display()
        )));
    }
    let journal_sha256 = sha256_hex(&journal);
    match sealed.and_then(|record| record.get(SEALED_JOURNAL_FIELD)) {
        // an old unit record without the field: admitted on this path only, under the two conditions checked above
        // (the terminal `finished` line binds the sealed records; the sealed exit 0 and no signal); a seeded unit
        // (`sealed` None): the caller binds the journal to the partition entry
        None => {}
        Some(Value::String(stated)) if *stated == journal_sha256 => {}
        Some(stated) => {
            return Err(no(format!(
                "{}: sha256 {journal_sha256}, the sealed result's {SEALED_JOURNAL_FIELD} {stated}",
                journal_path.display()
            )));
        }
    }
    // THE SOURCE'S USAGE: of these graphs and of the sealed engine exit; referenced by its sha256
    let usage_path = source.join(work_dir).join(USAGE);
    let usage = std::fs::read(&usage_path).map_err(|e| no(format!("{}: {e}", usage_path.display())))?;
    let used: Value =
        serde_json::from_slice(&usage).map_err(|e| no(format!("{}: not JSON: {e}", usage_path.display())))?;
    let used_ids: Vec<String> = serde_json::from_value(used["graph_ids"].clone())
        .map_err(|e| no(format!("{}: graph_ids: {e}", usage_path.display())))?;
    if sha256_hex(used_ids.join("\n").as_bytes()) != ids_sha {
        return Err(no(format!("{}: graph_ids are not the graphs {ids_sha}", usage_path.display())));
    }
    match sealed {
        Some(record) => {
            for k in ["engine_rc", "engine_signal"] {
                if used.get(k) != record.get(k) {
                    return Err(no(format!(
                        "{}: {k} {:?}, the sealed record's {:?}",
                        usage_path.display(),
                        used.get(k),
                        record.get(k)
                    )));
                }
            }
        }
        // a seeded unit: its usage, bound to the partition entry by the caller, states an engine that ran and ended
        // with 0
        None => {
            if used["engine_rc"] != json!(0) || !used["engine_signal"].is_null() {
                return Err(no(format!(
                    "{}: engine_rc {} and engine_signal {} (a seed is the records of an engine that ran and ended \
                     with 0)",
                    usage_path.display(),
                    used["engine_rc"],
                    used["engine_signal"]
                )));
            }
        }
    }
    Ok(AdmittedSeed {
        records: bytes,
        journal,
        source: json!({
            "run_dir": source.display().to_string(),
            "work_dir": work_dir,
            "records_sha256": records_sha256,
            "journal_sha256": journal_sha256,
            "usage_sha256": sha256_hex(&usage),
        }),
    })
}

/// The source run's UNFINISHED units: the units its own SEALED barrier record names without a sealed result. The record
/// is `<source>/merged/<phase>/barrier.json` (`gammaloop_renorm::config::Layout::merged_dir` of
/// [`crate::groups::PHASE`]; `gammaloop_renorm::driver::BarrierRecord`, read with its checksum by
/// `read_barrier_record`), its field `incomplete`, which `gammaloop_renorm::phase::class_sums` fills per class with one
/// entry per unit without a good result: `<unit>: quarantined (<reason>)` and `<unit>: no result` (no sealed result:
/// UNFINISHED); `<unit>: failed check(s) <names>` (a sealed result whose checks failed: the records are the engine's,
/// so the unit is sealed, not unfinished); `class <c> has no unit ...` names no unit. An entry that names a unit
/// (`<class>#<chunk>: `) in any other form is refused. Returns the record's `record_sha256` and the units; `None` when
/// the source has NO barrier record (its drive stopped before its barrier; [`seal_seed_partition`] then derives the
/// units, [`source_drive_ended`]).
///
/// # Errors
///
/// `SeedPartitionMismatch`: a damaged barrier record, one of another phase, an entry of no known form.
pub(crate) fn source_unfinished(source: &Path) -> Result<Option<(String, BTreeSet<UnitRef>)>> {
    let path = gammaloop_renorm::config::Layout::new(source).merged_dir(crate::groups::PHASE).join("barrier.json");
    let no = |why: String| refused("SeedPartitionMismatch", format!("seed source {}: {why}", path.display()));
    let rec = match gammaloop_renorm::driver::read_barrier_record(&path) {
        Ok(Some(rec)) => rec,
        Ok(None) => return Ok(None),
        Err(why) => return Err(no(why)),
    };
    if rec.phase != crate::groups::PHASE {
        return Err(no(format!("a barrier record of the phase {}", rec.phase)));
    }
    let mut units = BTreeSet::new();
    for (class, entries) in &rec.incomplete {
        let prefix = format!("{class}#");
        for entry in entries {
            let Some(rest) = entry.strip_prefix(prefix.as_str()) else { continue };
            let named = rest.split_once(": ").and_then(|(k, what)| Some((k.parse::<usize>().ok()?, what)));
            let Some((chunk, what)) = named else {
                return Err(no(format!("class {class}: the entry {entry:?} names no unit of the class")));
            };
            if what.starts_with("quarantined (") || what == "no result" {
                units.insert(UnitRef { group: class.clone(), chunk });
            } else if !what.starts_with("failed check(s) ") {
                return Err(no(format!("class {class}: the entry {entry:?} is of no known form")));
            }
        }
    }
    Ok(Some((rec.record_sha256, units)))
}

/// A seed source WITHOUT a barrier record may seed only if its drive has ended, as far as the source's own files
/// tell:
/// - its node locks (`Layout::node_lock`, `<source>/nodes/node<k>.lock`; a driver holds its node's for the whole
///   drive): at least one exists, and each EXISTING one is taken with `FileLock::try_lock` and released at once. The
///   probe only takes and releases: it lists the lock files first and checks each still exists just before taking it
///   (`try_lock` opens with create), so it creates no file;
/// - its claims of the phase (`Layout::claims_dir`; a drive that stops leaves the claims of the units it was running,
///   heartbeat = mtime): none live by the source's own staleness, `max(stale_factor x predicted_s, stale_min_s)` of
///   its config's `[limits]` (the driver's `try_claim`).
///
/// NOT decided here (a known gap): whether the source's systemd unit is still active (a crashed driver leaves its lock
/// free while a respawn is pending); the operator confirms the unit inactive before the seeded run's first plan.
///
/// # Errors
///
/// `SeedPartitionMismatch`, naming the reason.
fn source_drive_ended(source: &Path) -> Result<()> {
    use gammaloop_renorm::fsutil::{FileLock, age_s, read_json};
    let layout = gammaloop_renorm::config::Layout::new(source);
    let no = |why: String| {
        refused("SeedPartitionMismatch", format!("seed source {} (no barrier record, L5): {why}", source.display()))
    };
    let nodes = layout.node_lock(0).parent().map(Path::to_path_buf).unwrap_or_default();
    let mut locks: Vec<PathBuf> = match std::fs::read_dir(&nodes) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Vec::new(),
        r => r
            .and_then(|entries| entries.map(|e| e.map(|e| e.path())).collect::<std::io::Result<Vec<_>>>())
            .map_err(|e| no(format!("{}: {e}", nodes.display())))?,
    };
    locks.retain(|p| p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.starts_with("node") && n.ends_with(".lock")));
    locks.sort();
    if locks.is_empty() {
        return Err(no(format!("no node lock in {} (a source that never drove)", nodes.display())));
    }
    for lock in &locks {
        if !lock.is_file() {
            return Err(no(format!("the node lock {} vanished while it was probed", lock.display())));
        }
        match FileLock::try_lock(lock) {
            Ok(Some(taken)) => drop(taken),
            Ok(None) => return Err(no(format!("the node lock {} is held: its drive has not ended", lock.display()))),
            Err(e) => return Err(no(format!("{e:#}"))),
        }
    }
    // the claims: none live by the source's own staleness (the driver's rule)
    let limits = gammaloop_renorm::config::RunConfig::load(source).map_err(|e| no(format!("{e:#}")))?.limits;
    let claims = layout.claims_dir(crate::groups::PHASE);
    let entries: Vec<PathBuf> = match std::fs::read_dir(&claims) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Vec::new(),
        r => r
            .and_then(|entries| entries.map(|e| e.map(|e| e.path())).collect::<std::io::Result<Vec<_>>>())
            .map_err(|e| no(format!("{}: {e}", claims.display())))?,
    };
    for path in entries.iter().filter(|p| p.extension().is_some_and(|x| x == "claim")) {
        let claim: gammaloop_renorm::driver::Claim =
            read_json(path).map_err(|e| no(format!("the claim {}: {e:#}", path.display())))?;
        let limit = (limits.stale_factor * claim.predicted_s).max(limits.stale_min_s);
        if age_s(path).is_none_or(|age| age <= limit) {
            return Err(no(format!("the claim {} is live (its heartbeat is younger than {limit} s)", path.display())));
        }
    }
    Ok(())
}

/// The units of the source's quarantine marks (`Layout::marks_dir(<phase>, "quarantine")`, one
/// `gammaloop_renorm::phase::Mark` per file, its `unit` the unit id `<group>#<chunk>`), whatever build or inputs a
/// mark states.
///
/// # Errors
///
/// `SeedPartitionMismatch`: a mark that does not read or names no unit.
fn source_quarantined(source: &Path) -> Result<BTreeSet<UnitRef>> {
    let dir = gammaloop_renorm::config::Layout::new(source).marks_dir(crate::groups::PHASE, "quarantine");
    let no = |why: String| refused("SeedPartitionMismatch", format!("seed source {}: {why}", dir.display()));
    let entries: Vec<PathBuf> = match std::fs::read_dir(&dir) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Vec::new(),
        r => r
            .and_then(|entries| entries.map(|e| e.map(|e| e.path())).collect::<std::io::Result<Vec<_>>>())
            .map_err(|e| no(e.to_string()))?,
    };
    let mut units = BTreeSet::new();
    for path in entries.iter().filter(|p| p.extension().is_some_and(|x| x == "json")) {
        let mark: gammaloop_renorm::phase::Mark =
            gammaloop_renorm::fsutil::read_json(path).map_err(|e| no(format!("{}: {e:#}", path.display())))?;
        let unit = mark.unit.rsplit_once('#').and_then(|(g, k)| Some(UnitRef { group: g.to_owned(), chunk: k.parse().ok()? }));
        units.insert(unit.ok_or_else(|| no(format!("{}: the unit {:?} is no <group>#<chunk>", path.display(), mark.unit)))?);
    }
    Ok(units)
}

/// The identifiers of this run that produce records, as [`multiplet_identity_of_runner`] computes them: the engine's,
/// the model file's and the settings' sha256 (what [`admit_seed`] compares with the source's frozen ones); with the
/// destination's EFFECTIVE engine switches `switches` and its role `pins` recorded as its first freeze records them
/// ([`with_engine_switches`]), so a production destination off its defaults is refused here, before the seal writes
/// anything.
///
/// # Errors
///
/// An input missing or unreadable; [`with_engine_switches`]'s (`EngineSwitchNotProduction`).
fn record_identity(
    inputs: &BTreeMap<String, PathBuf>,
    switches: &gammalooprs::engine_switches::EffectiveSwitches,
    pins: &RunPins,
) -> Result<Value> {
    let identity = json!({
        "engine_sha256": file_sha256(input(inputs, "engine")?)?,
        "model_sha256": file_sha256(input(inputs, "rules")?)?,
        "settings_sha256": file_sha256(input(inputs, "settings")?)?,
    });
    with_engine_switches(identity, switches, pins)
}

/// SEALS THE SEED PARTITION of a seeded run at its first plan, BEFORE its identifiers are frozen (the frozen
/// `seed_source.partition_sha256` binds the file, [`with_pins`]); a later plan reads it back and checks it against the
/// planned units and the pin, and reuses it ONLY when the run's established freeze binds it with the same barrier
/// digest or marker of a source without one ([`frozen_binds_partition`]); without a freeze it derives the partition
/// again from the source (the checks of a source without a barrier record included) and requires the same bytes. Over
/// the run's `planned` units:
/// - `unseeded_units`: EXACTLY the source's unfinished units ([`source_unfinished`], from the source's own barrier
///   record), each planned here and without a sealed result in the source. A source WITHOUT a barrier record (its
///   drive stopped before it): only after [`source_drive_ended`]; the unfinished units are DERIVED, every planned unit
///   without a sealed result and every unit of a quarantine mark ([`source_quarantined`]; one that also has a sealed
///   result is refused), and the barrier digest is [`SOURCE_STOPPED_BEFORE_BARRIER`];
/// - `seeded_units`: every other planned unit, each an ADMITTED sealed source unit of the same group and chunk (one
///   graph list sealed for it, then [`admit_seed`]'s conditions), with the sha256 of its journal and of its usage as
///   admitted;
/// - the pin's expected list `seed.unseeded_units` equal to the computed one (the double entry);
/// - a run whose plan widens the source's stage scope ([`scope_extension`]; `SeedPartitionMismatch` naming the
///   condition that fails): the added units are unseeded too, recorded as `scope_extension`.
///
/// Written create-new as `run_dir/`[`SEED_PARTITION`] (pretty JSON; the units by group and chunk).
///
/// THE RUN'S FIRST FREEZE IS BOUND TO THE SEAL. [`seal_seed_partition_bound`] also returns what the seal derived
/// ([`SeedSealBinding`]: the sha256 of the partition bytes, the results digest of the same source records, the barrier
/// digest or marker of a source without one), and the run's first freeze ([`check_frozen_sealed`], at the plan and
/// `groups-frozen`) is published only when its `seed_source` names all three; this function drops the binding.
///
/// The seal compares the source with the destination's EFFECTIVE engine switches `switches` and its role `pins`
/// (`pins.control_switches`; the production caller passes [`engine_switches_now`] and the run's pins), resolved before
/// anything is written ([`record_identity`]); the tests pass them and set no process environment.
///
/// # Errors
///
/// `SeedPartitionMismatch`, naming the first unit or list that differs: a planned unit neither admitted (with the
/// admission's reason) nor listed, a listed unit also sealed or not planned, the expected list not the computed one, a
/// sealed partition of other units; `SeedRefused`: the source's frozen identifiers, switch binding, role, provenance
/// or engine options not this run's ([`seed_binding_agrees`]); `EngineSwitchNotProduction`: a production destination
/// off its defaults.
pub fn seal_seed_partition(
    run_dir: &Path,
    inputs: &BTreeMap<String, PathBuf>,
    seed: &SeedPin,
    options: &[String],
    planned: &[UnitRef],
    switches: &gammalooprs::engine_switches::EffectiveSwitches,
    pins: &RunPins,
) -> Result<SeedPartition> {
    seal_seed_partition_bound(run_dir, inputs, seed, options, planned, switches, pins).map(|(part, _)| part)
}

/// WHAT THE SEAL DERIVED ([`seal_seed_partition_bound`]), for the run's first freeze
/// ([`check_frozen_sealed`]), each by its name in the frozen `seed_source`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SeedSealBinding {
    /// The sha256 of the partition bytes the seal published, or found equal (derived again after an interrupted first
    /// plan, or written meanwhile by another process).
    pub partition_sha256: String,
    /// The results digest ([`results_digest_of`]) of the same source records the partition was derived from (no second
    /// scan).
    pub results_digest: String,
    /// The source's barrier record digest the seal read, or [`SOURCE_STOPPED_BEFORE_BARRIER`].
    pub barrier_record_sha256: String,
}

impl SeedSealBinding {
    /// The three, by their names in the frozen `seed_source`.
    fn fields(&self) -> [(&'static str, &str); 3] {
        [
            ("partition_sha256", self.partition_sha256.as_str()),
            ("results_digest", self.results_digest.as_str()),
            ("barrier_record_sha256", self.barrier_record_sha256.as_str()),
        ]
    }
}

/// [`seal_seed_partition`] with the seal's binding for the run's first freeze: `Some` when the seal derived the
/// partition (written now, found equal after an interrupted first plan, or written meanwhile by another process);
/// `None` when the run's ESTABLISHED freeze already binds the sealed partition (no first freeze is left to make).
///
/// # Errors
///
/// [`seal_seed_partition`]'s.
pub fn seal_seed_partition_bound(
    run_dir: &Path,
    inputs: &BTreeMap<String, PathBuf>,
    seed: &SeedPin,
    options: &[String],
    planned: &[UnitRef],
    switches: &gammalooprs::engine_switches::EffectiveSwitches,
    pins: &RunPins,
) -> Result<(SeedPartition, Option<SeedSealBinding>)> {
    let path = seed_partition_path(run_dir);
    let mismatch = |why: String| refused("SeedPartitionMismatch", format!("{}: {why}", path.display()));
    let planned: BTreeSet<UnitRef> = planned.iter().cloned().collect();
    // A sealed partition is reused ONLY when the run's established freeze binds it; without a freeze (a first plan
    // interrupted between the seal and the freeze) it is derived again below and its bytes compared
    let mut sealed_before = None;
    if path.exists() {
        let bytes = std::fs::read(&path)?;
        let part: SeedPartition =
            serde_json::from_slice(&bytes).map_err(|e| mismatch(format!("not a seed partition: {e}")))?;
        check_partition(&part, seed, &planned).map_err(mismatch)?;
        if frozen_binds_partition(run_dir, &bytes, &part)? {
            return Ok((part, None));
        }
        sealed_before = Some(bytes);
    }
    let source = &seed.source_run;
    let barrier = source_unfinished(source)?;
    if barrier.is_none() {
        source_drive_ended(source)?;
    }
    let records = seed_records(source, None)?;
    // The binding's results digest, of the SAME records the partition is derived from
    let results_digest = results_digest_of(&records);
    let mut sealed: BTreeMap<UnitRef, Vec<Value>> = BTreeMap::new();
    for r in records {
        let chunk = r["chunk"].as_u64().and_then(|c| usize::try_from(c).ok());
        let (Some(group), Some(chunk)) = (r["group"].as_str().map(str::to_owned), chunk) else { continue };
        if r["records_sha256"].is_string() {
            sealed.entry(UnitRef { group, chunk }).or_default().push(r);
        }
    }
    // the unfinished units: the barrier record's; L5 (no barrier record): the quarantined units and every planned unit
    // without a sealed result
    let (source_barrier_record_sha256, unfinished, named) = match barrier {
        Some((sha256, units)) => (sha256, units, "listed unfinished by the source's barrier record"),
        None => {
            let mut units = source_quarantined(source)?;
            units.extend(planned.iter().filter(|u| !sealed.contains_key(*u)).cloned());
            (SOURCE_STOPPED_BEFORE_BARRIER.to_owned(), units, "quarantined in the source (L5: no barrier record)")
        }
    };
    for u in &unfinished {
        if sealed.contains_key(u) {
            return Err(mismatch(format!("{}#{}: {named} and sealed in its results", u.group, u.chunk)));
        }
        if !planned.contains(u) {
            return Err(mismatch(format!("{}#{}: an unfinished unit of the source not planned in this run", u.group, u.chunk)));
        }
    }
    // The destination's EFFECTIVE switches and role, before anything is written; this run's runner is this
    // process (as its first freeze hashes it, `multiplet_identity`), hashed only for a seeded source
    let runner = || file_sha256(Path::new("/proc/self/exe"));
    seed_source_agrees(seed, &record_identity(inputs, switches, pins)?, options, runner)?;
    // A `no_stage5` run seeded by a `stages_1_2` source; its added units are unseeded (the engine runs them), its
    // other conditions checked first ([`scope_extension`]); any other pair of scopes: none
    let extension =
        scope_extension(run_dir, inputs, source, &source_barrier_record_sha256, &unfinished, &sealed, &planned)?;
    let unfinished: BTreeSet<UnitRef> = match &extension {
        Some(ext) => unfinished.into_iter().chain(ext.units.iter().cloned()).collect(),
        None => unfinished,
    };
    let mut seeded_units = Vec::new();
    for u in planned.iter().filter(|u| !unfinished.contains(*u)) {
        let neither = |why: String| {
            mismatch(format!(
                "{}#{}: neither an admitted sealed source unit ({why}) nor listed unfinished by the source",
                u.group, u.chunk
            ))
        };
        let Some(records) = sealed.remove(u) else {
            return Err(neither("the source sealed no result of it".into()));
        };
        let ids: BTreeSet<String> =
            records.iter().filter_map(|r| r["graph_ids_sha256"].as_str().map(str::to_owned)).collect();
        let [ids_sha]: [String; 1] = ids
            .into_iter()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|v: Vec<String>| neither(format!("{} graph lists sealed for it", v.len())))?;
        let admitted = admit_kept(seed, records, &u.group, &ids_sha).map_err(|e| neither(format!("{e:#}")))?;
        let field = |k: &str| admitted.source[k].as_str().unwrap_or_default().to_owned();
        seeded_units.push(SeededUnit {
            group: u.group.clone(),
            chunk: u.chunk,
            graph_ids_sha256: ids_sha,
            work_dir: field("work_dir"),
            records_sha256: field("records_sha256"),
            journal_sha256: field("journal_sha256"),
            usage_sha256: field("usage_sha256"),
        });
    }
    let part = SeedPartition {
        source_run: source.display().to_string(),
        source_barrier_record_sha256,
        seeded_units,
        unseeded_units: unfinished.into_iter().collect(),
        scope_extension: extension,
    };
    check_partition(&part, seed, &planned).map_err(mismatch)?;
    let text = serde_json::to_string_pretty(&part)? + "\n";
    // every path below publishes, or finds equal, exactly these bytes
    let binding = SeedSealBinding {
        partition_sha256: sha256_hex(text.as_bytes()),
        results_digest,
        barrier_record_sha256: part.source_barrier_record_sha256.clone(),
    };
    if let Some(bytes) = sealed_before {
        if bytes != text.as_bytes() {
            return Err(mismatch(
                "sealed by an earlier plan that no freeze binds, and not the partition derived from the source now"
                    .into(),
            ));
        }
        return Ok((part, Some(binding)));
    }
    if create_exclusive(&path, text.as_bytes())? {
        return Ok((part, Some(binding)));
    }
    // sealed meanwhile by another process: it must be this partition
    if std::fs::read(&path)? != text.as_bytes() {
        return Err(mismatch("sealed meanwhile with another content".into()));
    }
    Ok((part, Some(binding)))
}

/// Whether the run's ESTABLISHED freeze binds the sealed partition `bytes`: `frozen.json` exists, its
/// `seed_source.partition_sha256` is the bytes' sha256 and its `seed_source.barrier_record_sha256` is the partition's
/// barrier digest or marker of a source without one. `false`: no freeze yet (a first plan interrupted between the seal
/// and the freeze, [`seal_seed_partition`] then derives the partition again).
///
/// # Errors
///
/// `SeedPartitionMismatch`: a freeze that binds another partition or names another barrier or marker; a freeze that
/// does not read.
fn frozen_binds_partition(run_dir: &Path, bytes: &[u8], part: &SeedPartition) -> Result<bool> {
    let path = crate::groups::frozen_path(run_dir);
    let text = match std::fs::read_to_string(&path) {
        Ok(text) => text,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(e) => return Err(eyre!("{}: {e}", path.display())),
    };
    let frozen: Value = serde_json::from_str(&text).wrap_err_with(|| format!("{}", path.display()))?;
    let pinned = &frozen["seed_source"];
    let sha256 = sha256_hex(bytes);
    if pinned["partition_sha256"] != sha256.as_str()
        || pinned["barrier_record_sha256"] != part.source_barrier_record_sha256.as_str()
    {
        return Err(refused(
            "SeedPartitionMismatch",
            format!(
                "{}: the run's freeze binds the partition {} of the barrier {}; the sealed partition is {sha256} of \
                 the barrier {}",
                path.display(),
                pinned["partition_sha256"],
                pinned["barrier_record_sha256"],
                part.source_barrier_record_sha256
            ),
        ));
    }
    Ok(true)
}

/// A partition against its seed pin and the run's planned units: of the pin's source; the seeded and the unseeded
/// units each named once and disjoint, together EXACTLY the planned units; the unseeded ones EXACTLY the pin's
/// expected list (each named once).
fn check_partition(part: &SeedPartition, seed: &SeedPin, planned: &BTreeSet<UnitRef>) -> std::result::Result<(), String> {
    if part.source_run != seed.source_run.display().to_string() {
        return Err(format!("a partition of the source {}, the pin's is {}", part.source_run, seed.source_run.display()));
    }
    let seeded: BTreeSet<UnitRef> =
        part.seeded_units.iter().map(|s| UnitRef { group: s.group.clone(), chunk: s.chunk }).collect();
    let unseeded: BTreeSet<UnitRef> = part.unseeded_units.iter().cloned().collect();
    let expected: BTreeSet<UnitRef> = seed.unseeded_units.iter().cloned().collect();
    if seeded.len() != part.seeded_units.len()
        || unseeded.len() != part.unseeded_units.len()
        || expected.len() != seed.unseeded_units.len()
    {
        return Err("a unit named twice in the partition or in [backend] seed.unseeded_units".into());
    }
    let names = |s: &BTreeSet<UnitRef>| s.iter().map(|u| format!("{}#{}", u.group, u.chunk)).collect::<Vec<_>>().join(", ");
    if let Some(u) = seeded.intersection(&unseeded).next() {
        return Err(format!("{}#{} both seeded and unseeded", u.group, u.chunk));
    }
    let all: BTreeSet<UnitRef> = seeded.union(&unseeded).cloned().collect();
    if all != *planned {
        return Err(format!(
            "the partition's units are not the planned ones (planned only: [{}]; partition only: [{}])",
            names(&planned.difference(&all).cloned().collect::<BTreeSet<_>>()),
            names(&all.difference(planned).cloned().collect::<BTreeSet<_>>())
        ));
    }
    if unseeded != expected {
        return Err(format!(
            "[backend] seed.unseeded_units [{}] is not the source's unfinished units [{}]",
            names(&expected),
            names(&unseeded)
        ));
    }
    // A scope extension's units are EXACTLY the unseeded ones (a completed source has no unfinished unit), each named
    // once
    if let Some(ext) = &part.scope_extension {
        let added: BTreeSet<UnitRef> = ext.units.iter().cloned().collect();
        if added.len() != ext.units.len() || added != unseeded {
            return Err(format!(
                "the scope extension's units [{}] are not the partition's unseeded units [{}]",
                names(&added),
                names(&unseeded)
            ));
        }
    }
    Ok(())
}

/// THE SEED-ROUTE SCOPE EXTENSION of the run `run_dir` seeded by `source`, given what [`seal_seed_partition`] read of
/// the source (its barrier digest or marker of a source without one, its unfinished units, its sealed records) and the
/// run's `planned` units. `None` unless this run's plan is stamped `no_stage5` and the source's configured plan
/// `stages_1_2` (every other pair of scopes: the partition as before, byte for byte). With that pair, ALL of:
/// - a SEPARATE run: the two directories, canonical, differ;
/// - a COMPLETED source: a barrier record (not L5) that names no unfinished unit;
/// - both DIRECT: the source's configured settings against its frozen `settings_sha256`
///   ([`crate::direct_scheme::direct_scheme_of_run`]) and this run's against their own bytes (the settings digests
///   are equal, [`seed_source_agrees`] ran first);
/// - the source's frozen `plan_sha256` the sha256 of its configured plan's bytes;
/// - the two plans equal but for the `stage_scope` stamp (`group_plan::plans_equal_but_scope`, THE comparison);
/// - the added units, the planned units whose class's stage the source's scope excludes and this run's admits: none
///   with a sealed result in the source, and every other planned unit (a primary one) with one.
///
/// The double entry is [`check_partition`]'s: the pin's `unseeded_units` must name exactly the added units.
///
/// # Errors
///
/// `SeedPartitionMismatch`, naming the condition that fails; the run's plan unreadable.
pub(crate) fn scope_extension(
    run_dir: &Path,
    inputs: &BTreeMap<String, PathBuf>,
    source: &Path,
    source_barrier_record_sha256: &str,
    unfinished: &BTreeSet<UnitRef>,
    sealed: &BTreeMap<UnitRef, Vec<Value>>,
    planned: &BTreeSet<UnitRef>,
) -> Result<Option<ScopeExtension>> {
    let no = |why: String| {
        refused(
            "SeedPartitionMismatch",
            format!("{}: the scope extension from the seed source {}: {why}", run_dir.display(), source.display()),
        )
    };
    let plan_path = input(inputs, "plan")?;
    let text = std::fs::read_to_string(plan_path).wrap_err_with(|| format!("{}", plan_path.display()))?;
    let plan: Value = serde_json::from_str(&text).wrap_err_with(|| format!("{}", plan_path.display()))?;
    let scope = StageScope::read_stamp(&plan).map_err(|e| no(format!("this run's plan: {e}")))?;
    if scope != StageScope::NoStage5 {
        return Ok(None);
    }
    let source_inputs = gammaloop_renorm::config::RunConfig::load(source)
        .map_err(|e| no(format!("its run config: {e:#}")))?
        .resolved_inputs(source);
    let source_plan_path = source_inputs.get("plan").ok_or_else(|| no("its run config names no plan".into()))?;
    let source_bytes =
        std::fs::read(source_plan_path).map_err(|e| no(format!("its plan {}: {e}", source_plan_path.display())))?;
    let source_plan: Value = serde_json::from_slice(&source_bytes)
        .map_err(|e| no(format!("its plan {}: not JSON: {e}", source_plan_path.display())))?;
    let source_scope = StageScope::read_stamp(&source_plan).map_err(|e| no(format!("its plan: {e}")))?;
    if source_scope != StageScope::Stages12 {
        return Ok(None);
    }
    let canonical = |p: &Path| std::fs::canonicalize(p).map_err(|e| no(format!("{}: {e}", p.display())));
    if canonical(run_dir)? == canonical(source)? {
        return Err(no("the source is this run (a separate run only)".into()));
    }
    if source_barrier_record_sha256 == SOURCE_STOPPED_BEFORE_BARRIER || !unfinished.is_empty() {
        return Err(no(format!(
            "the source is not completed (barrier {source_barrier_record_sha256}; {} unfinished unit(s))",
            unfinished.len()
        )));
    }
    let source_frozen = crate::groups::frozen_path(source);
    if crate::direct_scheme::direct_scheme_of_run(source, &source_frozen).is_none() {
        return Err(no("the source is not a direct run (its settings against its frozen settings_sha256)".into()));
    }
    let settings = input(inputs, "settings")?;
    if crate::direct_scheme::direct_scheme_of_file(settings, &file_sha256(settings)?).is_none() {
        return Err(no(format!("this run is not direct (its settings {})", settings.display())));
    }
    let frozen: Value = std::fs::read(&source_frozen)
        .map_err(|e| e.to_string())
        .and_then(|b| serde_json::from_slice(&b).map_err(|e| e.to_string()))
        .map_err(|e| no(format!("{}: {e}", source_frozen.display())))?;
    let source_plan_sha256 = sha256_hex(&source_bytes);
    if frozen["plan_sha256"] != source_plan_sha256.as_str() {
        return Err(no(format!(
            "its frozen plan_sha256 {} is not the sha256 {source_plan_sha256} of its plan {}",
            frozen["plan_sha256"],
            source_plan_path.display()
        )));
    }
    let plans_without_stamp_sha256 = plans_equal_but_scope(&source_plan, &plan).map_err(no)?;
    let stages: BTreeMap<String, Option<String>> = Plan3::read(&text)
        .map_err(|e| no(format!("this run's plan: {}", e.0)))?
        .classes
        .into_iter()
        .map(|c| (c.id, c.stage))
        .collect();
    let mut units = Vec::new();
    for u in planned {
        let unit = format!("{}#{}", u.group, u.chunk);
        let stage = stages.get(&u.group).ok_or_else(|| no(format!("{unit}: a class not in the plan")))?;
        // the stage as the run's own plan reader takes it (`read_plan3`)
        let stage = stage.as_deref();
        let excluded = !source_scope.admits(stage).map_err(|e| no(format!("{unit}: {e}")))?;
        let added = excluded && scope.admits(stage).map_err(|e| no(format!("{unit}: {e}")))?;
        match (added, sealed.contains_key(u)) {
            (true, true) => return Err(no(format!("{unit}: an added unit sealed in the source"))),
            (false, false) => return Err(no(format!("{unit}: a primary unit without sealed evidence in the source"))),
            (true, false) => units.push(u.clone()),
            (false, true) => {}
        }
    }
    Ok(Some(ScopeExtension {
        source_plan_sha256,
        plan_sha256: sha256_hex(text.as_bytes()),
        plans_without_stamp_sha256,
        source_scope: source_scope.label().to_owned(),
        scope: scope.label().to_owned(),
        units,
    }))
}

/// THE PLACE of a unit in its run's sealed partition: from the partition's bytes `bytes` (read by the caller's one
/// reader, compute's or the checks') and the run's frozen `seed_source`. The bytes' sha256 must be the frozen
/// `partition_sha256` (`SeedPartitionMismatch`); the unit must be in the partition exactly once
/// (`UnitOutsideSeedPartition`).
///
/// # Errors
///
/// The two refusals by name; a partition that does not read (`SeedPartitionMismatch`).
pub fn partition_place(bytes: &[u8], seed_source: &Value, group: &str, chunk: usize) -> Result<PartitionPlace> {
    let sha = sha256_hex(bytes);
    if seed_source["partition_sha256"] != sha.as_str() {
        return Err(refused(
            "SeedPartitionMismatch",
            format!("the seed partition has sha256 {sha}, the run is frozen to {}", seed_source["partition_sha256"]),
        ));
    }
    let part: SeedPartition = serde_json::from_slice(bytes)
        .map_err(|e| refused("SeedPartitionMismatch", format!("the sealed seed partition does not read: {e}")))?;
    let seeded: Vec<&SeededUnit> = part.seeded_units.iter().filter(|s| s.group == group && s.chunk == chunk).collect();
    let unseeded = part.unseeded_units.iter().filter(|u| u.group == group && u.chunk == chunk).count();
    match (seeded.as_slice(), unseeded) {
        ([s], 0) => Ok(PartitionPlace::Seeded((*s).clone())),
        ([], 1) => Ok(PartitionPlace::Unseeded),
        _ => Err(refused(
            "UnitOutsideSeedPartition",
            format!(
                "{group}#{chunk}: {} seeded and {unseeded} unseeded entries in the sealed partition (its place is \
                 exactly one)",
                seeded.len()
            ),
        )),
    }
}

/// THE replayed form of a unit's `usage.json`: the graphs, every engine field ([`ENGINE_USAGE_FIELDS`]) `null` and
/// stated [`ENGINE_NOT_RUN`] (never a 0, never the source's), `engine_step` [`ENGINE_STEP_REPLAYED`], the admitted
/// seed's `seed_source`, and the step-1 and contraction fields as measured. The ONE writer (compute); the gate's
/// reader is [`usage_engine_step`].
pub(crate) fn replayed_usage(
    ids: &[String],
    source: &Value,
    step1_seconds: f64,
    contraction_cpu_seconds: f64,
    contraction_peak_rss_bytes: f64,
) -> Value {
    json!({
        "graph_ids": ids,
        "cpu_seconds": null, "wall_seconds": null, "peak_rss_bytes": null, "engine_rc": null, "engine_signal": null,
        "engine_step": ENGINE_STEP_REPLAYED, "engine": ENGINE_NOT_RUN, "seed_source": source,
        "step1_seconds": step1_seconds,
        "contraction_cpu_seconds": contraction_cpu_seconds,
        "contraction_peak_rss_bytes": contraction_peak_rss_bytes,
    })
}

/// The engine step of a unit: what [`records_verdict`] maps the engine's verdicts with.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum EngineStep {
    /// The engine ran and ended with this exit code and signal (the mapping as before).
    Ran(Option<i32>, Option<i32>),
    /// The engine did not run: the records of an admitted seed, replayed ([`admit_seed`]: their source unit's sealed
    /// `engine_rc` is 0 and its verdict passed); the verdicts are mapped as an engine exit 0.
    Replayed,
}

/// The engine step a unit's `usage.json` states, admitted against the run's frozen `seed_source` and the unit's place
/// in the run's sealed partition (PER UNIT): THE reader of the usage's engine fields for the checks ([`checks_of`]).
/// `place` is the unit's [`partition_place`] in a run frozen with a seed and `None` in a run frozen without one (the
/// two go together).
/// - An engine-run usage (no `engine_step`): in a run without a seed, or for an UNSEEDED unit (the engine ran fresh);
///   for a SEEDED unit refused (`EngineRunInSeededRun`).
/// - A replayed usage: only in a run frozen with a seed (`ReplayedWithoutSeed`) and only for a SEEDED unit
///   (`ReplayedUnseededUnit`), in its one form ([`replayed_usage`]; `ReplayedUsageMalformed`): every engine field
///   `null`, `engine` [`ENGINE_NOT_RUN`], `seed_source` exactly [`REPLAYED_SOURCE_FIELDS`] (non-empty texts), its
///   `run_dir` the frozen one; and its seed the unit's partition entry: the source's `work_dir`, the sha256 of the
///   records, the journal and the usage, and the graphs (`SeedPartitionMismatch`).
///
/// # Errors
///
/// The refusals by name; an engine field that does not read (as before).
pub(crate) fn usage_engine_step(
    used: &Value,
    frozen: &Value,
    place: Option<&PartitionPlace>,
    at: &Path,
) -> Result<EngineStep> {
    let seed = frozen.get("seed_source").filter(|s| !s.is_null());
    if seed.is_some() != place.is_some() {
        return Err(eyre!(
            "{}: the unit's place in a seed partition is given exactly when the run is frozen with a seed_source",
            at.display()
        ));
    }
    let bad = |why: String| refused("ReplayedUsageMalformed", format!("{}: {why}", at.display()));
    match used.get("engine_step") {
        None => {
            if let Some(PartitionPlace::Seeded(entry)) = place {
                return Err(refused(
                    "EngineRunInSeededRun",
                    format!(
                        "{}: an engine-run usage of {}#{}, a SEEDED unit of the run's partition",
                        at.display(),
                        entry.group,
                        entry.chunk
                    ),
                ));
            }
            let field = |k: &str| used.get(k).cloned().ok_or_else(|| eyre!("{}: no field {k}", at.display()));
            Ok(EngineStep::Ran(serde_json::from_value(field("engine_rc")?)?, serde_json::from_value(field("engine_signal")?)?))
        }
        Some(step) if step == ENGINE_STEP_REPLAYED => {
            let (Some(seed), Some(place)) = (seed, place) else {
                return Err(refused(
                    "ReplayedWithoutSeed",
                    format!("{}: a replayed usage in a run frozen without a seed_source", at.display()),
                ));
            };
            let PartitionPlace::Seeded(entry) = place else {
                return Err(refused(
                    "ReplayedUnseededUnit",
                    format!("{}: a replayed usage of an UNSEEDED unit of the run's partition", at.display()),
                ));
            };
            if let Some(k) = ENGINE_USAGE_FIELDS.iter().find(|k| !used.get(**k).is_some_and(Value::is_null)) {
                return Err(bad(format!("the engine field {k} is {:?} (not run: null)", used.get(*k))));
            }
            if used["engine"] != ENGINE_NOT_RUN {
                return Err(bad(format!("engine {} (not {ENGINE_NOT_RUN:?})", used["engine"])));
            }
            let source = used["seed_source"].as_object().ok_or_else(|| bad("no seed_source object".into()))?;
            let keys: BTreeSet<&str> = source.keys().map(String::as_str).collect();
            if keys != REPLAYED_SOURCE_FIELDS.into_iter().collect::<BTreeSet<_>>()
                || source.values().any(|v| v.as_str().is_none_or(str::is_empty))
            {
                return Err(bad(format!("seed_source {} (exactly {REPLAYED_SOURCE_FIELDS:?}, texts)", used["seed_source"])));
            }
            if source["run_dir"] != seed["run_dir"] {
                return Err(bad(format!(
                    "seed_source.run_dir {}, the run is frozen to {}",
                    source["run_dir"], seed["run_dir"]
                )));
            }
            // the seed is the unit's entry of the sealed partition
            let ids: Vec<String> = serde_json::from_value(used["graph_ids"].clone())
                .map_err(|e| bad(format!("graph_ids: {e}")))?;
            let graphs = sha256_hex(ids.join("\n").as_bytes());
            let differ: Vec<String> = [
                ("work_dir", &entry.work_dir),
                ("records_sha256", &entry.records_sha256),
                ("journal_sha256", &entry.journal_sha256),
                ("usage_sha256", &entry.usage_sha256),
            ]
            .into_iter()
            .filter(|(k, want)| source[*k] != want.as_str())
            .map(|(k, want)| format!("seed_source.{k} {}, the partition's {want}", source[k]))
            .chain((graphs != entry.graph_ids_sha256).then(|| {
                format!("the graphs {graphs}, the partition's {}", entry.graph_ids_sha256)
            }))
            .collect();
            if !differ.is_empty() {
                return Err(refused(
                    "SeedPartitionMismatch",
                    format!("{}: {}#{}: {}", at.display(), entry.group, entry.chunk, differ.join("; ")),
                ));
            }
            Ok(EngineStep::Replayed)
        }
        Some(other) => Err(bad(format!("engine_step {other}"))),
    }
}

/// The classes of a complete plan `/3` as the back-end reads them, checked against the run (order, model file,
/// FeynKit fingerprint, index model, chunk rule, vertex cut): `PlanMismatch` otherwise.
pub fn read_plan3(
    path: &Path,
    order: u32,
    model_sha256: &str,
    max_graphs_per_chunk: usize,
    vertex_cut: VertexCut,
) -> Result<Vec<PlannedGroup>> {
    let text = std::fs::read_to_string(path)
        .wrap_err_with(|| format!("reading the plan {}", path.display()))?;
    let plan = Plan3::read_with_cut(&text).map_err(|e| refused("PlanMismatch", e.0))?;
    plan.require_complete().map_err(|e| refused("PlanMismatch", e))?;
    let h = &plan.header;
    let mut bad = Vec::new();
    if h.order != order as usize {
        bad.push(format!("order {} (the run's {order})", h.order));
    }
    if h.model_sha256 != model_sha256 {
        bad.push(format!("model sha256 {} (the run's model file {model_sha256})", h.model_sha256));
    }
    if h.max_graphs_per_chunk != max_graphs_per_chunk {
        bad.push(format!(
            "max_graphs_per_chunk {} (the run's {max_graphs_per_chunk})",
            h.max_graphs_per_chunk
        ));
    }
    if h.vertex_cut != vertex_cut {
        bad.push(format!(
            "{} (the run's config: {})",
            h.vertex_cut.describe(),
            vertex_cut.describe()
        ));
    }
    if !bad.is_empty() {
        return Err(refused("PlanMismatch", bad.join("; ")));
    }
    // The plan's stage scope, through the one filter (a class without a stage under a restricted scope is refused by
    // name, never run or dropped silently)
    let scope = h.stage_scope;
    let mut unlisted = Vec::new();
    let in_scope: Vec<bool> = plan
        .classes
        .iter()
        .map(|c| {
            scope.admits(c.stage.as_deref()).unwrap_or_else(|e| {
                unlisted.push(format!("{}: {e}", c.id));
                false
            })
        })
        .collect();
    if !unlisted.is_empty() {
        return Err(refused("UnlistedStageInScope", unlisted.join("; ")));
    }
    Ok(plan
        .classes
        .iter()
        .zip(in_scope)
        .map(|(c, in_scope)| {
            let status = c.status.map(|s| s.as_str().to_owned());
            let detail = match (&c.refusal, &c.proof) {
                (Some(r), _) => Some(format!("{}: {}", r.name, r.detail)),
                (None, Some(p)) => p["route"].as_str().map(|r| format!("route {r}")),
                _ => None,
            };
            let generated = c.status == Some(feynkit_renorm::group_plan::plan3::ClassStatus::Generated);
            PlannedGroup {
                id: c.id.clone(),
                class_fields: c.class_fields.clone(),
                tuple: c.tuple(),
                n_point: c.class_fields.len(),
                ghost_number: i64::from(c.ghost_number),
                total: if generated { c.total() } else { None },
                no_graphs_reason: if generated {
                    None
                } else {
                    Some(format!("{}{}", status.clone().unwrap_or_default(),
                        detail.as_ref().map(|d| format!(" ({d})")).unwrap_or_default()))
                },
                members: vec![],
                stage: c.stage.clone().unwrap_or_else(|| "unlisted".to_owned()),
                class_status: status,
                basis_dimension: c.basis.as_ref().map(|b| b.dimension),
                basis_id: c.basis.as_ref().map(|b| b.id.clone()),
                in_scope,
            }
        })
        .collect())
}

// ------------------------------------------------------------------------------------------ tools

/// What one tool process used (the kernel's numbers, as for the engine).
#[derive(Debug, Clone, Default)]
pub struct ToolUse {
    pub rc: Option<i32>,
    pub signal: Option<i32>,
    pub cpu_seconds: f64,
    pub wall_seconds: f64,
    pub peak_rss_bytes: f64,
    pub started_s: f64,
    pub started_utc: String,
}

/// The arguments of the contraction tool's sum of the graphs `ids` of `class` over their `contracted` lines. The tool
/// adds only graphs that are named to it: their list, one id a line, is written beside `out`.
#[allow(clippy::too_many_arguments)]
pub fn sum_args(
    model: &Path,
    class: &str,
    order: u32,
    contracted: &[PathBuf],
    networks: &Path,
    frozen: &Value,
    ids: &[String],
    out: &Path,
) -> Result<Vec<String>> {
    let graphs = out.with_extension("graphs");
    write_atomic(&graphs, ids.iter().map(|id| format!("{id}\n")).collect::<String>().as_bytes())?;
    let path = |p: &Path| p.display().to_string();
    let is = |field: &str| frozen[field].as_str().unwrap_or("").to_owned();
    let mut args: Vec<String> = ["class-sum", "--model", &path(model), "--class", class, "--order", &order.to_string()]
        .map(str::to_owned)
        .into();
    args.extend(contracted.iter().flat_map(|c| ["--contracted".to_owned(), path(c)]));
    args.extend(
        [
            "--networks", &path(networks), "--engine-commit", &is("engine_commit"),
            "--tool-commit", &is("contraction_tool_commit"), "--row-form", &is("row_form"),
            "--graphs", &path(&graphs), "--out", &path(out),
        ]
        .map(str::to_owned),
    );
    Ok(args)
}

/// Runs a tool to its end (stdout and stderr appended to `log`), dying with its parent; with `prefix` (a
/// memory scope) in front.
pub fn run_tool(prefix: &[String], bin: &Path, args: &[String], log: &Path) -> Result<ToolUse> {
    let logf = std::fs::OpenOptions::new().create(true).append(true).open(log)?;
    let mut argv: Vec<String> = prefix.to_vec();
    argv.push(bin.display().to_string());
    argv.extend(args.iter().cloned());
    let mut cmd = std::process::Command::new(&argv[0]);
    cmd.args(&argv[1..])
        .env("SYMBOLICA_HIDE_BANNER", "1")
        .env("RAYON_NUM_THREADS", "1")
        .env("MALLOC_MMAP_THRESHOLD_", "33554432")
        .env("MALLOC_TRIM_THRESHOLD_", "68719476736")
        .stdin(std::process::Stdio::null())
        .stdout(logf.try_clone()?)
        .stderr(logf);
    // SAFETY: prctl in the child before exec; async-signal-safe.
    unsafe {
        cmd.pre_exec(|| {
            libc::prctl(libc::PR_SET_PDEATHSIG, libc::SIGKILL);
            Ok(())
        });
    }
    let started_s = gammaloop_renorm::fsutil::now_s();
    let started_utc = utc_stamp();
    let t0 = Instant::now();
    let child = cmd.spawn().wrap_err_with(|| format!("starting {}", argv[0]))?;
    let pid = child.id() as i32;
    let mut st: libc::c_int = 0;
    // SAFETY: zeroed rusage filled by wait4 for our own child (blocking).
    let mut ru: libc::rusage = unsafe { std::mem::zeroed() };
    let r = unsafe { libc::wait4(pid, &mut st, 0, &mut ru) };
    if r != pid {
        return Err(eyre!("wait4 on {}: {}", argv[0], std::io::Error::last_os_error()));
    }
    let tv = |t: libc::timeval| t.tv_sec as f64 + t.tv_usec as f64 / 1e6;
    Ok(ToolUse {
        rc: libc::WIFEXITED(st).then(|| libc::WEXITSTATUS(st)),
        signal: libc::WIFSIGNALED(st).then(|| libc::WTERMSIG(st)),
        cpu_seconds: tv(ru.ru_utime) + tv(ru.ru_stime),
        wall_seconds: t0.elapsed().as_secs_f64(),
        peak_rss_bytes: ru.ru_maxrss as f64 * 1024.0,
        started_s,
        started_utc,
    })
}

fn ledger_line(ledger: &Path, unit: &str, group: &str, chunk: usize, role: &str, u: &ToolUse) -> Result<()> {
    let line = LedgerLine {
        attempt: format!(
            "{}-{unit}-{role}-{}",
            gammaloop_renorm::fsutil::host_name(),
            u.started_s as u64
        ),
        unit: unit.to_owned(),
        group: group.to_owned(),
        chunk,
        role: role.to_owned(),
        started_utc: u.started_utc.clone(),
        started_s: u.started_s,
        ended_utc: utc_stamp(),
        ended_s: gammaloop_renorm::fsutil::now_s(),
        usage: EngineUse {
            rc: u.rc,
            signal: u.signal,
            cpu_seconds: u.cpu_seconds,
            wall_seconds: u.wall_seconds,
            peak_rss_bytes: u.peak_rss_bytes,
            maxrss_with_fork_parent_bytes: u.peak_rss_bytes,
            killed_for: None,
        },
    };
    append_line(ledger, &serde_json::to_string(&line)?)
}

/// The refusal lines of the contraction tool's stderr (`refused [<name>] graph <id>: ...`).
pub fn tool_refusals(log: &str) -> Vec<String> {
    log.lines()
        .filter(|l| l.starts_with("refused ["))
        .map(str::to_owned)
        .collect()
}

// ------------------------------------------------------------------------------------------ the unit's checks

/// How the unit's helpers get a file's text: [`from_disk`] (by its path), or, in compute and in the checks, the
/// bytes the file was read into once ([`unit_checks`]).
pub type ReadText<'a> = &'a dyn Fn(&Path) -> Result<String>;

/// A file's text, read by its path (the error names the path).
pub fn from_disk(path: &Path) -> Result<String> {
    std::fs::read_to_string(path).wrap_err_with(|| format!("reading {}", path.display()))
}

/// Bytes read from `path` as text, failing as [`from_disk`] does.
fn text_of(bytes: Vec<u8>, path: &Path) -> Result<String> {
    String::from_utf8(bytes)
        .map_err(|_| {
            eyre::Report::new(std::io::Error::new(std::io::ErrorKind::InvalidData, "stream did not contain valid UTF-8"))
        })
        .wrap_err_with(|| format!("reading {}", path.display()))
}

/// Reads a JSON-lines file as values.
pub fn read_jsonl(read: ReadText, path: &Path) -> Result<Vec<Value>> {
    Ok(read_jsonl_lines(read, path)?.into_iter().map(|(_, v)| v).collect())
}

/// [`read_jsonl`] with each line's text beside its value (the format check reads the format members from
/// the bytes, [`foreign_format_bytes`]).
pub fn read_jsonl_lines(read: ReadText, path: &Path) -> Result<Vec<(String, Value)>> {
    let text = read(path)?;
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            serde_json::from_str(l)
                .map(|v| (l.to_owned(), v))
                .wrap_err_with(|| format!("{}: a line that is not JSON", path.display()))
        })
        .collect()
}

/// The `class_bases.jsonl` line of a class.
pub fn class_line(read: ReadText, dir: &Path, class: &str) -> Result<ClassBasisLine> {
    for v in read_jsonl(read, &dir.join("class_bases.jsonl"))? {
        let l = ClassBasisLine::read(&v).map_err(|e| eyre!("class_bases.jsonl: {}", e.0))?;
        if l.class == class {
            return Ok(l);
        }
    }
    Err(eyre!("class {class}: no line in {}", dir.join("class_bases.jsonl").display()))
}

/// Compares the chunk's step-(1) outputs with the frozen run-wide ones BY VALUE: the class line (everything but
/// the counts) and, for the chunk's graphs, every line of `networks.jsonl` and `coordinates.jsonl`. `Err` names
/// the first difference (`DotOnlyMismatch`).
pub fn compare_dot_only(read: ReadText, chunk_dir: &Path, frozen_dir: &Path, class: &str, ids: &[String]) -> Result<()> {
    let mine = class_line(read, chunk_dir, class)?;
    let theirs = class_line(read, frozen_dir, class)?;
    let mut a = mine.clone();
    let mut b = theirs.clone();
    a.counts = Default::default();
    b.counts = Default::default();
    if a != b {
        let (ja, jb) = (a.to_json(), b.to_json());
        let keys: Vec<String> = ja
            .as_object()
            .into_iter()
            .flat_map(|o| o.keys().cloned())
            .filter(|k| ja[k.as_str()] != jb[k.as_str()])
            .collect();
        return Err(refused(
            "DotOnlyMismatch",
            format!("class {class}: the chunk's class line differs from the frozen one in {keys:?}"),
        ));
    }
    let want: BTreeSet<&str> = ids.iter().map(String::as_str).collect();
    for f in ["networks.jsonl", "coordinates.jsonl"] {
        let ours = read_jsonl(read, &chunk_dir.join(class).join(f))?;
        let frozen: Vec<Value> = read_jsonl(read, &frozen_dir.join(class).join(f))?
            .into_iter()
            .filter(|v| v["graph"].as_str().is_some_and(|g| want.contains(g)))
            .collect();
        let graphs: BTreeSet<&str> = ours.iter().filter_map(|v| v["graph"].as_str()).collect();
        if let Some(g) = want.iter().find(|g| !graphs.contains(*g)) {
            return Err(refused("DotOnlyMismatch", format!("{f}: graph {g} of the chunk has no line")));
        }
        if ours.len() != frozen.len() {
            return Err(refused(
                "DotOnlyMismatch",
                format!("{f}: {} lines for the chunk's graphs, the frozen outputs have {}", ours.len(), frozen.len()),
            ));
        }
        if let Some((x, _)) = ours.iter().zip(&frozen).find(|(x, y)| x != y) {
            return Err(refused(
                "DotOnlyMismatch",
                format!("{f}: graph {} decoration {} differs from the frozen line", x["graph"], x["labels"]),
            ));
        }
    }
    Ok(())
}

/// THE loader of the run's model (compute and the checks: merge `ng-direct`): the model file `model` checked against
/// the frozen run's `model_sha256` (another file is refused `FrozenIdentifier`, the run's existing refusal of an
/// input that differs from the one it was frozen to), then parsed.
fn load_run_model(model: &Path, frozen: &Value) -> Result<NetModel> {
    let now = file_sha256(model)?;
    if frozen["model_sha256"].as_str() != Some(now.as_str()) {
        return Err(refused(
            "FrozenIdentifier",
            format!(
                "the run's identifiers differ from those it was frozen to: model_sha256: frozen {} now {} (a changed \
                 input needs a new run directory)",
                frozen["model_sha256"],
                Value::String(now)
            ),
        ));
    }
    let text = std::fs::read_to_string(model)?;
    NetModel::from_text(&text).map_err(|e| eyre!("REFUSED [{}] {}", e.name, e.detail))
}

/// The words of one class of the run's LOADED MODEL: `None` for a model without a flavour group; its form
/// ([`value_form`]) is the form every reader of the class's files takes.
pub fn class_words(nets: &NetModel, dot_only: &Path, class: &str) -> Result<Option<FlavourCtx>> {
    let line = class_line(&from_disk, dot_only, class)?;
    FlavourCtx::new(nets, &line.legs, class).map_err(|e| eyre!("REFUSED [{}] class {class}: {}", e.name, e.detail))
}

/// The contracted lines of a chunk, each admitted (state `contracted` of the run's block only: a raw line is
/// refused `RawRecord`, the admission's names pass through) and read strictly in the form of the loaded model
/// (`form`); their graphs must be `ids` exactly (`ContractedNotTheChunk`).
pub fn check_contracted(
    form: ValueForm<'_>,
    path: &Path,
    index_sha: &str,
    engine_commit: &str,
    ids: &[String],
) -> Result<Vec<ContractedLine>> {
    check_contracted_by(&from_disk, form, path, index_sha, engine_commit, ids)
}

/// [`check_contracted`], the text got by `read`.
pub fn check_contracted_by(
    read: ReadText,
    form: ValueForm<'_>,
    path: &Path,
    index_sha: &str,
    engine_commit: &str,
    ids: &[String],
) -> Result<Vec<ContractedLine>> {
    check_contracted_with(read, form, path, index_sha, engine_commit, ids, false).map(|(lines, _)| lines)
}

/// The admission of a contracted line of a DIRECT run: THE admission of a `/2` line and its `/1` reading
/// ([`contracted_line_v1`], the function the class sum and the end gate call); a line without the direct stamp is
/// not of this run. Refused `ContractedNotAdmitted` (the gate's name), naming `at` and the line.
fn admit_direct_line(v: &Value, at: &str) -> Result<(Value, DirectStamp)> {
    match contracted_line_v1(v) {
        Err(e) => Err(refused("ContractedNotAdmitted", format!("{at}: contracted line {}: {e}", v["id"]))),
        Ok((_, None)) => {
            Err(refused("ContractedNotAdmitted", format!("{at}: contracted line {}: not a direct line", v["id"])))
        }
        Ok((plain, Some(stamp))) => Ok((plain, stamp)),
    }
}

/// [`check_contracted_by`] on a run of either method, `direct` the run's sealed declaration (never read from a
/// record). A tagged run exactly as before (then the strict reader: a `/2` line is refused by name). A DIRECT run:
/// every line through `admit_direct_line`, then the strict reader on its `/1` reading, as the class sum reads its
/// inputs (`contract_networks.rs` 630-631); the admitted stamps are returned, in the lines' order, for the join of
/// the chunk's class sum. The base checks (the admission of the index model, the state, the engine build) and the
/// chunk's graphs are the same for both. `form`: the loaded model's value form: a tagged run reads in it unchanged;
/// a direct run as the class sum reads its inputs there.
#[allow(clippy::too_many_arguments)]
pub fn check_contracted_with(
    read: ReadText,
    form: ValueForm<'_>,
    path: &Path,
    index_sha: &str,
    engine_commit: &str,
    ids: &[String],
    direct: bool,
) -> Result<(Vec<ContractedLine>, Vec<DirectStamp>)> {
    let mut out = Vec::new();
    let mut stamps = Vec::new();
    let mut seen = BTreeSet::new();
    for (line, v) in read_jsonl_lines(read, path)? {
        admit_record(Some(index_sha), &v).map_err(|e| eyre!("REFUSED [{}] {}: {e}", e.name(), path.display()))?;
        if read_stamp(&v).ok().flatten().map(|(_, s)| s).as_deref() != Some(STATE_CONTRACTED) {
            return Err(eyre!("REFUSED [RawRecord] {}: a line not in state contracted", path.display()));
        }
        check_engine_build(&v, engine_commit, &path.display().to_string())?;
        let l = if direct {
            let (plain, stamp) = admit_direct_line(&v, &path.display().to_string())?;
            stamps.push(stamp);
            // the strict reader as the class sum reads its inputs (`contract_networks.rs` `class_sum`): the `/1`
            // reading under the plain form; under a flavour group `read_any` in the loaded model's form (a
            // stamped line there: the lifted read)
            match form {
                ValueForm::Plain => ContractedLine::read(&plain, form),
                ValueForm::Flavoured(_) => ContractedLine::read_any(&v, form).map(|(l, _)| l),
            }
            .map_err(|e| eyre!("{}: {}", path.display(), e.0))?
        } else {
            // The format check: a line of another format is refused by its one name before the
            // strict reader
            if let Some(d) = foreign_format_bytes(RecordKind::Contracted, line.as_bytes()) {
                return Err(refused(
                    UNKNOWN_RECORD_FORMAT,
                    format!("{}: contracted line {}: {d}", path.display(), v["id"]),
                ));
            }
            ContractedLine::read(&v, form).map_err(|e| eyre!("{}: {}", path.display(), e.0))?
        };
        let id = l.raw["id"].as_str().unwrap_or("?").to_owned();
        if !seen.insert(id.clone()) {
            return Err(refused("ContractedNotTheChunk", format!("graph {id} contracted twice")));
        }
        out.push(l);
    }
    let want: BTreeSet<String> = ids.iter().cloned().collect();
    if seen != want {
        let missing: Vec<&String> = want.difference(&seen).take(5).collect();
        let extra: Vec<&String> = seen.difference(&want).take(5).collect();
        return Err(refused(
            "ContractedNotTheChunk",
            format!(
                "{}: {} contracted graphs for {} of the chunk; missing {missing:?}, foreign {extra:?}",
                path.display(),
                seen.len(),
                want.len()
            ),
        ));
    }
    Ok((out, stamps))
}

/// The unit's rows: the keys of a class record of contracted records, one row per `(r, k, j, dimension factor,
/// flavour factor)`; `Row.invariant` = `j`, followed by `|<dimension factor JSON>` when the factor is not `{}`;
/// with a flavour factor (a model with a flavour group) always `j|<dimension factor JSON>|<flavour factor text>`.
pub fn rows_of(record: &ClassRecord, loops: u32) -> Vec<Row> {
    let mut rows = Vec::new();
    for k in &record.keys {
        for x in &k.by_invariant {
            let dims = serde_json::to_string(&x.dimension_factor).unwrap_or_default();
            let invariant = match &x.flavour {
                Some(f) => format!("{}|{dims}|{f}", x.j),
                None if x.dimension_factor.is_empty() => x.j.to_string(),
                None => format!("{}|{dims}", x.j),
            };
            rows.push(Row {
                key: (k.r as i32, k.k as i32),
                loops,
                channel: String::new(),
                invariant,
                coupling: String::new(),
                value: x.value.clone(),
            });
        }
    }
    rows
}

/// [`rows_of`] for a class record of a DIRECT run: every key coordinate `(r, k)` must fit the row's `i32`
/// (`RowCoordinateOutOfRange` otherwise; [`rows_of`] narrows with `as`, which a tagged run keeps). The rows are [`rows_of`]'s.
///
/// # Errors
///
/// `RowCoordinateOutOfRange`, naming the class and the key.
pub fn rows_of_checked(record: &ClassRecord, loops: u32) -> Result<Vec<Row>> {
    if let Some(k) = record.keys.iter().find(|k| i32::try_from(k.r).is_err() || i32::try_from(k.k).is_err()) {
        return Err(refused(
            "RowCoordinateOutOfRange",
            format!("class {}: the key ({}, {}) does not fit a row coordinate (i32)", record.header.class, k.r, k.k),
        ));
    }
    Ok(rows_of(record, loops))
}

/// Reads a class record strictly, in the form of the loaded model (`form`) (a record of another format:
/// `UnknownRecordFormat`).
pub fn read_class_record(read: ReadText, path: &Path, form: ValueForm<'_>) -> Result<ClassRecord> {
    let text = read(path)?;
    let v: Value = serde_json::from_str(&text)?;
    if let Some(d) = foreign_format_bytes(RecordKind::Class, text.as_bytes()) {
        return Err(refused(UNKNOWN_RECORD_FORMAT, format!("{}: {d}", path.display())));
    }
    ClassRecord::read(&v, form).map_err(|e| eyre!("{}: {}", path.display(), e.0))
}

/// [`read_class_record`] on a run of either method, `direct` the run's sealed declaration. A DIRECT run's class
/// record: no format check (the direct form is the expected one) and the strict reader of both forms,
/// [`ClassRecord::read_any`] (a `partial` sum refused by name, `PartialClassRecord`), as the gate reads it on `/3`
/// (`groups_gate` `class_record_facts_of`). A tagged run: exactly [`read_class_record`]. `form`: the loaded model's
/// value form, as `read_any` takes it.
pub fn read_class_record_with(read: ReadText, path: &Path, form: ValueForm<'_>, direct: bool) -> Result<ClassRecord> {
    if !direct {
        return read_class_record(read, path, form);
    }
    let text = read(path)?;
    let v: Value = serde_json::from_str(&text)?;
    ClassRecord::read_any(&v, form).map_err(|e| eyre!("{}: {}", path.display(), e.0))
}

/// The chunk's class sum of a DIRECT run: `class-sum --chunk` writes it with the constant `partial`; it is read by
/// the core's chunk-sum reader ([`ClassRecord::read_chunk_sum`]: THE admission of the `/2` class document in its
/// chunk mode with the join of `stamps`, the admitted stamps of the chunk's contracted lines
/// ([`check_contracted_with`]), then `read_any`'s strict reader and key window). A refusal, or stamps that do not
/// join: `DirectClassNotAdmitted` (the gate's name for the same document), the reader's own name in its detail.
/// `form`: the loaded model's value form, as [`ClassRecord::read_chunk_sum`] takes it.
pub fn read_direct_chunk_sum(
    read: ReadText,
    path: &Path,
    stamps: &[DirectStamp],
    form: ValueForm<'_>,
) -> Result<ClassRecord> {
    let text = read(path)?;
    let v: Value = serde_json::from_str(&text)?;
    let not_admitted = |detail: String| {
        refused(crate::direct_readers::DIRECT_CLASS_NOT_ADMITTED, format!("{}: {detail}", path.display()))
    };
    let join = join_direct_stamps(stamps).map_err(|e| not_admitted(format!("the chunk's lines do not join: {e}")))?;
    ClassRecord::read_chunk_sum(&v, &join, form).map_err(|e| not_admitted(e.0))
}

/// The header of a class record against the frozen identifiers (`ClassRecordHeader`).
pub fn check_class_header(r: &ClassRecord, frozen: &Value, class: &str, order: u32) -> Result<()> {
    let h = &r.header;
    let mut bad = Vec::new();
    let mut eq = |name: &str, have: Option<&str>, want: Option<&str>| {
        if have != want {
            bad.push(format!("{name} {have:?} (frozen {want:?})"));
        }
    };
    eq("class", Some(&h.class), Some(class));
    eq("index_model_sha256", Some(&h.index_model_sha256), frozen["index_model_sha256"].as_str());
    eq("model_fingerprint", Some(&h.model_fingerprint), frozen["model_fingerprint"].as_str());
    eq("model_file_sha256", Some(&h.model_file_sha256), frozen["model_sha256"].as_str());
    eq("engine_commit", Some(&h.engine_commit), frozen["engine_commit"].as_str());
    eq("contraction_tool_commit", Some(&h.contraction_tool_commit), frozen["contraction_tool_commit"].as_str());
    eq("row_form", h.row_form.as_deref(), frozen["row_form"].as_str());
    if h.order != order {
        bad.push(format!("order {} (the run's {order})", h.order));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(refused("ClassRecordHeader", format!("class {class}: {}", bad.join("; "))))
    }
}

/// One chunk of a class at the barrier: its unit's record.
pub struct ChunkAtBarrier<'a> {
    pub chunk: usize,
    pub record: &'a Value,
}

/// The barrier's checks of a class's chunks BEFORE their sum: each chunk's `contracted.jsonl` exists
/// (`MissingChunk`), has the sha256 its unit recorded (`ContractedChanged`), every line is admitted (a raw line
/// `RawRecord`), and the union of the graphs is the class's generated graphs (`MissingChunk`). Returns the files.
pub fn barrier_inputs(
    run_dir: &Path,
    class: &str,
    chunks: &[ChunkAtBarrier],
    n_chunks: usize,
    all_ids: &[String],
    index_sha: &str,
    engine_commit: &str,
) -> Result<Vec<PathBuf>> {
    barrier_inputs_with(run_dir, class, chunks, n_chunks, all_ids, index_sha, engine_commit, false)
}

/// [`barrier_inputs`] on a run of either method, `direct` the run's sealed declaration. A tagged run exactly as before
/// (the format check on every line). A DIRECT run: every line through THE admission of a `/2` line
/// (`admit_direct_line`: [`contracted_line_v1`], `ContractedNotAdmitted`) in place of the format check, the gate's one
/// admission per document.
#[allow(clippy::too_many_arguments)]
pub fn barrier_inputs_with(
    run_dir: &Path,
    class: &str,
    chunks: &[ChunkAtBarrier],
    n_chunks: usize,
    all_ids: &[String],
    index_sha: &str,
    engine_commit: &str,
    direct: bool,
) -> Result<Vec<PathBuf>> {
    let have: BTreeSet<usize> = chunks.iter().map(|c| c.chunk).collect();
    if let Some(k) = (0..n_chunks).find(|k| !have.contains(k)) {
        return Err(refused("MissingChunk", format!("class {class}: chunk {k} of {n_chunks} has no result")));
    }
    let mut files = Vec::new();
    let mut seen: BTreeSet<String> = BTreeSet::new();
    for c in chunks {
        let p = run_dir
            .join(c.record["work_dir"].as_str().unwrap_or(""))
            .join("contracted.jsonl");
        if !p.exists() {
            return Err(refused(
                "MissingChunk",
                format!("class {class}: chunk {}: its contracted records {} are gone", c.chunk, p.display()),
            ));
        }
        let sha = file_sha256(&p)?;
        if Some(sha.as_str()) != c.record["contracted_sha256"].as_str() {
            return Err(refused(
                "ContractedChanged",
                format!("class {class}: chunk {}: {} changed since its unit (sha256)", c.chunk, p.display()),
            ));
        }
        for (line, v) in read_jsonl_lines(&from_disk, &p)? {
            admit_record(Some(index_sha), &v)
                .map_err(|e| eyre!("REFUSED [{}] class {class} chunk {}: {e}", e.name(), c.chunk))?;
            check_engine_build(&v, engine_commit, &format!("class {class} chunk {}", c.chunk))?;
            if direct {
                admit_direct_line(&v, &format!("class {class} chunk {}", c.chunk))?;
            } else if let Some(d) = foreign_format_bytes(RecordKind::Contracted, line.as_bytes()) {
                return Err(refused(
                    UNKNOWN_RECORD_FORMAT,
                    format!("class {class} chunk {}: contracted line {}: {d}", c.chunk, v["id"]),
                ));
            }
            if let Some(id) = v["id"].as_str()
                && !seen.insert(id.to_owned())
            {
                return Err(refused("ContractedNotTheChunk", format!("class {class}: graph {id} in two chunks")));
            }
        }
        files.push(p);
    }
    let want: BTreeSet<String> = all_ids.iter().cloned().collect();
    if seen != want {
        let missing: Vec<&String> = want.difference(&seen).take(5).collect();
        return Err(refused(
            "MissingChunk",
            format!(
                "class {class}: {} contracted graphs for the {} generated; missing {missing:?}",
                seen.len(),
                want.len()
            ),
        ));
    }
    Ok(files)
}

// ------------------------------------------------------------------------------------------ the unit

/// What the multiplet worker holds.
pub struct MultipletWorker {
    pub run_dir: PathBuf,
    pub node: usize,
    pub worker: usize,
    pub engine: PathBuf,
    pub model: PathBuf,
    pub settings: PathBuf,
    /// The engine's options of the science (they enter the work directory's digest).
    pub options: Vec<String>,
    /// The engine's wall limit, s (operations: on its command line only).
    pub wall_limit_s: f64,
    pub tool: PathBuf,
    pub dot_only: PathBuf,
    pub frozen: Value,
    pub generator: Option<(Scheme, Arc<feynkit_model::Model>)>,
    pub nets: Option<NetModel>,
    /// The peak RSS, MB, of the processes started for the unit evaluated last: the engine and the contraction
    /// tool's two calls.
    pub children_peak_mb: f64,
    /// The run's direct declaration ([`sealed_direct`], at [`MultipletWorker::open`]); `None`: a tagged run.
    pub direct: Option<DirectDeclared>,
    /// The pinned side file of the second decider, given to every `contract` call.
    pub second_verdicts: Option<SecondVerdictsPin>,
    /// The seed source of the units ([`admit_seed`]).
    pub seed: Option<SeedPin>,
    /// The run's vertex cut (the config's, which is the plan's: [`cut_is_the_runs`] at the open).
    pub vertex_cut: VertexCut,
}

/// The run's direct declaration: THE one declaration rule on the configured `settings` input against the SEALED
/// settings digest of the frozen identity `frozen` ([`crate::direct_scheme::direct_scheme_of_file`], read as
/// [`crate::groups::refuse_direct_on_component_route`] reads it); never read from a record. `None`: a tagged run.
pub fn sealed_direct(settings: &Path, frozen: &Value) -> Option<DirectDeclared> {
    crate::direct_scheme::direct_scheme_of_file(settings, frozen["settings_sha256"].as_str().unwrap_or(""))
}

impl MultipletWorker {
    /// Opens the worker side of the multiplet route (the frozen identifiers checked; the run's direct declaration
    /// from the sealed settings, [`sealed_direct`]). Under a vertex cut first the environment, the configured one and
    /// this process's own ([`crate::groups::WORKER_ENV_UNDER_A_CUT`]).
    pub fn open(ctx: &WorkerContext, options: Vec<String>, row_form: &str, pins: RunPins) -> Result<Self> {
        if pins.vertex_cut.is_cut() {
            crate::groups::refuse_other_worker_env(&gammaloop_renorm::config::RunConfig::load(ctx.run_dir)?.workers)?;
            crate::groups::refuse_other_live_env(std::env::vars_os().map(|(name, _)| name.to_string_lossy().into_owned()))?;
        }
        let frozen = check_frozen(ctx.run_dir, ctx.inputs, row_form, &pins)?;
        let settings = input(ctx.inputs, "settings")?.clone();
        let direct = sealed_direct(&settings, &frozen);
        Ok(Self {
            run_dir: ctx.run_dir.to_path_buf(),
            node: ctx.node,
            worker: ctx.worker,
            engine: input(ctx.inputs, "engine")?.clone(),
            model: input(ctx.inputs, "rules")?.clone(),
            settings,
            options,
            wall_limit_s: ctx.engine_wall_limit_s,
            tool: input(ctx.inputs, "contract_tool")?.clone(),
            dot_only: dot_only_dir(ctx.inputs)?,
            frozen,
            generator: None,
            nets: None,
            children_peak_mb: 0.0,
            direct,
            second_verdicts: pins.second_verdicts,
            seed: pins.seed,
            vertex_cut: pins.vertex_cut,
        })
    }

    /// THE work directory of a chunk with the graphs `ids` (and the sha256 of their list), as the evaluation opens
    /// it ([`Self::work_digest`]; the tests call this very construction).
    pub fn work_path(&self, p: &Payload, ids: &[String]) -> (PathBuf, String) {
        let ids_sha = sha256_hex(ids.join("\n").as_bytes());
        let digest = self.work_digest(&ids_sha, p.order, p.external_space);
        (self.run_dir.join("work").join(&p.group).join(format!("c{}-{}", p.chunk, &digest[..12])), ids_sha)
    }

    fn s(&self, k: &str) -> String {
        self.frozen[k].as_str().unwrap_or("").to_owned()
    }

    /// The digest of a chunk's work directory: the frozen identifiers of what computes, the science's engine
    /// options as the unit has them ([`options_of_unit`]; never the wall limit), the chunk's graph ids, the order and
    /// the row form.
    pub fn work_digest(&self, ids_sha: &str, order: u32, space: Option<ExternalSpace>) -> String {
        sha256_hex(
            [
                self.s("engine_sha256"),
                self.s("model_sha256"),
                self.s("settings_sha256"),
                options_of_unit(&self.options, space).join(" "),
                ids_sha.to_owned(),
                order.to_string(),
                FORMULATION.to_owned(),
                self.s("contraction_tool_sha256"),
                self.s("dot_only_class_bases_sha256"),
                self.s("row_form"),
            ]
            .join("\0")
            .as_bytes(),
        )
    }

    /// The graphs of `class` in the table of the check, read again and compared with the digest that the run is frozen to:
    /// those of `listing`, in its order.
    fn checked(&self, class: &str, listing: &DotListing) -> Result<Vec<CheckedGraph>> {
        let table = checked_graphs_path(&self.run_dir);
        let bytes = std::fs::read(&table).map_err(|e| refused(GRAPHS_NOT_CHECKED, format!("{}: {e}", table.display())))?;
        let (have, frozen) = (sha256_hex(&bytes), self.s(CHECKED_GRAPHS_SHA256));
        if have != frozen {
            return Err(refused(GRAPHS_NOT_CHECKED, format!("{}: sha256 {have}, the run is frozen to {frozen}", table.display())));
        }
        let rows = checked_graphs(&bytes, Some(class))?.remove(class).unwrap_or_default();
        let listed = listing.ids.iter().map(|id| (id, listing.loops.get(id)));
        if !rows.iter().map(|g| (&g.id, Some(&g.loops))).eq(listed) {
            return Err(refused(GRAPHS_NOT_CHECKED, format!("group {class}: its list of graphs is not the one that was checked, {} and {} graphs", listing.ids.len(), rows.len())));
        }
        Ok(rows)
    }

    /// COMPUTE (`UnitEvaluator::compute`): the evaluation as before the split, in its order and with its failures
    /// (`Err` is a failure at the step `stage` names when it returns, every negative outcome of the route included;
    /// a fault of the one reader that rides in it is compute's typed outcome `Computed::Fault` instead), up to and
    /// including the class sum; each file that a decision reads is read ONCE, when its producer has ended, into the
    /// buffer that the decision uses and that names the file ([`Once`]). Then `usage.json`, the sync, and the named
    /// files ([`unit_file_names`]).
    fn compute_inner(&mut self, unit: &UnitSpec, stage: &mut &'static str) -> Result<Computed> {
        root_form(&self.run_dir)?;
        *stage = "payload";
        let p: Payload = serde_json::from_value(unit.payload.clone()).wrap_err("the unit's payload")?;
        // the plan states the space of every unit of a direct run under a vertex cut and of no other ([`space_of_class`]):
        // without it (the manifest of an older build) the class would be computed in the settings' space
        if p.external_space.is_some() != (self.vertex_cut.is_cut() && self.direct.is_some()) {
            let said = p.external_space.map_or("no external space", ExternalSpace::name);
            let (cut, scheme) = (self.vertex_cut.describe(), if self.direct.is_some() { "direct" } else { "tagged" });
            let at = format!("group {} chunk {}: the unit states {said}", p.group, p.chunk);
            return Err(refused(EXTERNAL_SPACE_NOT_THE_CLASS, format!("{at}, in a {scheme} run of {cut}")));
        }
        let mut once = Once { root: Root::new(&self.run_dir)?, files: BTreeMap::new() };
        *stage = "generation";
        if self.generator.is_none() {
            self.generator = Some(load_generator(&self.model)?);
        }
        let generator = self.generator.as_ref().expect("loaded");
        let cut = self.vertex_cut;
        let listing: DotListing =
            ensure_dots_cut(&self.run_dir, generator, &p.group, &p.class_fields, &p.tuple, p.order, p.graphs_total, cut)?;
        *stage = "work";
        let ids: Vec<String> = listing.ids[p.first..p.end].to_vec();
        let (work, _) = self.work_path(&p, &ids);
        if let Some(aside) = crate::groups::fresh_work(&work)? {
            eprintln!("groups (multiplet): unit {}: an earlier work directory set aside as {}", unit.id, aside.display());
        }
        let dots = work.join("dots");
        std::fs::create_dir_all(&dots)?;
        let src = dots_dir(&self.run_dir, &p.group);
        let checked = if cut == VertexCut::Counterterms { Some(self.checked(&p.group, &listing)?) } else { None };
        for (k, id) in ids.iter().enumerate() {
            let (made, link) = (src.join(format!("{id}.dot")), dots.join(format!("{id}.dot")));
            if let Some(checked) = &checked {
                // the engine reads this copy, so that the bytes that were compared are the bytes that are computed
                let bytes = std::fs::read(&made).map_err(|e| refused(GRAPHS_NOT_CHECKED, format!("{}: {e}", made.display())))?;
                let (have, want) = (sha256_hex(&bytes), &checked[p.first + k].sha256);
                if have != *want {
                    return Err(refused(GRAPHS_NOT_CHECKED, format!("{}: sha256 {have}, {want} was checked", made.display())));
                }
                std::fs::write(&link, &bytes)?;
            } else if !link.exists() {
                std::os::unix::fs::symlink(&made, &link)?;
            }
            // Under a vertex cut every graph file the engine will read is checked, whoever wrote it
            if cut.is_cut() {
                let text = std::fs::read_to_string(&link).wrap_err_with(|| format!("{}", link.display()))?;
                let ghost = generator.0.ghost_number(&p.tuple).map_err(|e| eyre!("group {}: {e}", p.group))?;
                cut.check_dot(id, &text, &generator.0, p.order as usize, ghost).map_err(|e| {
                    refused(cut.outside(), format!("group {} chunk {}: {e}", p.group, p.chunk))
                })?;
            }
        }
        // SEED ROUTE (B): with `[backend] seed`, the source run's admitted outputs of the same graphs ([`admit_seed`]:
        // the records and their journal, each verified against the source's seal) are copied into the fresh work and
        // the ENGINE IS NOT RUN; the copies must be the admitted bytes (`SeedChanged`, below). Without a seed, the
        // unit as before. PER UNIT, by its place in the run's sealed partition ([`partition_place`]): a SEEDED unit
        // replays its partition entry (the admitted seed must be that entry: `SeedPartitionMismatch`); an UNSEEDED
        // unit (the source did not seal it) runs the engine fresh, the run's frozen engine; a unit outside the
        // partition is refused.
        let seeded: Option<AdmittedSeed> = match &self.seed {
            None => None,
            Some(seed) => {
                *stage = "seed";
                let bytes = once
                    .root
                    .below(&seed_partition_path(&self.run_dir))
                    .and_then(|at| once.root.read(&at, None))
                    .map_err(eyre::Report::new)?;
                match partition_place(&bytes, &self.frozen["seed_source"], &p.group, p.chunk)? {
                    PartitionPlace::Unseeded => None,
                    PartitionPlace::Seeded(entry) => {
                        let ids_sha = sha256_hex(ids.join("\n").as_bytes());
                        let admitted = admit_seed(seed, &self.frozen, &self.options, &entry, &ids_sha)?;
                        let s = |k: &str| admitted.source[k].as_str().unwrap_or_default().to_owned();
                        let admitted_entry = SeededUnit {
                            group: p.group.clone(),
                            chunk: p.chunk,
                            graph_ids_sha256: ids_sha,
                            work_dir: s("work_dir"),
                            records_sha256: s("records_sha256"),
                            journal_sha256: s("journal_sha256"),
                            usage_sha256: s("usage_sha256"),
                        };
                        if admitted_entry != entry {
                            return Err(refused(
                                "SeedPartitionMismatch",
                                format!(
                                    "group {} chunk {}: the seed admitted now {admitted_entry:?} is not the sealed \
                                     partition's {entry:?}",
                                    p.group, p.chunk
                                ),
                            ));
                        }
                        let rp = work.join("records.jsonl");
                        std::fs::write(&rp, &admitted.records)?;
                        std::fs::write(feynkit_renorm::direct_completion::journal_path(&rp), &admitted.journal)?;
                        Some(admitted)
                    }
                }
            }
        };
        let ledger = self.run_dir.join("ledger").join(format!("node{}.w{}.jsonl", self.node, self.worker));
        let usage = if seeded.is_some() {
            None
        } else {
            let options = options_of_unit(&self.options, p.external_space);
            let run = EngineRun {
                run_dir: &self.run_dir,
                engine: &self.engine,
                model: &self.model,
                settings: &self.settings,
                options: &options,
                wall_limit_s: self.wall_limit_s,
                work: &work,
                dots: &dots,
                order: p.order,
                unit: &unit.id,
                group: &p.group,
                chunk: p.chunk,
                chunks: p.chunks,
                graphs: ids.len(),
                role: "engine",
                ledger: ledger.clone(),
                rss_guard_bytes: None,
                prefix: Vec::new(),
                // THE CONTRACTING UNIT: raw records only, never a group record of raw records
                group_record: false,
            };
            *stage = "engine";
            let usage = run.run()?;
            self.children_peak_mb = self.children_peak_mb.max(usage.peak_mb());
            if usage.killed_for.is_some() || usage.signal.is_some() {
                // a failure with what was observed: the driver's crash rules decide, the next evaluation starts fresh
                return Err(eyre!(
                    "group {} chunk {}: the engine was killed ({}, signal {:?})",
                    p.group,
                    p.chunk,
                    usage.killed_for.as_deref().unwrap_or("not by this worker"),
                    usage.signal
                ));
            }
            Some(usage)
        };
        *stage = "records";
        let rp = work.join("records.jsonl");
        once.read(&rp);
        // The records read ONCE (the buffer the decisions below use) and the journal in the work directory are the
        // admitted seed's, byte for byte (the byte check between the copies and their source); no group file is
        // written in this route
        if let Some(seed) = &seeded {
            // The copied journal read ONCE, into the cache the unit's receipt hashes
            let journal = feynkit_renorm::direct_completion::journal_path(&rp);
            once.read(&journal);
            let records_equal = matches!(once.files.get(&rp), Some(Ok(b)) if *b == seed.records);
            let journal_equal = matches!(once.files.get(&journal), Some(Ok(b)) if *b == seed.journal);
            if !(records_equal && journal_equal) {
                *stage = "seed";
                return Err(refused(
                    "SeedChanged",
                    format!(
                        "group {} chunk {}: the work directory's copies are not the admitted seed (records.jsonl equal \
                         {records_equal}, its journal equal {journal_equal})",
                        p.group, p.chunk
                    ),
                ));
            }
        }
        // absent: no record (the engine's "no record"); there but not UTF-8: the records' failure; any other
        // failure of the read: the typed fault
        let (records, foreign) = match once.files.get(&rp) {
            Some(Ok(b)) => records_of(b, &rp)?,
            Some(Err(FilesFault::Absent { .. })) | None => (BTreeMap::new(), BTreeMap::new()),
            Some(Err(f)) => return Err(eyre::Report::new(f.clone())),
        };
        let direct = self.direct.is_some();
        let step = usage.as_ref().map_or(EngineStep::Replayed, |u| EngineStep::Ran(u.rc, u.signal));
        let form = records_verdict(&p, &ids, &records, &foreign, step, &self.s("engine_commit"), stage, direct)?;
        // the raw key form: frozen at the run's first chunk (compared, never read)
        let kf = crate::groups::frozen_key_form_path(&self.run_dir);
        let was = if create_exclusive(&kf, form.as_bytes())? {
            None
        } else {
            let b = once.root.below(&kf).and_then(|at| once.root.read(&at, None)).map_err(|f| match f {
                FilesFault::Absent { .. } => eyre::Report::new(std::io::Error::from_raw_os_error(libc::ENOENT)),
                f => eyre::Report::new(f),
            })?;
            Some(String::from_utf8(b).map_err(|_| std::io::Error::new(std::io::ErrorKind::InvalidData, "stream did not contain valid UTF-8"))?)
        };
        frozen_form(&p, &form, was.as_deref())?;
        // STEP (1) on the chunk's own graph files, in process (one thread), compared with the frozen outputs
        *stage = "dot_only";
        let t1 = Instant::now();
        if self.nets.is_none() {
            self.nets = Some(load_run_model(&self.model, &self.frozen)?);
        }
        let nets = self.nets.as_ref().expect("loaded");
        once.read(&self.dot_only.join("class_bases.jsonl"));
        let frozen_line = class_line(&|q: &Path| once.text(q), &self.dot_only, &p.group)?;
        // the form of the loaded model for this class's files
        let words = FlavourCtx::new(nets, &frozen_line.legs, &p.group)
            .map_err(|e| eyre!("REFUSED [{}] class {}: {}", e.name, p.group, e.detail))?;
        let concrete = frozen_line.concrete_model.clone();
        let step1 = work.join("dot_only");
        std::fs::create_dir_all(&step1)?;
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build()?;
        let out = pool.install(|| {
            feynkit_renorm::networks::dotonly::run_class(nets, &p.group, &dots, &step1, concrete.as_deref())
        });
        if out.line.status != "generated" {
            let r = out.line.refusal.as_ref();
            return Err(eyre!(
                "group {} chunk {}: graph {}: DotOnlyRefused: [{}] {} (status {})",
                p.group,
                p.chunk,
                r.and_then(|r| r.graph.clone()).unwrap_or_else(|| "-".into()),
                r.map(|r| r.name.as_str()).unwrap_or("?"),
                r.map(|r| r.detail.as_str()).unwrap_or(""),
                out.line.status
            ));
        }
        once.wrote(&step1.join("class_bases.jsonl"), (serde_json::to_string(&out.line.to_json())? + "\n").into_bytes())?;
        for f in [format!("{}/networks.jsonl", p.group), format!("{}/coordinates.jsonl", p.group)] {
            once.read(&step1.join(f));
        }
        compare_dot_only(&|q: &Path| once.text(q), &step1, &self.dot_only, &p.group, &ids)
            .wrap_err_with(|| format!("group {} chunk {}", p.group, p.chunk))?;
        let step1_seconds = t1.elapsed().as_secs_f64();
        // STEP (2): the contraction of the chunk by the frozen tool
        *stage = "contraction";
        let contracted = work.join("contracted.jsonl");
        let log = work.join("contract.log");
        let _ = std::fs::remove_file(&log);
        let tool_commit = self.s("contraction_tool_commit");
        let mut args: Vec<String> = [
            "contract", "--model", &self.model.display().to_string(), "--class", &p.group,
            "--dots", &dots.display().to_string(), "--records", &work.join("records.jsonl").display().to_string(),
            "--networks", &step1.display().to_string(), "--out", &contracted.display().to_string(),
            "--tool-commit", &tool_commit,
        ]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
        // The pinned side file of the second decider (absent: the arguments as before); with the frozen model's
        // sha256
        args.extend(second_verdicts_args(self.second_verdicts.as_ref(), &self.s("model_sha256")));
        let cu = run_tool(&[], &self.tool, &args, &log)?;
        self.children_peak_mb = self.children_peak_mb.max(cu.peak_rss_bytes / (1024.0 * 1024.0));
        ledger_line(&ledger, &unit.id, &p.group, p.chunk, "contract", &cu)?;
        match (cu.rc, cu.signal) {
            (Some(0), _) => {}
            (Some(1), _) => {
                let text = std::fs::read_to_string(&log).unwrap_or_default();
                let r = tool_refusals(&text);
                let first = r.first().cloned().unwrap_or_else(|| "no refusal line".into());
                // `refused [<name>] graph <id>: ...` -> the name first, then the graph
                let (name, rest) = first
                    .strip_prefix("refused [")
                    .and_then(|x| x.split_once("] "))
                    .map(|(n, r)| (n.to_owned(), r.to_owned()))
                    .unwrap_or(("ContractRefused".into(), first.clone()));
                return Err(eyre!(
                    "group {} chunk {}: {rest} [{name}] (ContractRefused: {} graphs refused by the contraction tool)",
                    p.group,
                    p.chunk,
                    r.len()
                ));
            }
            (rc, signal) => {
                return Err(eyre!(
                    "group {} chunk {}: the contraction tool ended with rc {rc:?}, signal {signal:?}",
                    p.group,
                    p.chunk
                ));
            }
        }
        let index_sha = self.s("index_model_sha256");
        once.read(&contracted);
        check_contracted_with(
            &|q: &Path| once.text(q),
            value_form(&words),
            &contracted,
            &index_sha,
            &self.s("engine_commit"),
            &ids,
            direct,
        )
        .wrap_err_with(|| format!("group {} chunk {}", p.group, p.chunk))?;
        // the rows: the class sum of the chunk's OWN contracted records (group_sum on contracted records only)
        *stage = "class_sum";
        let chunk_sum = work.join("chunk_sum.json");
        let mut args =
            sum_args(&self.model, &p.group, p.order, &[contracted.clone()], &step1, &self.frozen, &ids, &chunk_sum)?;
        // a DIRECT run: a sum over one chunk says so, `--chunk`, and is written `partial` (the gate's chunk mode
        // admits nothing else); a tagged run never passes it
        if direct {
            args.push("--chunk".into());
        }
        let su = run_tool(&[], &self.tool, &args, &log)?;
        self.children_peak_mb = self.children_peak_mb.max(su.peak_rss_bytes / (1024.0 * 1024.0));
        ledger_line(&ledger, &unit.id, &p.group, p.chunk, "chunk_sum", &su)?;
        if su.rc != Some(0) {
            return Err(eyre!(
                "group {} chunk {}: the chunk's class sum ended with rc {:?}, signal {:?}",
                p.group,
                p.chunk,
                su.rc,
                su.signal
            ));
        }
        once.read(&chunk_sum);
        // THE FILES ARE WHOLE: what the unit used (its graphs, as read from the listing, and its resources), then
        // every file named by the bytes its decisions used, synced
        *stage = "files";
        let used = match (&usage, &seeded) {
            (Some(usage), _) => json!({
                "graph_ids": ids,
                "cpu_seconds": usage.cpu_seconds, "wall_seconds": usage.wall_seconds,
                "peak_rss_bytes": usage.peak_rss_bytes, "engine_rc": usage.rc, "engine_signal": usage.signal,
                "step1_seconds": step1_seconds,
                "contraction_cpu_seconds": cu.cpu_seconds + su.cpu_seconds,
                "contraction_peak_rss_bytes": cu.peak_rss_bytes.max(su.peak_rss_bytes),
            }),
            // The declared replayed form (the engine fields not run)
            (None, seed) => replayed_usage(
                &ids,
                seed.as_ref().map_or(&Value::Null, |s| &s.source),
                step1_seconds,
                cu.cpu_seconds + su.cpu_seconds,
                cu.peak_rss_bytes.max(su.peak_rss_bytes),
            ),
        };
        let used = serde_json::to_string(&used)? + "\n";
        once.wrote(&work.join(USAGE), used.into_bytes())?;
        let work_name = once.root.below(&work)?.name();
        let mut files = Vec::new();
        for name in unit_file_names(&p.group, &work_name) {
            let path = self.run_dir.join(&name);
            let bytes = once.bytes(&path)?;
            once.root.sync(&RootRel::named(&name)?, false)?;
            files.push(NamedFile { path: name, sha256: sha256_hex(&bytes), len: bytes.len() as u64 });
        }
        for dir in [work.clone(), step1.clone(), step1.join(&p.group)] {
            once.root.sync(&once.root.below(&dir)?, true)?;
        }
        Ok(Computed::Files { work: work_name, files })
    }
}

impl UnitEvaluator for MultipletWorker {
    fn compute(&mut self, unit: &UnitSpec, _store: &mut dyn DeltaStore) -> Computed {
        self.children_peak_mb = 0.0;
        let mut stage = "start";
        match self.compute_inner(unit, &mut stage) {
            Ok(c) => c,
            Err(e) => fault_of(&e)
                .map_or_else(|| Computed::Ended(UnitFailure::new(stage, format!("{e:#}"))), Computed::Fault),
        }
    }

    fn checks(
        &self,
        unit: &UnitSpec,
        work: &str,
        files: &[NamedFile],
    ) -> std::result::Result<std::result::Result<UnitOutcome, UnitFailure>, FilesFault> {
        // the run's model: the one compute loaded, or the same loader's
        let loaded;
        let nets = match &self.nets {
            Some(n) => n,
            None => match load_run_model(&self.model, &self.frozen) {
                Ok(n) => {
                    loaded = n;
                    &loaded
                }
                Err(e) => {
                    return fault_of(&e).map_or_else(|| Ok(Err(UnitFailure::new("dot_only", format!("{e:#}")))), Err);
                }
            },
        };
        unit_checks_with(&self.run_dir, &self.dot_only, &self.frozen, Some(nets), unit, work, files, self.direct)
    }

    fn children_peak_rss_mb(&self) -> Option<f64> {
        (self.children_peak_mb > 0.0).then_some(self.children_peak_mb)
    }
}

/// The fields of a multiplet unit's record that do not depend on the process or the clock.
pub const CONTENT_FIELDS: [&str; 10] = [
    "formulation",
    "group",
    "chunk",
    "chunks",
    "graphs",
    "first",
    "end",
    "graph_ids_sha256",
    "contracted_sha256",
    "chunk_sum_keys",
];

// ------------------------------------------------------------------------------------------ the unit in two steps

/// THE ONE READER of compute and of the checks: the run directory opened once, not through a link at its own name,
/// and below it each component opened from its parent's handle with no link followed: a link at any component at
/// or below the root is unreadable, never absent and never read. The components ABOVE the root (the operator's)
/// and the tools' own executables are outside it. (`Dir::open` follows links in the path it opens; this helper
/// does not.)
struct Root {
    fd: std::os::fd::OwnedFd,
    path: PathBuf,
}

/// A path BELOW the run's root, relative to it: the only argument of the reader. It is made in exactly two ways:
/// [`RootRel::named`] from a name that is already relative to the root (a receipt's name, taken as it is, never
/// stripped), and [`Root::below`] from a full path by removing the root ONCE. The reader strips nothing.
#[derive(Debug, Clone, PartialEq, Eq)]
struct RootRel {
    rel: PathBuf,
    /// How a fault names it: the name as given, or the full path.
    shown: String,
}

impl RootRel {
    /// A name already relative to the root, as it is: plain components only.
    fn named(name: &str) -> std::result::Result<RootRel, FilesFault> {
        use std::os::unix::ffi::OsStrExt;
        if !plain_path(std::ffi::OsStr::new(name).as_bytes(), false) {
            let detail = "not a plain path relative to the run's root".to_owned();
            return Err(FilesFault::Unreadable { path: name.to_owned(), detail });
        }
        Ok(RootRel { rel: PathBuf::from(name), shown: name.to_owned() })
    }

    /// The name, relative to the root.
    fn name(&self) -> String {
        self.rel.display().to_string()
    }
}

/// `openat` with no link followed at the last component (and no other component given).
fn open_at(dir: std::os::fd::RawFd, name: &std::ffi::OsStr, flags: libc::c_int) -> std::io::Result<std::os::fd::OwnedFd> {
    use std::os::unix::ffi::OsStrExt;
    let c = std::ffi::CString::new(name.as_bytes()).map_err(|_| std::io::Error::from(std::io::ErrorKind::InvalidInput))?;
    // SAFETY: a valid C string; the returned descriptor is owned here.
    let fd = unsafe { libc::openat(dir, c.as_ptr(), libc::O_RDONLY | libc::O_NOFOLLOW | libc::O_CLOEXEC | flags) };
    if fd < 0 {
        return Err(std::io::Error::last_os_error());
    }
    // SAFETY: a descriptor just opened and not shared.
    Ok(unsafe { std::os::fd::FromRawFd::from_raw_fd(fd) })
}

/// The form check of the run's root, a pure predicate on its spelling ([`ROOT_FORM`]); the entry points call it
/// first, before anything is parsed or opened.
fn root_form(run_dir: &Path) -> std::result::Result<(), FilesFault> {
    use std::os::unix::ffi::OsStrExt;
    if plain_path(run_dir.as_os_str().as_bytes(), true) {
        return Ok(());
    }
    Err(FilesFault::Unreadable { path: run_dir.display().to_string(), detail: ROOT_FORM.to_owned() })
}

impl Root {
    /// The run's root, given in its one form ([`root_form`]), opened in one open: no link followed at its last
    /// component, as a directory (the components above it are the operator's: searched, links followed).
    fn new(run_dir: &Path) -> std::result::Result<Root, FilesFault> {
        root_form(run_dir)?;
        let fd = open_at(libc::AT_FDCWD, run_dir.as_os_str(), libc::O_DIRECTORY).map_err(|e| io_fault(e, run_dir))?;
        Ok(Root { fd, path: run_dir.to_owned() })
    }

    /// A full path below the root as a [`RootRel`]: in BYTES, the exact root and one `/` removed ONCE, the
    /// untouched rest plain; any other path is no path below the root.
    fn below(&self, full: &Path) -> std::result::Result<RootRel, FilesFault> {
        use std::os::unix::ffi::OsStrExt;
        let shown = full.display().to_string();
        let rest = full.as_os_str().as_bytes().strip_prefix(self.path.as_os_str().as_bytes());
        match rest.and_then(|r| r.strip_prefix(b"/")) {
            Some(r) if plain_path(r, false) => Ok(RootRel { rel: PathBuf::from(std::ffi::OsStr::from_bytes(r)), shown }),
            _ => Err(FilesFault::Unreadable { path: shown, detail: "not a path below the run's root".into() }),
        }
    }

    /// The file or directory `at`: each component from its parent's handle, no link followed; `flags` for the last
    /// (`O_DIRECTORY` for a directory).
    fn open(&self, at: &RootRel, flags: libc::c_int) -> std::result::Result<std::fs::File, FilesFault> {
        use std::os::fd::AsRawFd;
        let names: Vec<&std::ffi::OsStr> = at.rel.iter().collect();
        let Some((last, dirs)) = names.split_last() else {
            return Err(FilesFault::Unreadable { path: at.shown.clone(), detail: "the root itself".into() });
        };
        let mut dir: Option<std::os::fd::OwnedFd> = None;
        for d in dirs {
            let at_fd = dir.as_ref().map_or(self.fd.as_raw_fd(), |f| f.as_raw_fd());
            dir = Some(open_at(at_fd, d, libc::O_DIRECTORY).map_err(|e| io_fault(e, Path::new(&at.shown)))?);
        }
        let at_fd = dir.as_ref().map_or(self.fd.as_raw_fd(), |f| f.as_raw_fd());
        let file = open_at(at_fd, last, libc::O_NONBLOCK | flags).map_err(|e| io_fault(e, Path::new(&at.shown)))?;
        Ok(std::fs::File::from(file))
    }

    /// The regular file `at`, read whole; another length than `len` (when given), at its opening or of the
    /// bytes read, is changed. A fault names `at` as given.
    fn read(&self, at: &RootRel, len: Option<u64>) -> std::result::Result<Vec<u8>, FilesFault> {
        let shown = at.shown.clone();
        let unreadable = |detail: String| FilesFault::Unreadable { path: shown.clone(), detail };
        let changed = |n: u64, len: u64| FilesFault::Changed { path: shown.clone(), detail: format!("{n} bytes, named with {len}") };
        let mut file = self.open(at, 0)?;
        let meta = file.metadata().map_err(|e| unreadable(format!("stat: {e}")))?;
        if !meta.is_file() {
            return Err(unreadable(format!("not a regular file ({:?})", meta.file_type())));
        }
        // the length at the opening (before a large file is read) and of the bytes read
        let bad_len = |n: u64| len.is_some_and(|l| l != n);
        if bad_len(meta.len()) {
            return Err(changed(meta.len(), len.unwrap_or(0)));
        }
        let mut bytes = Vec::new();
        std::io::Read::read_to_end(&mut file, &mut bytes).map_err(|e| unreadable(format!("reading: {e}")))?;
        if bad_len(bytes.len() as u64) {
            return Err(changed(bytes.len() as u64, len.unwrap_or(0)));
        }
        Ok(bytes)
    }

    /// Syncs a file or a directory below the root, opened as [`Root::read`] opens.
    fn sync(&self, at: &RootRel, dir: bool) -> std::result::Result<(), FilesFault> {
        let f = self.open(at, if dir { libc::O_DIRECTORY } else { 0 })?;
        f.sync_all().map_err(|e| FilesFault::Unreadable { path: at.shown.clone(), detail: format!("sync: {e}") })
    }
}

/// An I/O failure of the reader as a fault: not there is absent, anything else (a link: ELOOP, ENOTDIR; a
/// permission) unreadable.
fn io_fault(e: std::io::Error, at: &Path) -> FilesFault {
    let path = at.display().to_string();
    match e.kind() {
        std::io::ErrorKind::NotFound => FilesFault::Absent { path },
        _ => FilesFault::Unreadable { path, detail: e.to_string() },
    }
}

/// A fault of compute's reader as an error: an absent file with the message the base gave for it (`reading
/// <path>: No such file or directory`), else the fault itself, which rides in the error (compute's typed
/// outcome `Computed::Fault`).
fn fault_error(f: &FilesFault, path: &Path) -> eyre::Report {
    match f {
        FilesFault::Absent { .. } => eyre::Report::new(std::io::Error::from_raw_os_error(libc::ENOENT))
            .wrap_err(format!("reading {}", path.display())),
        f => eyre::Report::new(f.clone()),
    }
}

#[cfg(test)]
thread_local! {
    /// Test only: called with the path of a file compute has just written.
    pub(crate) static AFTER_WRITE: std::cell::Cell<Option<fn(&Path)>> = const { std::cell::Cell::new(None) };
}

/// What compute read and wrote, each ONCE, by the one reader ([`Root`]): a file it wrote, the bytes in memory at
/// the write (rule A); a file of the engine, of step (1) or of the tools, the bytes of its one read when its
/// producer had ended; a sealed input, the bytes of its one read. These serve every decision and name the files.
struct Once {
    root: Root,
    files: BTreeMap<PathBuf, std::result::Result<Vec<u8>, FilesFault>>,
}

impl Once {
    fn read(&mut self, path: &Path) {
        let r = self.root.below(path).and_then(|at| self.root.read(&at, None));
        self.files.insert(path.to_owned(), r);
    }

    /// Writes a file and keeps the bytes written: they decide and they name it.
    fn wrote(&mut self, path: &Path, bytes: Vec<u8>) -> Result<()> {
        write_atomic(path, &bytes)?;
        #[cfg(test)]
        if let Some(after) = AFTER_WRITE.with(|h| h.get()) {
            after(path);
        }
        self.files.insert(path.to_owned(), Ok(bytes));
        Ok(())
    }

    /// The bytes of a file read or written once; any other (a sealed input not kept) read now, by the same reader.
    fn bytes(&self, path: &Path) -> Result<std::borrow::Cow<'_, [u8]>> {
        let got = match self.files.get(path) {
            Some(g) => g.as_ref().map(|b| std::borrow::Cow::Borrowed(b.as_slice())).map_err(Clone::clone),
            None => self.root.below(path).and_then(|at| self.root.read(&at, None)).map(std::borrow::Cow::Owned),
        };
        got.map_err(|f| fault_error(&f, path))
    }

    /// A file's text as [`from_disk`] gives it.
    fn text(&self, path: &Path) -> Result<String> {
        text_of(self.bytes(path)?.into_owned(), path)
    }
}

/// The format check's finding ([`foreign_format_bytes`]) on the line kept for each graph (`None`:
/// none).
type ForeignByGraph = BTreeMap<String, Option<String>>;

/// The latest record of each graph of the bytes of a records file: bytes that are not UTF-8 are the records' failure
/// (never "no record"). Beside it, the format check's finding on the bytes of the line kept for each graph (read
/// strictly, before any map is built).
fn records_of(bytes: &[u8], path: &Path) -> Result<(BTreeMap<String, Value>, ForeignByGraph)> {
    let text = std::str::from_utf8(bytes)
        .map_err(|_| std::io::Error::new(std::io::ErrorKind::InvalidData, "stream did not contain valid UTF-8"))
        .wrap_err_with(|| format!("the records {}", path.display()))?;
    let mut foreign = ForeignByGraph::new();
    let latest = crate::groups::latest_records_in_by(text, path, |id, line| {
        foreign.insert(id.to_owned(), foreign_format_bytes(RecordKind::Raw, line.as_bytes()));
    })?;
    Ok((latest, foreign))
}

/// The engine's verdict on each graph and its exit (THE ONE MAPPING, `groups::chunk_outcome`: the exit of an engine
/// that ran, or the replay of an admitted seed, [`EngineStep`]), the records' engine build (stage `records`), then
/// their one key form (stage `key_form`), in the evaluation's order: the chunk's key form, or `Err`, the failure at
/// the step `stage` names (made by compute, and again by the checks). `direct`: the run's sealed declaration (a
/// tagged run: the format check on the records' bytes, `foreign`; a direct run: [`admit_direct_raw`]).
#[allow(clippy::too_many_arguments)]
fn records_verdict(
    p: &Payload,
    ids: &[String],
    records: &BTreeMap<String, Value>,
    foreign: &ForeignByGraph,
    step: EngineStep,
    engine_commit: &str,
    stage: &mut &'static str,
    direct: bool,
) -> Result<String> {
    *stage = "records";
    let (engine, exited_ok) = match step {
        EngineStep::Ran(rc, signal) => (format!("engine rc {rc:?}, signal {signal:?}"), rc == Some(0)),
        EngineStep::Replayed => ("engine not run (the records of an admitted seed, replayed)".to_owned(), true),
    };
    crate::groups::chunk_outcome(&p.group, p.chunk, ids, records, &engine, exited_ok).map_err(|cause| eyre!(cause))?;
    // THE ENGINE IDENTITY of the chunk's records (their build, `gammaloop_id`) is the run's frozen engine
    // (mu_join 1 (e)): a record of another build, or of an unidentified one, fails the unit
    for id in ids {
        if let Some(r) = records.get(id) {
            check_engine_build(r, engine_commit, &format!("group {} chunk {}", p.group, p.chunk))?;
            let stated = crate::direct_readers::stated_space(r);
            if let Some(space) = p.external_space.filter(|space| space.name() != stated) {
                let at = format!("group {} chunk {}: raw record {id}", p.group, p.chunk);
                return Err(refused(EXTERNAL_SPACE_NOT_THE_CLASS, format!("{at} is {stated}, the class {}", space.name())));
            }
        }
    }
    *stage = "key_form";
    let forms: BTreeSet<&str> = ids.iter().filter_map(|i| records.get(i)?["key_form"].as_str()).collect();
    if forms.len() != 1 {
        return Err(eyre!("group {} chunk {}: key forms {forms:?} in one chunk", p.group, p.chunk));
    }
    if direct {
        admit_direct_raw(&format!("group {} chunk {}", p.group, p.chunk), ids, records)?;
    } else {
        // The format check: after the base's own checks, a record of another format is refused by
        // its one name
        for id in ids {
            if let Some(Some(d)) = foreign.get(id) {
                return Err(refused(
                    UNKNOWN_RECORD_FORMAT,
                    format!("group {} chunk {}: raw record {id}: {d}", p.group, p.chunk),
                ));
            }
        }
    }
    Ok(forms.into_iter().next().expect("one").to_owned())
}

/// The raw records of a DIRECT run's chunk, in place of the format check and after the base's own checks: the
/// record kept for each graph of `ids` through THE admission of a direct member ([`admit_direct_member`] on its
/// `key_form`, the function the end gate calls on the same records: one admission, two callers); a refusal, or a
/// record without the direct stamp, is `DirectRecordNotAdmitted` (the gate's name), naming `at` and the graph.
fn admit_direct_raw(at: &str, ids: &[String], records: &BTreeMap<String, Value>) -> Result<()> {
    for id in ids {
        let Some(r) = records.get(id) else { continue };
        match admit_direct_member(r, "key_form") {
            Ok(Some(_)) => {}
            Ok(None) => {
                return Err(refused("DirectRecordNotAdmitted", format!("{at}: raw record {id}: not a direct record")));
            }
            Err(e) => return Err(refused("DirectRecordNotAdmitted", format!("{at}: raw record {id}: {e}"))),
        }
    }
    Ok(())
}

/// The chunk's key form against the run's frozen one (`was`; `None`: this unit has just frozen it).
fn frozen_form(p: &Payload, form: &str, was: Option<&str>) -> Result<()> {
    match was {
        Some(was) if was != form => Err(eyre!(
            "group {} chunk {}: key form {form:?}, the run is frozen to {was:?} (refused)",
            p.group,
            p.chunk
        )),
        _ => Ok(()),
    }
}

/// The file of a unit's work directory where compute writes what the unit used: `graph_ids` (the chunk's slice of
/// its group's DOT listing, as compute read it) and [`USAGE_FIELDS`].
pub const USAGE: &str = "usage.json";

/// The fields of a unit's record that compute writes into [`USAGE`]: the process's and the clock's.
pub const USAGE_FIELDS: [&str; 8] = [
    "cpu_seconds", "wall_seconds", "peak_rss_bytes", "engine_rc", "engine_signal", "step1_seconds",
    "contraction_cpu_seconds", "contraction_peak_rss_bytes",
];

/// The named files of a multiplet unit, relative to the run directory, all in its work directory `work`: all that
/// [`unit_checks`] reads of the unit. The records' journal ([`RECORDS_JOURNAL`]) LAST, so the record seals its
/// sha256 ([`SEALED_JOURNAL_FIELD`]); the checks hash it and parse nothing of it.
pub fn unit_file_names(group: &str, work: &str) -> Vec<String> {
    let step1 = [format!("dot_only/{group}/networks.jsonl"), format!("dot_only/{group}/coordinates.jsonl")];
    [
        "records.jsonl",
        "dot_only/class_bases.jsonl",
        &step1[0],
        &step1[1],
        "contracted.jsonl",
        "chunk_sum.json",
        USAGE,
        RECORDS_JOURNAL,
    ]
        .iter()
        .map(|f| format!("{work}/{f}"))
        .collect()
}

/// The fault that ended a read of the checks, if one did.
fn fault_of(e: &eyre::Report) -> Option<FilesFault> {
    e.chain().find_map(|c| c.downcast_ref::<FilesFault>()).cloned()
}

/// A sealed input of the checks (the frozen DOT-only outputs below `dot_only`, the frozen key form: a seeded run's
/// sealed partition, [`seed_partition_path`]), read by the one reader ([`Root`]); any other path is no input of the
/// checks. The fault rides in the error.
fn sealed(root: &Root, dot_only: &Path, path: &Path) -> Result<Vec<u8>> {
    if !path.starts_with(dot_only)
        && path != crate::groups::frozen_key_form_path(&root.path)
        && path != seed_partition_path(&root.path)
    {
        let (path, detail) = (path.display().to_string(), "no input of the checks".to_owned());
        return Err(eyre::Report::new(FilesFault::Unreadable { path, detail }));
    }
    root.below(path).and_then(|at| root.read(&at, None)).map_err(eyre::Report::new)
}

/// The named files of a unit, VERIFIED before anything is parsed: exactly [`unit_file_names`] of the work
/// directory `work` that the caller gives (it must be `work/<group>/c<chunk>-<...>` of the unit), each a regular
/// file below the run directory of the length and sha256 it was named with. Their bytes, by absolute path.
fn read_named(root: &Root, p: &Payload, work: &str, files: &[NamedFile]) -> std::result::Result<BTreeMap<PathBuf, Vec<u8>>, FilesFault> {
    let changed = |path: &str, detail: &str| FilesFault::Changed { path: path.to_owned(), detail: detail.to_owned() };
    let leaf = work.strip_prefix(&format!("work/{}/c{}-", p.group, p.chunk));
    if !leaf.is_some_and(|l| !l.is_empty() && !l.contains('/') && l != "." && l != "..") {
        return Err(changed(work, &format!("not a work directory of group {} chunk {}", p.group, p.chunk)));
    }
    let want = unit_file_names(&p.group, work);
    let given: BTreeSet<&str> = files.iter().map(|f| f.path.as_str()).collect();
    if given.len() != files.len() {
        return Err(changed(work, "a file is named twice"));
    }
    if let Some(f) = files.iter().find(|f| !want.contains(&f.path)) {
        return Err(changed(&f.path, "named, but not a file of the unit's work directory"));
    }
    let mut out = BTreeMap::new();
    for w in &want {
        let Some(f) = files.iter().find(|f| &f.path == w) else { return Err(changed(w, "a file of the unit not named")) };
        let bytes = root.read(&RootRel::named(&f.path)?, Some(f.len))?;
        let sha = sha256_hex(&bytes);
        if sha != f.sha256 {
            return Err(changed(&f.path, &format!("sha256 {sha}, named with {}", f.sha256)));
        }
        out.insert(root.path.join(&f.path), bytes);
    }
    Ok(out)
}

/// THE CHECKS of a multiplet unit (`UnitEvaluator::checks`; the module documentation): [`read_named`], then the
/// decisions of compute on the named files (the engine's verdicts and exit, build, key form, step (1), contracted
/// lines) and the final block (the class sum, its header, the rows, the record, the five checks). The inner `Err`
/// is a failure at the step its stage names, exactly as compute's (never a result); the outer `Err` is a fault of
/// the named files or of a sealed input (no outcome).
pub fn unit_checks(
    run_dir: &Path,
    dot_only: &Path,
    frozen: &Value,
    nets: Option<&NetModel>,
    unit: &UnitSpec,
    work: &str,
    files: &[NamedFile],
) -> std::result::Result<std::result::Result<UnitOutcome, UnitFailure>, FilesFault> {
    unit_checks_with(run_dir, dot_only, frozen, nets, unit, work, files, None)
}

/// [`unit_checks`] on a run of either method, `direct` the run's sealed declaration ([`sealed_direct`]; the worker's
/// [`MultipletWorker::direct`]). `None`: exactly [`unit_checks`]. A DIRECT run: the raw records through the direct
/// member admission, the contracted lines through THE line admission, the chunk's `partial` class sum through the
/// core's chunk-sum reader with the join of the lines' stamps, its rows range checked.
#[allow(clippy::too_many_arguments)]
pub fn unit_checks_with(
    run_dir: &Path,
    dot_only: &Path,
    frozen: &Value,
    nets: Option<&NetModel>,
    unit: &UnitSpec,
    work: &str,
    files: &[NamedFile],
    direct: Option<DirectDeclared>,
) -> std::result::Result<std::result::Result<UnitOutcome, UnitFailure>, FilesFault> {
    root_form(run_dir)?;
    let p: Payload = match serde_json::from_value(unit.payload.clone()).wrap_err("the unit's payload") {
        Ok(p) => p,
        Err(e) => return Ok(Err(UnitFailure::new("payload", format!("{e:#}")))),
    };
    let root = Root::new(run_dir)?;
    let named = read_named(&root, &p, work, files)?;
    let read = |q: &Path| -> Result<String> {
        match named.get(q) {
            Some(b) => text_of(b.clone(), q),
            None => text_of(sealed(&root, dot_only, q)?, q),
        }
    };
    let mut stage = "start";
    match checks_of(&root, dot_only, frozen, nets, &p, work, &read, &named, &mut stage, direct.is_some()) {
        Ok(o) => Ok(Ok(o)),
        Err(e) => fault_of(&e).map_or_else(|| Ok(Err(UnitFailure::new(stage, format!("{e:#}")))), Err),
    }
}

#[allow(clippy::too_many_arguments)]
fn checks_of(
    root: &Root,
    dot_only: &Path,
    frozen: &Value,
    nets: Option<&NetModel>,
    p: &Payload,
    work_name: &str,
    read: ReadText,
    named: &BTreeMap<PathBuf, Vec<u8>>,
    stage: &mut &'static str,
    direct: bool,
) -> Result<UnitOutcome> {
    let run_dir = &root.path;
    let work = &run_dir.join(work_name);
    let s = |k: &str| frozen[k].as_str().unwrap_or("").to_owned();
    *stage = "files";
    let up = work.join(USAGE);
    let used: Value = serde_json::from_str(&read(&up)?).wrap_err_with(|| format!("{}", up.display()))?;
    let field = |k: &str| used.get(k).cloned().ok_or_else(|| eyre!("{}: no field {k}", up.display()));
    let ids: Vec<String> = serde_json::from_value(field("graph_ids")?)?;
    // The usage's engine step against the run's frozen seed and the unit's place in the run's sealed partition
    // (read as a sealed input of the checks)
    let place = match frozen.get("seed_source").filter(|s| !s.is_null()) {
        None => None,
        Some(seed) => {
            let bytes = sealed(root, dot_only, &seed_partition_path(run_dir))?;
            Some(partition_place(&bytes, seed, &p.group, p.chunk)?)
        }
    };
    let step = usage_engine_step(&used, frozen, place.as_ref(), &up)?;
    let mut record = json!({
        "formulation": FORMULATION,
        "group": p.group, "chunk": p.chunk, "chunks": p.chunks, "graphs": ids.len(),
        "first": p.first, "end": p.end, "graph_ids_sha256": sha256_hex(ids.join("\n").as_bytes()),
        "work_dir": work_name,
    });
    for k in USAGE_FIELDS {
        record[k] = field(k)?;
    }
    *stage = "records";
    let rp = work.join("records.jsonl");
    if step == EngineStep::Replayed {
        // the replayed usage names the records the unit holds, and the sealed record says the engine did not run
        let sha = sha256_hex(&named[&rp]);
        if used["seed_source"]["records_sha256"] != sha.as_str() {
            return Err(refused(
                "ReplayedUsageMalformed",
                format!("{}: seed_source.records_sha256 {}, the records' {sha}", up.display(), used["seed_source"]["records_sha256"]),
            ));
        }
        // And the named journal is the one the replay claims
        let journal_sha = sha256_hex(&named[&work.join(RECORDS_JOURNAL)]);
        if used["seed_source"]["journal_sha256"] != journal_sha.as_str() {
            return Err(refused(
                "ReplayedUsageMalformed",
                format!(
                    "{}: seed_source.journal_sha256 {}, the journal's {journal_sha}",
                    up.display(),
                    used["seed_source"]["journal_sha256"]
                ),
            ));
        }
        record["engine_step"] = json!(ENGINE_STEP_REPLAYED);
        record["seed_source"] = used["seed_source"].clone();
    }
    let (records, foreign) = records_of(&named[&rp], &rp)?;
    let form = records_verdict(p, &ids, &records, &foreign, step, &s("engine_commit"), stage, direct)?;
    let was = String::from_utf8(sealed(root, dot_only, &crate::groups::frozen_key_form_path(run_dir))?)
        .map_err(|_| std::io::Error::new(std::io::ErrorKind::InvalidData, "stream did not contain valid UTF-8"))?;
    frozen_form(p, &form, Some(&was))?;
    record["key_form"] = json!(form);
    *stage = "dot_only";
    let step1 = work.join("dot_only");
    compare_dot_only(read, &step1, dot_only, &p.group, &ids)
        .wrap_err_with(|| format!("group {} chunk {}", p.group, p.chunk))?;
    *stage = "contraction";
    // the form of the LOADED MODEL, derived once (the condition (i)): the class line's legs through the one
    // sealed reader; without a model or a flavour group, Plain
    let words = match nets {
        None => None,
        Some(n) => FlavourCtx::new(n, &class_line(read, dot_only, &p.group)?.legs, &p.group)
            .map_err(|e| eyre!("REFUSED [{}] class {}: {}", e.name, p.group, e.detail))?,
    };
    let vform = value_form(&words);
    let contracted = work.join("contracted.jsonl");
    let (lines, stamps) =
        check_contracted_with(read, vform, &contracted, &s("index_model_sha256"), &s("engine_commit"), &ids, direct)
            .wrap_err_with(|| format!("group {} chunk {}", p.group, p.chunk))?;
    // THE FINAL BLOCK of the evaluation (the counts are those of the class line step (1) wrote)
    *stage = "class_sum";
    let chunk_sum = work.join("chunk_sum.json");
    let sum = if direct {
        read_direct_chunk_sum(read, &chunk_sum, &stamps, vform)?
    } else {
        read_class_record(read, &chunk_sum, vform)?
    };
    check_class_header(&sum, frozen, &p.group, p.order)
        .wrap_err_with(|| format!("group {} chunk {}", p.group, p.chunk))?;
    let rows = if direct { rows_of_checked(&sum, p.order)? } else { rows_of(&sum, p.order) };
    // In a direct run, a graph whose raised flags its admitted twin resolves (THE shared decision of the `/3` gate, on
    // the unit's own named files and the frozen side pin) is not unclean; the raw record stays as written
    let resolved = if direct {
        crate::direct_readers::resolved_raw_flags(
            &named[&rp],
            Some(&named[&contracted]),
            frozen["second_verdicts_sha256"].as_str(),
        )
    } else {
        BTreeSet::new()
    };
    let unclean: Vec<&String> = unclean_graphs(&ids, &records, &resolved);
    let cleaned = ids.iter().filter(|id| records.get(*id).is_some_and(record_cleaned)).count();
    let decorations: usize = lines.iter().map(|l| l.decorations.len()).sum();
    let counts = class_line(read, &step1, &p.group)?.counts;
    record["records_sha256"] = json!(sha256_hex(&named[&rp]));
    // The records' journal, a named file, sealed beside them
    record[SEALED_JOURNAL_FIELD] = json!(sha256_hex(&named[&work.join(RECORDS_JOURNAL)]));
    record["contracted_sha256"] = json!(sha256_hex(&named[&contracted]));
    record["chunk_sum_sha256"] = json!(sha256_hex(&named[&chunk_sum]));
    // the chunk sum's keys as written; a record read with a direct stamp is never written back
    // (`StampedClassRecordNotWritten`), so a direct run takes them from the admitted document's own bytes
    record["chunk_sum_keys"] = if direct {
        serde_json::from_str::<Value>(&read(&chunk_sum)?)?["keys"].clone()
    } else {
        sum.to_json()?["keys"].clone()
    };
    record["basis_id"] = json!(sum.basis.id);
    record["basis_dimension"] = json!(sum.basis.elements.len());
    record["decorations"] = json!(decorations);
    record["computed_zero_decorations"] = json!(counts.computed_zero_decorations);
    record["computed_zero_graphs"] = json!(counts.computed_zero_graphs);
    record["unclean_records"] = json!(unclean.len());
    record["unclean_graphs"] = json!(unclean.iter().take(20).collect::<Vec<_>>());
    record["cleaned_records"] = json!(cleaned);
    let mut checks = BTreeMap::new();
    checks.insert("every_graph_of_the_chunk_ok".to_owned(), true);
    checks.insert("no_unclean_record".to_owned(), unclean.is_empty());
    checks.insert("dot_only_outputs_equal_the_frozen".to_owned(), true);
    checks.insert("contracted_records_are_the_chunk".to_owned(), lines.len() == ids.len());
    checks.insert("rows_from_contracted_records".to_owned(), true);
    Ok(UnitOutcome::Values { rows, checks, record })
}

/// The worker's count: the unit's UNCLEAN graphs, in the order of `ids`, those whose raw record's flags are not clear
/// ([`record_unclean`], the end gate's rule, [`crate::groups::record_flags_clear`]), less the graphs whose raised
/// flags the admitted twin resolves (`resolved`; a direct run only).
fn unclean_graphs<'a>(
    ids: &'a [String],
    records: &BTreeMap<String, Value>,
    resolved: &BTreeSet<String>,
) -> Vec<&'a String> {
    ids.iter().filter(|id| records.get(*id).is_some_and(record_unclean) && !resolved.contains(*id)).collect()
}

// ------------------------------------------------------------------------------------------ the barrier

/// The barrier's reading of a sealed unit record `record` of chunk `k`: why it fails its class, if it does.
/// Unclean records (`unclean_records` above 0), or an `unclean_records` missing or not a non-negative integer,
/// which is never read as 0.
fn barrier_unclean_failure(record: &Value, k: usize) -> Option<String> {
    match record["unclean_records"].as_u64() {
        Some(0) => None,
        Some(u) => Some(format!("unclean records: {u} (chunk {k})")),
        None => Some(format!("unclean records: unclean_records missing or not a non-negative integer (chunk {k})")),
    }
}

/// The barrier of the multiplet route (module documentation).
#[allow(clippy::too_many_arguments)]
pub fn barrier(
    ctx: &BarrierContext,
    plan: &[PlannedGroup],
    selected: &BTreeMap<String, Option<BTreeSet<usize>>>,
    outs: &BTreeMap<String, UnitOutcome>,
    max_graphs_per_chunk: usize,
    order: u32,
    row_form: &str,
    memory_max_mb: f64,
    selection_reason: Option<&str>,
    pins: &RunPins,
) -> Result<BarrierOutcome> {
    let frozen = check_frozen(ctx.run_dir, ctx.inputs, row_form, pins)?;
    // the run's direct declaration from the sealed settings, never from a record
    let direct = sealed_direct(input(ctx.inputs, "settings")?, &frozen).is_some();
    let tool = input(ctx.inputs, "contract_tool")?;
    let model = input(ctx.inputs, "rules")?;
    let dot_only = dot_only_dir(ctx.inputs)?;
    // the LOADED MODEL decides the form of every class record read back here
    let nets = NetModel::from_text(&std::fs::read_to_string(model)?)
        .map_err(|e| eyre!("REFUSED [{}] {}", e.name, e.detail))?;
    let index_sha = frozen["index_model_sha256"].as_str().unwrap_or("").to_owned();
    let engine_commit = frozen["engine_commit"].as_str().unwrap_or("").to_owned();
    let classes_dir = ctx.out_dir.join("classes");
    std::fs::create_dir_all(&classes_dir)?;
    let mut summary = Vec::new();
    let mut notes = BTreeMap::new();
    let mut written_ok = true;
    let mut n: BTreeMap<&str, usize> = BTreeMap::new();
    for g in plan.iter().filter(|g| selected.contains_key(&g.id)) {
        let status = g.class_status.clone().unwrap_or_default();
        if status != "generated" {
            let state = if status == "proved empty" { "proved_empty" } else { "refused" };
            *n.entry(state).or_default() += 1;
            summary.push(json!({"id": g.id, "state": state, "class_status": status, "detail": g.no_graphs_reason}));
            continue;
        }
        let Some(total) = g.total.filter(|t| *t > 0) else {
            *n.entry("failed").or_default() += 1;
            summary.push(json!({"id": g.id, "state": "failed", "class_status": status,
                "reason": "a generated class without graphs in the plan"}));
            continue;
        };
        let bounds = feynkit_renorm::group_plan::chunk_bounds(total, max_graphs_per_chunk);
        let mut chunks = Vec::new();
        let mut failure = None;
        for k in 0..bounds.len() {
            match outs.get(&unit_id(&g.id, k)) {
                Some(UnitOutcome::Values { record, .. }) => {
                    if let Some(why) = barrier_unclean_failure(record, k) {
                        failure.get_or_insert(why);
                    }
                    chunks.push(ChunkAtBarrier { chunk: k, record });
                }
                None => {}
            }
        }
        if let Some(reason) = failure.or_else(|| ctx.sums.incomplete.get(&g.id).map(|v| v.join("; "))) {
            *n.entry("failed").or_default() += 1;
            summary.push(json!({"id": g.id, "state": "failed", "class_status": status, "reason": reason}));
            continue;
        }
        let in_selection = selected.get(&g.id).and_then(|s| s.as_ref()).map(BTreeSet::len);
        if chunks.len() < bounds.len() && in_selection.is_some_and(|s| s < bounds.len()) {
            *n.entry("partial").or_default() += 1;
            notes.insert(
                format!("partial {}", g.id),
                format!(
                    "{} of {} chunks run (selection: {}): no class record",
                    chunks.len(),
                    bounds.len(),
                    selection_reason.unwrap_or("")
                ),
            );
            summary.push(json!({"id": g.id, "state": "partial", "class_status": status,
                "chunks_done": chunks.len(), "chunks": bounds.len()}));
            continue;
        }
        let r = (|| -> Result<Value> {
            let listing: DotListing = serde_json::from_str(&std::fs::read_to_string(
                dots_dir(ctx.run_dir, &g.id).join("graphs.json"),
            )?)?;
            let files = barrier_inputs_with(
                ctx.run_dir, &g.id, &chunks, bounds.len(), &listing.ids, &index_sha, &engine_commit, direct,
            )?;
            let dir = classes_dir.join(&g.id);
            std::fs::create_dir_all(&dir)?;
            let out = dir.join("class_record.json");
            let tmp = dir.join("class_record.json.tmp");
            let _ = std::fs::remove_file(&tmp);
            let args = sum_args(model, &g.id, order, &files, &dot_only, &frozen, &listing.ids, &tmp)?;
            let mut prefix = gammaloop_renorm::numa::scope_prefix("gamma5-groups-barrier.slice");
            prefix.push("-p".into());
            prefix.push(format!("MemoryMax={}M", memory_max_mb as u64));
            let log = dir.join("class_sum.log");
            let _ = std::fs::remove_file(&log);
            let u = run_tool(&prefix, tool, &args, &log)?;
            ledger_line(&ctx.run_dir.join("ledger").join("barrier.jsonl"), &format!("{}#sum", g.id), &g.id,
                bounds.len(), "barrier", &u)?;
            if u.rc != Some(0) {
                return Err(eyre!(
                    "the class sum ended with rc {:?} signal {:?}: {}",
                    u.rc,
                    u.signal,
                    std::fs::read_to_string(&log).unwrap_or_default().lines().last().unwrap_or("")
                ));
            }
            let words = class_words(&nets, &dot_only, &g.id)?;
            let rec = read_class_record_with(&from_disk, &tmp, value_form(&words), direct)?;
            check_class_header(&rec, &frozen, &g.id, order)?;
            let got: BTreeSet<&str> = rec.graphs.iter().map(|x| x.id.as_str()).collect();
            let want: BTreeSet<&str> = listing.ids.iter().map(String::as_str).collect();
            if got != want {
                return Err(refused("MissingChunk", format!("class {}: the class record holds {} of {} graphs",
                    g.id, got.len(), want.len())));
            }
            std::fs::rename(&tmp, &out)?;
            let decorations: usize = rec.graphs.iter().map(|x| x.decorations.len()).sum();
            let zero_dec: usize = rec.graphs.iter().flat_map(|x| &x.decorations).filter(|d| d.computed_zero).count();
            Ok(json!({"id": g.id, "state": "done", "class_status": status, "chunks": bounds.len(),
                "class_record": format!("classes/{}/class_record.json", g.id), "sha256": file_sha256(&out)?,
                "basis_id": rec.basis.id, "basis_dimension": rec.basis.elements.len(),
                "graphs": rec.graphs.len(), "decorations": decorations,
                "computed_zero_decorations": zero_dec,
                "computed_zero_graphs": rec.graphs.iter().filter(|x| x.computed_zero).count(),
                "keys": rec.keys.len(), "unclean": rec.c12.unclean, "cleaned": rec.c12.cleaned}))
        })();
        match r {
            Ok(v) => {
                *n.entry("done").or_default() += 1;
                summary.push(v);
            }
            Err(e) => {
                written_ok = false;
                *n.entry("failed").or_default() += 1;
                summary.push(json!({"id": g.id, "state": "failed", "class_status": status,
                    "reason": format!("barrier: {e:#}")}));
            }
        }
    }
    let count = |k: &str| n.get(k).copied().unwrap_or(0);
    let summary_path = ctx.out_dir.join("groups.json");
    write_atomic(
        &summary_path,
        serde_json::to_string_pretty(&json!({"formulation": FORMULATION, "groups": summary,
            "done": count("done"), "failed": count("failed"), "partial": count("partial"),
            "proved_empty": count("proved_empty"), "refused": count("refused")}))?
        .as_bytes(),
    )?;
    let mut checks = BTreeMap::new();
    checks.insert("every_summable_class_has_its_class_record".to_owned(), written_ok);
    checks.insert("class_records_from_contracted_records_only".to_owned(), true);
    notes.insert(
        "classes".into(),
        format!(
            "{} done, {} failed, {} partial, {} proved empty, {} refused",
            count("done"),
            count("failed"),
            count("partial"),
            count("proved_empty"),
            count("refused")
        ),
    );
    Ok(BarrierOutcome { outputs: BTreeMap::from([("groups".to_owned(), summary_path)]), checks, notes })
}

pub mod packed;

#[cfg(test)]
mod tests;
#[cfg(test)]
mod checks_tests;
