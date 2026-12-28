//! The packed run of the multiplet classes in the direct method: [`gammaloop_renorm::packed`] over GammaLoop
//! (`[backend] name = "multiplet-packed"`).
//!
//! A unit is one chunk of a class's graphs with `order` integration loops. Its graphs are evaluated in one engine process
//! or in one process each ([`PackedConfig::graphs_per_process`], class by class), every graph in a sealed run of its own,
//! and its raw records go into one pack. The unit's verdict is made from the pack alone ([`MultipletRoute`]'s `judge`).
//! Nothing is contracted here: the contraction and the class sums work on finished packs, after the gate let them pass.
//!
//! What a unit computes and what it takes over:
//! - the plan `/3` says that no graph has a counterterm vertex, so no value depends on a counterterm and no pre-use record
//!   is needed; that is decided from the bytes the identity names, before anything is frozen and at every start of a worker
//!   ([`admitted_plan`]). That a sealed graph is such a graph is read from its DOT file, before it is computed and again
//!   when its pack is judged; that the plan is complete, its proofs hold and its classes are the seal's is checked when the
//!   phase closes, by the drive and by the gate ([`plan_lacks`]);
//! - the graphs are read from the packed index, each by its sha256;
//! - the seals, the settings used and the admission of the records are checked from the pack's bytes: every setting the
//!   engine writes into a record is compared with the run's configuration, those no input states with
//!   `[backend.record_settings]`, and the digest of the regularization symbols with the one of the run's model;
//! - a record with a value is a whole raw one by the engine's own rule ([`feynkit_renorm::whole_record`]);
//! - a record with a logarithm or the auxiliary mass left in a pole, or with a flag that nothing explains, stops its
//!   class ([`Flags::stop`]); one with either in the constant alone, all of it in retained groups that are zero for the
//!   engine's reader, is held for the second decider; a flag raised at an element alone stops nothing: the graph is
//!   named, and its class passes only with a proof that the element is clean.

use feynkit_renorm::direct_admission::DirectOptionLabel;
use feynkit_renorm::direct_completion::{CompletionError, RecordsScheme, journal_scheme, verify_direct_completion, verify_direct_journal, verify_direct_stop};
use feynkit_renorm::group_plan::STAGE_ORDER;
use feynkit_renorm::empty_groups::RuleSet;
use feynkit_renorm::group_plan::plan3::{ClassStatus, Plan3Class, ProofContext};
use feynkit_renorm::group_plan::vertex_cut::MAX_VERTEX_LOOP_ORDER_FIELD;
use feynkit_renorm::one_loop_route::CycleRules;
use feynkit_renorm::pre_use_route::{Stated, admit, plan_port};
use feynkit_renorm::whole_record::{admit_raw, whole_record};
use gammaloop_renorm::backend::{Backend, BackendFactory, OrderContext, PhaseSpec, PlanContext, STOP_STAGE};
use gammaloop_renorm::packed::container::{GraphState, Pack};
use gammaloop_renorm::packed::flags::{Flags, Own};
use gammaloop_renorm::packed::second::Held;
use gammaloop_renorm::packed::session::{Job, Limits, Run, Seal};
use gammaloop_renorm::packed::account::{account, close};
use gammaloop_renorm::packed::source::{ChunkGraph, ExternalSpace, Index, is_cut, seal_of};
use gammaloop_renorm::packed::supplement::{SWITCHES, admit_switches};
use gammaloop_renorm::packed::take::{ATTEMPTS_INPUT, Kit, not_home};
use gammaloop_renorm::packed::unit::{
    AGAIN_INPUT, COMPARE_TOOL, ClassPlan, Compared, Judged, PART_INPUT, PackedEvaluator, PackedPayload, Pair, RECEIPTS_FILE, Route,
    again_of, classes_of, command_file, part_of, plan_units,
};
use serde::{Deserialize, Serialize};

use super::*;
use crate::groups::{frozen_path, science_options};

/// The back-end's name.
pub const NAME: &str = "multiplet-packed";
/// Its run inputs: the engine, the comparing tool (`gammaloop-compare-records`), the packed index, the plan `/3`, the model
/// (`rules`) and the engine's settings. With [`PART_INPUT`](gammaloop_renorm::packed::unit::PART_INPUT) beside them: a part of the units.
pub const INPUTS: [&str; 6] = ["compare_tool", "engine", "packed_index", "plan", "rules", "settings"];
/// The checker of the subtractions against the graph files, whose answer no class can do without.
pub const REQUIRED_CHECKER: &str = "graph";
/// The options the plan compares with the records: a run states them, it does not inherit them.
const STATED_OPTIONS: [&str; 2] = ["--alias-loop-coefficients", "--loop-momentum-rule"];
/// The settings the engine writes into every direct record and that no other part of the configuration states: each is
/// named in `[backend.record_settings]` as [`text_or_json`] gives it from the record (`not set`: the record has no such
/// field). The values come from the engine's source, never from the records they are compared with.
pub const RECORD_SETTINGS: [&str; 9] = [
    "couplings",
    "depth_margin",
    "insertion_roles",
    "loop_normalisation",
    "max_split_gammas",
    "open_slot_threshold",
    "record_level",
    "separate_term_calls_above_bytes",
    "symbols",
];
/// The variables an engine process gets beside the engine's switches, here and on a cluster: none of them reaches a value.
const NO_VALUE: [(&str, &str); 6] = [
    ("GL_NO_HARD_WARNINGS", "1"),
    ("MALLOC_MMAP_THRESHOLD_", "33554432"),
    ("MALLOC_TRIM_THRESHOLD_", "68719476736"),
    ("PATH", "/usr/bin:/bin"),
    ("RAYON_NUM_THREADS", "1"),
    ("SYMBOLICA_HIDE_BANNER", "1"),
];
/// The fields of the frozen identity that name what computes a unit's values.
const COMPUTES: [&str; 5] = [
    "engine_commit",
    "engine_sha256",
    "index_model_sha256",
    "model_sha256",
    "settings_sha256",
];

fn no(name: &str, detail: impl std::fmt::Display) -> eyre::Report {
    eyre!("REFUSED [{name}] {detail}")
}

/// What is chosen for one class, by its measured cost.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ClassChoice {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub graphs_per_process: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub assumed_s_per_graph: Option<f64>,
}

/// The `[backend]` table.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct PackedConfig {
    pub name: String,
    /// The order; the graphs computed have `order` integration loops.
    pub order: u32,
    /// The vertex cut (`0`: the graphs of the bare model alone; the plan's header states the same). The graphs with
    /// counterterm insertions are a campaign of their own.
    pub max_vertex_loop_order: VertexCut,
    /// The stages that run, as the seal names them.
    pub stages: Vec<String>,
    /// Only these classes of the stages, with the reason.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub classes: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub selection_reason: Option<String>,
    /// Set: the index holds a sample of the classes' graphs, described here, and nothing the run makes stands for a class. The
    /// verdicts repeat it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample: Option<String>,
    pub engine_options: Vec<String>,
    /// Graphs one engine process gets at most (1: a process per graph), for a class without a choice of its own.
    pub graphs_per_process: usize,
    /// For the claims' staleness only.
    pub assumed_s_per_graph: f64,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub per_class: BTreeMap<String, ClassChoice>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub control_switches: bool,
    /// The independent checkers without whose answer on every pack no class passes. [`REQUIRED_CHECKER`] is one of them,
    /// except in a sample.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub checkers: Vec<String>,
    /// What a record must state of the [`RECORD_SETTINGS`], each of them.
    pub record_settings: BTreeMap<String, String>,
    /// Variables of the engine beside those whose values every run states, name to value: only a run over a cut has any
    /// ([`gammaloop_renorm::packed::supplement`]). They stand in the frozen identity among the engine's switches and so in
    /// that of every pack.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub other_switches: BTreeMap<String, String>,
}

/// The engine's variables that every run states: its switches and those without an effect on a value.
fn known_variables() -> Vec<&'static str> {
    gammalooprs::engine_switches::NAMES.into_iter().chain(NO_VALUE.map(|(name, _)| name)).collect()
}

/// The switches an identity has, by name.
fn switches_in(identity: &Value) -> Result<BTreeMap<String, String>> {
    serde_json::from_value(identity[ENGINE_SWITCHES].clone()).wrap_err("the engine's switches")
}

/// The environment of every engine process of a run frozen to `identity`: the switches in it and [`NO_VALUE`].
fn environment_of(identity: &Value) -> Result<BTreeMap<String, String>> {
    let mut all = switches_in(identity)?;
    all.extend(NO_VALUE.map(|(name, value)| (name.to_owned(), value.to_owned())));
    Ok(all)
}

/// How the environment of a kit differs from the run's: each variable with its value there and here.
fn other_environment(kit: &BTreeMap<String, String>, run: &BTreeMap<String, String>) -> Vec<String> {
    let differ: BTreeSet<&String> = kit.keys().chain(run.keys()).filter(|k| kit.get(*k) != run.get(*k)).collect();
    let of = |env: &BTreeMap<String, String>, k: &String| env.get(k).cloned().unwrap_or_else(|| "not set".into());
    differ.into_iter().map(|k| format!("the variable {k} {} (the run's {})", of(kit, k), of(run, k))).collect()
}

impl PackedConfig {
    /// The table read and checked; the engine's options in their canonical form.
    ///
    /// # Errors
    ///
    /// A table of another shape; a value without a meaning, by name.
    pub fn of(table: &toml::Table) -> Result<PackedConfig> {
        let mut c: PackedConfig =
            toml::Value::Table(table.clone()).try_into().wrap_err_with(|| format!("[backend] of {NAME}"))?;
        if c.max_vertex_loop_order != VertexCut::LoopOrderZero {
            return Err(no("VertexLoopOrder", "only the graphs without a counterterm vertex are built"));
        }
        c.max_vertex_loop_order.check_order(c.order as usize).map_err(|e| no("VertexLoopOrder", e))?;
        if c.order == 0 || c.graphs_per_process == 0 || c.per_class.values().any(|x| x.graphs_per_process == Some(0)) {
            return Err(eyre!("[backend] order and graphs_per_process must be at least 1"));
        }
        let distinct: BTreeSet<&String> = c.stages.iter().collect();
        if c.stages.is_empty() || distinct.len() != c.stages.len() {
            return Err(eyre!("[backend] stages: none, or one twice"));
        }
        if let Some(s) = c.stages.iter().find(|s| !STAGE_ORDER.contains(&s.as_str())) {
            return Err(eyre!("[backend] stages: {s:?} is not one of {STAGE_ORDER:?}"));
        }
        if c.classes.is_some() != c.selection_reason.as_ref().is_some_and(|r| !r.trim().is_empty()) {
            return Err(eyre!("[backend] classes and selection_reason go together"));
        }
        if c.sample.as_ref().is_some_and(|s| s.trim().is_empty()) {
            return Err(eyre!("[backend] sample: describe the sample"));
        }
        let plain = |s: &String| !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_');
        if !c.checkers.iter().all(plain) {
            return Err(eyre!("[backend] checkers: a name is letters, digits and _ ({:?})", c.checkers));
        }
        if c.sample.is_none() && !c.checkers.iter().any(|x| x == REQUIRED_CHECKER) {
            return Err(eyre!("[backend] checkers: {REQUIRED_CHECKER:?} is missing, and no class passes without it"));
        }
        if !c.record_settings.keys().map(String::as_str).eq(RECORD_SETTINGS) {
            let given: Vec<&String> = c.record_settings.keys().collect();
            return Err(eyre!("[backend.record_settings] states {given:?}, a record is compared in {RECORD_SETTINGS:?}"));
        }
        c.engine_options = science_options(&c.engine_options)?;
        for o in STATED_OPTIONS {
            if option_of(&c.engine_options, o).is_none() {
                return Err(eyre!("[backend] engine_options: state {o} (the records are compared with it)"));
            }
        }
        Ok(c)
    }

    fn graphs_per_process_of(&self, class: &str) -> usize {
        self.per_class.get(class).and_then(|c| c.graphs_per_process).unwrap_or(self.graphs_per_process)
    }

    fn seconds_of(&self, class: &str) -> f64 {
        self.per_class.get(class).and_then(|c| c.assumed_s_per_graph).unwrap_or(self.assumed_s_per_graph)
    }

    fn pins(&self) -> RunPins {
        RunPins { control_switches: self.control_switches, ..RunPins::default() }
    }
}

fn option_of<'a>(options: &'a [String], flag: &str) -> Option<&'a str> {
    options.iter().position(|o| o == flag).and_then(|i| options.get(i + 1)).map(String::as_str)
}

// ------------------------------------------------------------------------------------------ the frozen identity

/// The run's model as [`model_identity`] reads it.
struct ModelFacts {
    bytes: Vec<u8>,
    sha256: String,
    index_model: String,
    fingerprint: String,
}

/// The plan `/3` in `text`, admitted for this run: of the run's order and model, with the run's vertex cut and all its
/// stages, and without a pre-use record, which nothing of the run would read.
///
/// # Errors
///
/// `PlanMismatch` with every difference; the pre-use route's refusals.
fn admitted_plan(text: &str, cfg: &PackedConfig, model: &ModelFacts) -> Result<Plan3> {
    let plan = Plan3::read_with_cut(text).map_err(|e| refused("PlanMismatch", e.0))?;
    let h = &plan.header;
    let max = |c: VertexCut| c.max().map_or_else(|| "none".to_owned(), |m| m.to_string());
    let mut bad: Vec<String> = [
        ("order", h.order.to_string(), cfg.order.to_string()),
        (MAX_VERTEX_LOOP_ORDER_FIELD, max(h.vertex_cut), max(cfg.max_vertex_loop_order)),
        ("model sha256", h.model_sha256.clone(), model.sha256.clone()),
        ("model fingerprint", h.model_fingerprint.clone(), model.fingerprint.clone()),
        ("index model", h.index_model_sha256.clone(), model.index_model.clone()),
    ]
    .into_iter()
    .filter(|(_, plan, run)| plan != run)
    .map(|(what, plan, run)| format!("{what} {plan} (the run's {run})"))
    .collect();
    bad.extend(cfg.stages.iter().filter(|s| h.stage_scope.admits(Some(s.as_str())) != Ok(true)).map(|s| format!("stage {s} is outside its scope {}", h.stage_scope)));
    if !bad.is_empty() {
        return Err(refused("PlanMismatch", bad.join("; ")));
    }
    h.vertex_cut.check_order(h.order).map_err(|e| refused("PlanMismatch", e))?;
    let stated = Stated { pin: h.model_admission_sha256.as_deref(), vertex_cut: h.vertex_cut, ..Stated::default() };
    match admit(cfg.order, &h.port_model, &model.bytes, None, stated).map_err(pre_use_refused)? {
        None => Ok(plan),
        Some(a) => Err(refused("PlanMismatch", format!("the pre-use record {} was admitted for a run that needs none", a.pin))),
    }
}

/// The identity of a run, from its inputs, and the plan it admits ([`admitted_plan`]; the identity names the very bytes).
/// The runner is not in it: it computes no value, and what it decided is decided again from the packs by whoever judges
/// them.
fn identity_of(inputs: &BTreeMap<String, PathBuf>, cfg: &PackedConfig) -> Result<(Value, Plan3)> {
    let get = |n: &str| input(inputs, n);
    let (engine, compare) = (get("engine")?, get("compare_tool")?);
    let model = get("rules")?;
    check_model_file_name(model)?;
    let (model_sha256, model_value, index_model, fingerprint) = model_identity(model)?;
    let regularization = regularization_sha256(&model_value)?;
    let facts = ModelFacts { bytes: read_bound(model, &json!(model_sha256), "run model")?, sha256: model_sha256, index_model, fingerprint };
    let plan_text = std::fs::read_to_string(get("plan")?).wrap_err("the plan")?;
    let plan = admitted_plan(&plan_text, cfg, &facts)?;
    let (seal, chunk_table) = seal_of(get("packed_index")?)?;
    let identity = json!({
        "formulation": NAME,
        "order": cfg.order,
        "max_vertex_loop_order": cfg.max_vertex_loop_order,
        "engine_sha256": file_sha256(engine)?,
        "engine_commit": commit_of(engine),
        "engine_options": cfg.engine_options,
        "compare_tool_sha256": file_sha256(compare)?,
        "compare_tool_commit": commit_of(compare),
        "model_sha256": facts.sha256,
        "model_fingerprint": facts.fingerprint,
        "index_model_sha256": facts.index_model,
        "regularization_sha256": regularization,
        "record_settings": cfg.record_settings,
        "plan_sha256": sha256_hex(plan_text.as_bytes()),
        "settings_sha256": file_sha256(get("settings")?)?,
        "packed_index_sha256": file_sha256(get("packed_index")?)?,
        // the denominator of the run: the generator's seal and chunk table the index was built against
        "seal_sha256": seal,
        "chunk_table_sha256": chunk_table,
    });
    let identified = |k: &str| identity[k].as_str().is_some_and(feynkit_renorm::build_identity::is_full_commit);
    let bad: Vec<&str> =
        ["engine_commit", "compare_tool_commit"].into_iter().filter(|k| !identified(k)).collect();
    if !bad.is_empty() {
        return Err(refused("UnidentifiedBinary", format!("no full commit beside the binary: {bad:?}")));
    }
    admit_switches(&cfg.other_switches, &known_variables(), is_cut(get("packed_index")?)?)?;
    let mut identity = with_engine_switches(identity, &engine_switches_now()?, &cfg.pins())?;
    if !cfg.other_switches.is_empty() {
        let mut all = switches_in(&identity)?;
        all.extend(cfg.other_switches.clone());
        identity[ENGINE_SWITCHES] = json!(all);
    }
    Ok((identity, plan))
}

/// Freezes the run to its inputs (`RUN/frozen.json`) or compares them with what it is frozen to. Every entry of the
/// back-end comes through here, a worker's too, so none works without an admitted plan.
fn freeze(run_dir: &Path, inputs: &BTreeMap<String, PathBuf>, cfg: &PackedConfig) -> Result<(Value, Plan3)> {
    let (now, plan) = identity_of(inputs, cfg)?;
    let path = frozen_path(run_dir);
    if create_exclusive(&path, (serde_json::to_string_pretty(&now)? + "\n").as_bytes())? {
        return Ok((now, plan));
    }
    let was: Value = serde_json::from_str(&std::fs::read_to_string(&path)?).wrap_err_with(|| format!("{}", path.display()))?;
    refuse_changed_identity(&was, &now)?;
    Ok((was, plan))
}

// ------------------------------------------------------------------------------------------ the plan

/// The classes that run, with their stage, and the others of the stages with the reason.
#[derive(Debug, Default, PartialEq)]
struct Chosen {
    run: BTreeMap<String, String>,
    left_out: BTreeMap<String, String>,
}

/// THE choice of the classes: every class of the index in the run's stages. The index accounts for every class of the
/// generator's seal, so a class of the seal is run, not selected, empty, or named as not indexed; an index that is no cut
/// must have no class of the last kind.
fn choose(cfg: &PackedConfig, index: &Index) -> Result<Chosen> {
    // a cut has a seal of its own: a route may name a class it has no graph of (see `not_the_plans`)
    let routes = cfg.per_class.keys().filter(|_| index.cut_from.is_none());
    let named: BTreeSet<&String> = cfg.classes.iter().flatten().chain(routes).collect();
    let unknown: Vec<&&String> =
        named.iter().filter(|c| !index.classes.contains_key(**c) && !index.empty.contains_key(**c) && !index.not_indexed.contains(**c)).collect();
    if !unknown.is_empty() {
        return Err(refused("PlanMismatch", format!("no classes of the seal: {unknown:?}")));
    }
    if index.cut_from.is_none() && !index.not_indexed.is_empty() {
        let first: Vec<&String> = index.not_indexed.iter().take(5).collect();
        return Err(refused("PlanMismatch", format!("{} classes of the seal are not in the index: {first:?}", index.not_indexed.len())));
    }
    let mut out = Chosen::default();
    for (class, e) in &index.classes {
        if !STAGE_ORDER.contains(&e.stage.as_str()) {
            return Err(refused("PlanMismatch", format!("{class}: stage {:?} is not one of {STAGE_ORDER:?}", e.stage)));
        }
        if !cfg.stages.contains(&e.stage) {
            continue;
        }
        if cfg.classes.as_ref().is_some_and(|list| !list.contains(class)) {
            out.left_out.insert(class.clone(), "not selected".into());
        } else {
            out.run.insert(class.clone(), e.stage.clone());
        }
    }
    if out.run.is_empty() {
        return Err(refused("PlanMismatch", "no class to run"));
    }
    Ok(out)
}

/// The classes that run and are not the plan's: not in it, or counted there with another number of graphs. A class the plan
/// has not counted yet is no difference; a class passes only with a complete plan, which is the gate's to see.
fn not_the_plans(cfg: &PackedConfig, plan: &Plan3, index: &Index, run: &BTreeMap<String, String>) -> Vec<String> {
    let rows: BTreeMap<&str, &Plan3Class> = plan.classes.iter().map(|c| (c.id.as_str(), c)).collect();
    let mut bad: Vec<String> = cfg.per_class.keys().filter(|c| !rows.contains_key(c.as_str())).map(|c| format!("{c} is not in the plan")).collect();
    for class in run.keys() {
        let e = &index.classes[class];
        let Some(row) = rows.get(class.as_str()) else {
            bad.push(format!("{class} is not in the plan"));
            continue;
        };
        if row.stage.as_deref() != Some(e.stage.as_str()) || i64::from(row.ghost_number) != e.ghost_number as i64 {
            bad.push(format!("{class}: stage {:?} and ghost number {} (the seal's {:?} and {})", row.stage, row.ghost_number, e.stage, e.ghost_number));
        }
        if index.cut_from.is_none() && row.total().is_some_and(|n| n != e.graphs) {
            bad.push(format!("{class}: {:?} graphs (the seal's {})", row.total(), e.graphs));
        }
    }
    bad
}

/// The classes of the run's stages, or of no stage, in which the plan and the seal differ: the same classes, each generated
/// in both with the same number of graphs, or without a graph in both, which in the plan is a proof.
fn rosters_differ(cfg: &PackedConfig, plan: &Plan3, index: &Index) -> Vec<String> {
    let runs = |stage: &str| cfg.stages.iter().any(|s| s == stage);
    let graphs = |n: usize| format!("{n} graphs");
    let none = || "no graph".to_owned();
    let planned: BTreeMap<&str, String> = plan
        .classes
        .iter()
        .filter(|r| r.stage.as_deref().is_none_or(runs))
        .map(|r| {
            let is = match (r.status, r.total()) {
                (Some(ClassStatus::Generated), Some(n)) => graphs(n),
                (Some(ClassStatus::ProvedEmpty), _) => none(),
                (status, n) => format!("{status:?} with {n:?} graphs"),
            };
            (r.id.as_str(), is)
        })
        .collect();
    let generated = index.classes.iter().filter(|(_, e)| runs(&e.stage)).map(|(c, e)| (c.as_str(), graphs(e.graphs)));
    let empty = index.empty.iter().filter(|(_, e)| runs(&e.stage)).map(|(c, _)| (c.as_str(), none()));
    let sealed: BTreeMap<&str, String> = generated.chain(empty).collect();
    let all: BTreeSet<&str> = planned.keys().chain(sealed.keys()).copied().collect();
    let of = |m: &BTreeMap<&str, String>, c: &str| m.get(c).cloned().unwrap_or_else(|| "not there".to_owned());
    all.into_iter()
        .map(|c| (c, of(&planned, c), of(&sealed, c)))
        .filter(|(_, plan, seal)| plan != seal)
        .map(|(c, plan, seal)| format!("{c}: in the plan {plan}, in the seal {seal}"))
        .collect()
}

/// What the plan lacks to stand for the classes of the run's stages: it is complete, every proof that a class has no graph
/// is made again from the run's own model and comes out the same, and its classes are the seal's ([`rosters_differ`]).
///
/// # Errors
///
/// A model that cannot be read.
fn plan_lacks(cfg: &PackedConfig, plan: &Plan3, index: &Index, model: &str) -> Result<Vec<String>> {
    let read = |e: String| eyre!("the run's model: {e}");
    let mut lacks: Vec<String> = plan.require_complete().err().into_iter().collect();
    let scheme = Scheme::from_text(model).map_err(|e| read(e.to_string()))?;
    let rules = RuleSet::from_text(model).map_err(read)?;
    let cycle = CycleRules::from_text(model).map_err(read)?;
    let port = plan_port(&plan.header.port_model, cfg.order).map_err(read)?;
    let ctx = ProofContext { port: &port, scheme: &scheme, rules: &rules, cycle: Some(&cycle) };
    lacks.extend(plan.verify_proofs(&ctx).err());
    lacks.extend(rosters_differ(cfg, plan, index));
    Ok(lacks)
}

/// Everything planning reads, checked against the frozen identity and the admitted plan.
fn plan_of(cfg: &PackedConfig, inputs: &BTreeMap<String, PathBuf>, (frozen, plan): &(Value, Plan3)) -> Result<(Index, Chosen)> {
    let index = Index::read(input(inputs, "packed_index")?)?;
    let chosen = choose(cfg, &index)?;
    let bad = not_the_plans(cfg, plan, &index, &chosen.run);
    if !bad.is_empty() {
        return Err(refused("PlanMismatch", format!("{} classes: {}", bad.len(), bad[..bad.len().min(5)].join("; "))));
    }
    for class in chosen.run.keys() {
        let model = &index.classes[class].model_sha256;
        if frozen["model_sha256"].as_str() != Some(model.as_str()) {
            return Err(refused("PlanMismatch", format!("class {class}: its graphs are of the model {model}")));
        }
    }
    Ok((index, chosen))
}

// ------------------------------------------------------------------------------------------ the settings

/// The settings a record must state, from the run's inputs alone.
#[derive(Debug, Clone, PartialEq)]
struct Planned {
    order: u32,
    option: DirectOptionLabel,
    engine_commit: String,
    index_model: String,
    arithmetic: String,
    loop_momentum_rule: bool,
    alias_loop_coefficients: bool,
    regularization_sha256: String,
    /// The [`RECORD_SETTINGS`].
    record_settings: BTreeMap<String, String>,
}

/// A field as text: a string as it is, everything else as JSON with its members sorted, `not set` where there is none.
fn text_or_json(v: Option<&Value>) -> String {
    fn sorted(v: &Value) -> String {
        match v {
            Value::Object(m) => {
                let members: BTreeMap<&String, String> = m.iter().map(|(k, v)| (k, sorted(v))).collect();
                let members: Vec<String> = members.into_iter().map(|(k, v)| format!("{}:{v}", json!(k))).collect();
                format!("{{{}}}", members.join(","))
            }
            Value::Array(a) => format!("[{}]", a.iter().map(sorted).collect::<Vec<_>>().join(",")),
            v => v.to_string(),
        }
    }
    match v {
        None => "not set".to_owned(),
        Some(Value::String(s)) => s.clone(),
        Some(v) => sorted(v),
    }
}

/// The digest of the model's four regularization symbols by the engine's rule (`regularization_sha256` in the engine's
/// `renormalize.rs`): a model names them without a namespace, the engine has them in that of the model.
///
/// # Errors
///
/// `MissingRegularization`: a symbol that is not there or has another kind of name.
fn regularization_sha256(model: &Value) -> Result<String> {
    let mut text = String::new();
    for k in ["dimension", "hat_dimension", "epsilon", "evanescent_tag"] {
        let name = model["regularization"][k].as_str().filter(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_'));
        let name = name.ok_or_else(|| no("MissingRegularization", format!("the model's {k} is {}", model["regularization"][k])))?;
        text.push_str(&format!("{k}=UFO::{name}\n"));
    }
    Ok(sha256_hex(text.as_bytes()))
}

/// The exact arithmetic of the ordered evaluation as the settings file chooses it (`not set`: Vakint's default).
fn arithmetic_of(settings: &str) -> Result<String> {
    let doc: toml::Value = toml::from_str(settings).wrap_err("the settings file")?;
    let mut at = Some(&doc);
    for k in ["global", "generation", "uv", "vakint", "ordered_weight_arithmetic"] {
        at = at.and_then(|v| v.get(k));
    }
    Ok(text_or_json(at.map(serde_json::to_value).transpose()?.as_ref()))
}

impl Planned {
    /// As a map: one entry per setting. The external space is compared as a record names it: a run in d dimensions names
    /// none.
    fn settings(&self, space: ExternalSpace) -> BTreeMap<String, String> {
        let named = match space {
            ExternalSpace::DDimensional => "none named".to_owned(),
            s @ ExternalSpace::FourDimensional => s.name().to_owned(),
        };
        [
            ("alias_loop_coefficients", self.alias_loop_coefficients.to_string()),
            ("direct_option", self.option.label().to_owned()),
            ("engine_commit", self.engine_commit.clone()),
            ("external_space", named),
            ("index_model_sha256", self.index_model.clone()),
            ("index_model_state", "raw".to_owned()),
            ("key_form", "bmhv_direct/1".to_owned()),
            ("loop_momentum_rule", self.loop_momentum_rule.to_string()),
            ("loops", self.order.to_string()),
            ("lorentz_scheme", feynkit_renorm::direct_completion::DIRECT_SCHEME.to_owned()),
            ("ordered_weight_arithmetic", self.arithmetic.clone()),
            ("regularization_sha256", self.regularization_sha256.clone()),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_owned(), v))
        .chain(self.record_settings.clone())
        .collect()
    }
}

/// The settings a sealed run states ([`Planned::settings`]): the exact arithmetic stands in the journal's first line,
/// everything else in the record.
fn settings_stated(record: &Value, journal: &[u8]) -> Result<BTreeMap<String, String>> {
    let first = journal.split(|b| *b == b'\n').next().unwrap_or_default();
    let begin: Value = serde_json::from_slice(first).wrap_err("the journal's first line")?;
    let field = |k: &str| text_or_json(record.get(k));
    let space = record.get("external_space").map_or_else(|| "none named".to_owned(), |v| text_or_json(Some(v)));
    Ok([
        ("alias_loop_coefficients", field("alias_loop_coefficients")),
        ("direct_option", field("direct_option")),
        ("engine_commit", field("gammaloop_id")),
        ("external_space", space),
        ("index_model_sha256", text_or_json(record["index_model"].get("sha256"))),
        ("index_model_state", text_or_json(record["index_model"].get("state"))),
        ("key_form", field("key_form")),
        ("loop_momentum_rule", field("loop_momentum_rule")),
        ("loops", field("loops")),
        ("lorentz_scheme", field("lorentz_scheme")),
        ("ordered_weight_arithmetic", text_or_json(begin.get("ordered_weight_arithmetic"))),
        ("regularization_sha256", field("regularization_sha256")),
    ]
    .into_iter()
    .chain(RECORD_SETTINGS.map(|k| (k, field(k))))
    .map(|(k, v)| (k.to_owned(), v))
    .collect())
}

// ------------------------------------------------------------------------------------------ a sealed run

/// The declaration rule of the ordinary direct reader on a sealed run: the first line of its journal is a readable `begin`
/// line of the direct method.
fn declared_direct(at: &Path, journal: &[u8]) -> Result<()> {
    match journal_scheme(at, journal).map_err(|e| no("NotDirect", e))? {
        RecordsScheme::Direct => Ok(()),
        s => Err(no("NotDirect", format!("{}: a run of the method {}", at.display(), s.name()))),
    }
}

fn one_line<'a>(at: &str, records: &'a [u8]) -> Result<&'a [u8]> {
    let line = records.strip_suffix(b"\n").filter(|l| !l.is_empty() && !l.contains(&b'\n'));
    line.ok_or_else(|| no("OneRecordPerRun", format!("{at}: not one line")))
}

/// The one record of a sealed run.
fn record_in(at: &str, records: &[u8]) -> Result<Value> {
    serde_json::from_slice(one_line(at, records)?).wrap_err_with(|| format!("the record of {at}"))
}

/// The one record of a run in a pack, whole by the rule of the engine's own readers ([`whole_record`]).
fn whole_in(at: &str, records: &[u8]) -> Result<Value> {
    let line = std::str::from_utf8(one_line(at, records)?).wrap_err_with(|| format!("the record of {at}"))?;
    whole_record(line).map_err(|why| no("NotAWholeRecord", format!("{at}: {why}")))
}

/// Whether a run of graph `id` that is not complete ended there without a value: its last line names this graph and the
/// status of the record, and binds the bytes of the records file.
fn stopped_at(run: &Path, id: &str, journal: &[u8], records: &[u8]) -> Result<bool> {
    let Ok(stop) = verify_direct_stop(run, journal, records) else { return Ok(false) };
    Ok(stop.id == id && record_in(id, records)?["status"] == stop.status.as_str())
}

/// The state of an ended run of graph `id`, the reason of a refusal or a failure, and the engine's seconds for it.
fn finished_state(id: &str, journal: &[u8], record: &Value) -> Result<(GraphState, String, f64)> {
    if record["id"].as_str() != Some(id) {
        return Err(no("OneRecordPerRun", format!("the record of {} in the run of {id}", record["id"])));
    }
    let done: Vec<Value> = journal
        .split(|b| *b == b'\n')
        .filter_map(|l| serde_json::from_slice::<Value>(l).ok())
        .filter(|v| v["event"] == "done")
        .collect();
    let [done] = &done[..] else {
        return Err(no("OneRecordPerRun", format!("{} graphs done in the run of {id}", done.len())));
    };
    let seconds = done["seconds"].as_f64().ok_or_else(|| eyre!("the journal of {id} has no seconds"))?;
    if done["id"].as_str() != Some(id) || done["status"] != record["status"] {
        return Err(no("OneRecordPerRun", format!("the journal of {id} says {} {}", done["id"], done["status"])));
    }
    let state = match record["status"].as_str() {
        Some("ok") => return Ok((GraphState::Ok, String::new(), seconds)),
        Some("refused") => GraphState::Refused,
        Some("failed") => GraphState::Failed,
        _ => return Err(no("OneRecordPerRun", format!("{id}: a finished run of status {}", record["status"]))),
    };
    let error = record["error"].as_str().unwrap_or("no reason in the record");
    let why = record["refusal"].as_str().map_or_else(|| error.to_owned(), |name| format!("[{name}] {error}"));
    Ok((state, why, seconds))
}

/// Whether the receipts beside a finished run are those its journal's last line states: none on both sides, or the bytes
/// before the file's last line by number and sha256, and an `end` line behind them.
fn receipts_as_sealed(id: &str, journal: &[u8], receipts: Option<&[u8]>) -> Result<()> {
    let bad = |why: &str| no("ReceiptsNotSealed", format!("graph {id}: {why}"));
    let finished = last_line(journal);
    let stated = (finished["receipts_bytes_before_end"].as_u64(), finished["receipts_sha256_before_end"].as_str());
    let (n, sha256, file) = match (stated, receipts) {
        ((None, None), None) => return Ok(()),
        ((Some(n), Some(sha256)), Some(file)) => (usize::try_from(n)?, sha256, file),
        (_, there) => return Err(bad(&format!("a file of receipts: {}, its journal states {stated:?}", there.is_some()))),
    };
    let (before, end) = file.split_at_checked(n).ok_or_else(|| bad("the file is shorter than its journal states"))?;
    if sha256_hex(before) != sha256 {
        return Err(bad("the file has not the sha256 its journal states"));
    }
    if serde_json::from_slice::<Value>(end).map_or(true, |v| v["event"] != "end") {
        return Err(bad("the stated bytes are not followed by one end line"));
    }
    Ok(())
}

/// The last line of a journal, null if it is cut or no JSON.
fn last_line(journal: &[u8]) -> Value {
    let last = journal.strip_suffix(b"\n").and_then(|b| b.rsplit(|c| *c == b'\n').next());
    last.and_then(|l| serde_json::from_slice(l).ok()).unwrap_or(Value::Null)
}

/// A journal without the last line of a finished run: whether the engine's own watchdog ended it.
fn timed_out(journal: &[u8]) -> bool {
    let last = last_line(journal);
    last["event"] == "stopped" && last["reason"] == "wall limit"
}

/// A comparison's entry of one graph (`gammaloop-compare-records same-graph`).
fn compared_of(entry: &Value) -> Result<Compared> {
    let first = |k: &str| -> String {
        let all: Vec<&str> = entry[k].as_array().into_iter().flatten().filter_map(Value::as_str).collect();
        format!("{} {k}: {}", all.len(), all.iter().take(3).copied().collect::<Vec<_>>().join("; "))
    };
    Ok(match entry["result"].as_str() {
        Some("equal_bytes") => Compared::Equal,
        Some("equal_by_value") => {
            let mut rules: BTreeMap<&str, usize> = BTreeMap::new();
            for v in entry["by_value"].as_array().into_iter().flatten() {
                *rules.entry(v["rule"].as_str().unwrap_or("?")).or_default() += 1;
            }
            Compared::EqualByValue { detail: format!("values written differently, by rule: {rules:?}") }
        }
        // no other value, which alone stops a run; that a degree, a flag or the text of a final key differs holds the class
        Some("equal_values_other_account") => Compared::OtherAccount { detail: first("account") },
        Some("undecided") => Compared::Undecided { detail: first("undecided") },
        Some("different") => Compared::Different { detail: first("differences") },
        other => return Err(eyre!("the comparison of {}: {other:?}", entry["id"])),
    })
}

/// The last lines of a tool's log, for an error.
fn tail(log: &Path) -> String {
    let text = std::fs::read(log).map(|b| String::from_utf8_lossy(&b).into_owned()).unwrap_or_default();
    let lines: Vec<&str> = text.lines().rev().take(3).collect();
    lines.into_iter().rev().collect::<Vec<_>>().join(" | ").chars().take(600).collect()
}

fn link(from: &Path, to: &Path) -> Result<()> {
    std::fs::hard_link(from, to).wrap_err_with(|| format!("linking {} as {}", from.display(), to.display()))
}

// ------------------------------------------------------------------------------------------ the route

/// GammaLoop as the engine of a packed run.
pub struct MultipletRoute {
    engine: PathBuf,
    compare_tool: PathBuf,
    model: PathBuf,
    settings: PathBuf,
    options: Vec<String>,
    frozen: Value,
    planned: Planned,
    cut: VertexCut,
    scheme: Scheme,
}

impl MultipletRoute {
    /// The route of a run frozen to `frozen`.
    ///
    /// # Errors
    ///
    /// Settings that are not of the direct method by the one declaration rule; a model that is not the frozen one.
    pub fn open(inputs: &BTreeMap<String, PathBuf>, cfg: &PackedConfig, frozen: Value) -> Result<Self> {
        let settings = input(inputs, "settings")?.clone();
        let declared = sealed_direct(&settings, &frozen)
            .ok_or_else(|| no("NotDirect", format!("{} does not declare the direct method", settings.display())))?;
        let s = |k: &str| frozen[k].as_str().unwrap_or("").to_owned();
        let on = |flag: &str| option_of(&cfg.engine_options, flag) == Some("on");
        let planned = Planned {
            order: cfg.order,
            option: declared.option,
            engine_commit: s("engine_commit"),
            index_model: s("index_model_sha256"),
            arithmetic: arithmetic_of(&std::fs::read_to_string(&settings)?)?,
            loop_momentum_rule: on("--loop-momentum-rule"),
            alias_loop_coefficients: on("--alias-loop-coefficients"),
            regularization_sha256: s("regularization_sha256"),
            record_settings: cfg.record_settings.clone(),
        };
        let model = read_bound(input(inputs, "rules")?, &frozen["model_sha256"], "run model")?;
        let scheme = Scheme::from_text(std::str::from_utf8(&model)?).map_err(|e| eyre!("the run's model: {e}"))?;
        Ok(MultipletRoute {
            engine: input(inputs, "engine")?.clone(),
            compare_tool: input(inputs, "compare_tool")?.clone(),
            model: input(inputs, "rules")?.clone(),
            settings,
            options: cfg.engine_options.clone(),
            frozen,
            planned,
            cut: cfg.max_vertex_loop_order,
            scheme,
        })
    }

    fn s(&self, k: &str) -> &str {
        self.frozen[k].as_str().unwrap_or("")
    }
}

impl Route for MultipletRoute {
    fn identity(&self, _p: &PackedPayload) -> Result<BTreeMap<String, String>> {
        let mut out: BTreeMap<String, String> = COMPUTES.iter().map(|k| ((*k).to_owned(), self.s(k).to_owned())).collect();
        out.insert("engine_options".into(), self.options.join(" "));
        out.insert(SWITCHES.into(), self.frozen[ENGINE_SWITCHES].to_string());
        out.insert(MAX_VERTEX_LOOP_ORDER_FIELD.into(), self.frozen[MAX_VERTEX_LOOP_ORDER_FIELD].to_string());
        Ok(out)
    }

    fn environment(&self) -> Result<BTreeMap<String, String>> {
        environment_of(&self.frozen)
    }

    fn command(&self, p: &PackedPayload, job: &Job) -> Result<std::process::Command> {
        let commands = job.dir.join("commands.toml");
        std::fs::write(&commands, command_file(&self.settings, &self.model, &self.options, p.external_space, job.runs)?)?;
        let mut c = std::process::Command::new(&self.engine);
        c.arg("--clean-state").arg("-s").arg(job.dir.join("state")).arg("-n").arg(&commands);
        c.current_dir(job.dir);
        Ok(c)
    }

    fn seal(&self, run: &Run) -> Result<Seal> {
        let journal = match std::fs::read(run.journal()) {
            Ok(b) => b,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Seal::NotBegun),
            Err(e) => return Err(e.into()),
        };
        let finished = match verify_direct_completion(&run.records()) {
            Ok(_) => true,
            Err(CompletionError::DirectRunNotFinished { .. }) => false,
            Err(e) => return Err(eyre!("{}: {e}", gammaloop_renorm::backend::HOST_STAGE)),
        };
        let there = |path: PathBuf| match std::fs::read(path) {
            Ok(b) => Ok(Some(b)),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
            Err(e) => Err(e),
        };
        let records = there(run.records())?.unwrap_or_default();
        if !finished && !stopped_at(&run.records(), &run.id, &journal, &records)? {
            return Ok(Seal::Open { timed_out: timed_out(&journal) });
        }
        // the journal of an ended run has had its last write
        let journal = std::fs::read(run.journal())?;
        declared_direct(&run.records(), &journal)?;
        // a run that stopped states nothing of its receipts
        if finished {
            let receipts = there(run.records().with_file_name(RECEIPTS_FILE))?;
            receipts_as_sealed(&run.id, &journal, receipts.as_deref())?;
        }
        let (state, detail, seconds) = finished_state(&run.id, &journal, &record_in(&run.id, &records)?)?;
        Ok(Seal::Sealed { state, detail, seconds })
    }

    fn check_graph(&self, p: &PackedPayload, graph: &ChunkGraph) -> Result<()> {
        let foreign = |e: String| no("ForeignGraph", format!("class {} chunk {}: {e}", p.class, p.chunk));
        let dot = std::str::from_utf8(&graph.dot).map_err(|e| foreign(format!("graph {}: {e}", graph.id)))?;
        self.cut.check_dot(&graph.id, dot, &self.scheme, self.planned.order as usize, p.ghost_number as i64).map_err(foreign)
    }

    fn planned_settings(&self, p: &PackedPayload) -> Result<BTreeMap<String, String>> {
        Ok(self.planned.settings(p.external_space))
    }

    fn used_settings(&self, record: &[u8], journal: &[u8]) -> Result<BTreeMap<String, String>> {
        settings_stated(&record_in("the run", record)?, journal)
    }

    fn stops_class(&self, record: &[u8]) -> Result<Option<String>> {
        Ok(Flags::of(&record_in("the run", record)?).stop())
    }

    /// As `same-graph` calls two records equal by bytes, whose engine is the same here by the packs' identity.
    fn same_record(&self, a: &[u8], b: &[u8]) -> Result<bool> {
        let without_clock = |records: &[u8]| -> Result<(Value, bool)> {
            let mut r = whole_in("a pack", records)?;
            let clock = r.get_mut("exact_reduction").and_then(Value::as_object_mut).and_then(|e| e.remove("seconds"));
            Ok((r, clock.is_some()))
        };
        Ok(without_clock(a)? == without_clock(b)?)
    }

    fn compare_tool(&self) -> &str {
        self.s("compare_tool_sha256")
    }

    fn compare(&self, pairs: &[Pair], work: &Path) -> Result<(Vec<Compared>, f64)> {
        for (i, p) in pairs.iter().enumerate() {
            for (side, from) in [("reference", &p.reference), ("own", &p.own)] {
                let to = work.join(side).join(format!("{i:03}"));
                std::fs::create_dir_all(&to)?;
                link(from, &to.join("records.jsonl"))?;
                link(&feynkit_renorm::direct_completion::journal_path(from), &to.join(RECORDS_JOURNAL))?;
            }
        }
        let (planned, out, log) = (work.join("planned.txt"), work.join("same_graph.json"), work.join("same_graph.log"));
        std::fs::write(&planned, pairs.iter().map(|p| format!("{}\n", p.id)).collect::<String>())?;
        let text = |p: &Path| p.display().to_string();
        let args: Vec<String> = [
            "same-graph", "--reference", &text(&work.join("reference")), "--own", &text(&work.join("own")), "--planned",
            &text(&planned), "--model", &text(&self.model), "--out", &text(&out), "--tool-commit",
            self.s("compare_tool_commit"),
        ]
        .map(str::to_owned)
        .to_vec();
        let u = run_tool(&[], &self.compare_tool, &args, &log)?;
        if !matches!(u.rc, Some(0 | 1)) {
            return Err(eyre!("same-graph ended with rc {:?}, signal {:?}: {}", u.rc, u.signal, tail(&log)));
        }
        let doc: Value = serde_json::from_slice(&std::fs::read(&out)?).wrap_err("the comparison's document")?;
        // a pair is two runs with a value; two equal refusals would be called equal too
        if doc["not_ok"].as_array().is_none_or(|n| !n.is_empty()) {
            return Err(eyre!("graphs without a value on both sides were compared: {}", doc["not_ok"]));
        }
        let graphs = doc["graphs"].as_array().ok_or_else(|| eyre!("the comparison names no graph"))?;
        let by_id: BTreeMap<&str, &Value> = graphs.iter().filter_map(|g| Some((g["id"].as_str()?, g))).collect();
        let compared = pairs
            .iter()
            .map(|p| compared_of(by_id.get(p.id.as_str()).ok_or_else(|| eyre!("the comparison lacks {}", p.id))?))
            .collect::<Result<_>>()?;
        Ok((compared, u.peak_rss_bytes / (1024.0 * 1024.0)))
    }

    fn check_kit(&self, kit: &Kit) -> Result<()> {
        // every attempt has a new folder: there is nothing to resume, and the journal's first line says so
        let options: Vec<String> = kit.options.iter().filter(|o| *o != "--resume").cloned().collect();
        let mut bad: Vec<String> = [
            ("engine", kit.file("bin/gammaloop")?.to_owned(), self.s("engine_sha256").to_owned()),
            ("model", kit.file(&kit.model)?.to_owned(), self.s("model_sha256").to_owned()),
            ("settings", kit.file(&kit.settings)?.to_owned(), self.s("settings_sha256").to_owned()),
            ("engine options", science_options(&options)?.join(" "), self.options.join(" ")),
        ]
        .into_iter()
        .filter(|(_, kit, run)| kit != run)
        .map(|(what, kit, run)| format!("{what} {kit} (the run's {run})"))
        .collect();
        bad.extend(other_environment(&kit.env, &self.environment()?));
        if bad.is_empty() { Ok(()) } else { Err(no("OtherKit", bad.join("; "))) }
    }

    fn judge(&self, _index: &Index, p: &PackedPayload, pack: &Pack) -> Result<Judged> {
        let at = format!("class {} chunk {}", p.class, p.chunk);
        let planned = self.planned.settings(p.external_space);
        let (mut unclean, mut cleaned, mut clean) = (Vec::new(), 0usize, 0usize);
        let (mut to_prove, mut flagged, mut held) = (BTreeMap::new(), BTreeMap::new(), BTreeMap::new());
        for g in &pack.index.graphs {
            let Some(span) = g.records else { continue };
            let records = pack.span("records", span)?;
            let journal = pack.span("journals", g.journal.ok_or_else(|| eyre!("{at}: graph {} has no journal", g.id))?)?;
            let run = PathBuf::from(format!("{}/{}", pack.index.unit, g.id));
            let stopped = g.state != GraphState::Ok && stopped_at(&run, &g.id, journal, records)?;
            if !stopped {
                verify_direct_journal(&run, journal, records).map_err(|e| no("RunNotSealed", e))?;
            }
            declared_direct(&run, journal)?;
            if !stopped {
                receipts_as_sealed(&g.id, journal, g.receipts.map(|s| pack.span("receipts", s)).transpose()?)?;
            }
            let record = whole_in(&format!("{at}: graph {}", g.id), records)?;
            let (state, detail, _) = finished_state(&g.id, journal, &record)?;
            if state != g.state || (state != GraphState::Ok && detail != g.detail) {
                return Err(no("StateNotTheRecords", format!("{at}: graph {}: {:?}, its record {state:?} {detail}", g.id, g.state)));
            }
            check_engine_build(&record, self.s("engine_commit"), &at)?;
            if state != GraphState::Ok {
                continue;
            }
            admit_raw(&record).map_err(|why| no("NotARawRecord", format!("{at}: {why}")))?;
            if settings_stated(&record, journal)? != planned {
                return Err(eyre!("{STOP_STAGE}: WrongSetting: {at}: graph {} in its pack", g.id));
            }
            let f = Flags::of(&record);
            // the flags of a held graph are explained; that each is there and says yes or no is asked of it as well
            let said = crate::groups_gate::RAW_FLAGS.iter().all(|k| record["checks"][*k].is_boolean());
            if if f.own == Own::Held { !said } else { record_unclean(&record) } {
                unclean.push(g.id.clone());
            }
            let at_element = !f.elements.is_empty() || record["coloured_elements_clean"] == false;
            // groups that explain a flag and are zero for the reader are a question to the second decider, all else is one
            // to the checker
            if !f.unexplained.is_empty() || !f.zero || (at_element && f.groups.is_empty()) {
                to_prove.insert(g.id.clone(), sha256_hex(records));
            }
            // a record of the engine says of all its elements that they are clean, or that they are not
            clean += usize::from(f.clean && record["coloured_elements_clean"] == true);
            if at_element {
                flagged.insert(g.id.clone(), f.elements);
            }
            if !f.groups.is_empty() {
                held.insert(g.id.clone(), Held { record_sha256: sha256_hex(records), own: f.own == Own::Held, zero: f.zero, groups: f.groups });
            }
            cleaned += usize::from(record_cleaned(&record));
            admit_direct_raw(&at, std::slice::from_ref(&g.id), &BTreeMap::from([(g.id.clone(), record)]))?;
        }
        let checks = BTreeMap::from([("no_unclean_record".to_owned(), unclean.is_empty())]);
        let mut record = serde_json::Map::new();
        for (k, v) in [("unclean_graphs", json!(unclean)), ("flagged_elements", json!(flagged)), ("cleaned_records", json!(cleaned))] {
            record.insert(k.to_owned(), v);
        }
        Ok(Judged { checks, record, flagged: to_prove, held, clean })
    }
}

// ------------------------------------------------------------------------------------------ the back-end

/// The factory of the back-end [`NAME`].
pub struct MultipletPackedFactory;

struct MultipletPacked {
    cfg: PackedConfig,
}

impl BackendFactory for MultipletPackedFactory {
    fn name(&self) -> &str {
        NAME
    }

    fn create(&self, config: &toml::Table, _run_dir: &Path) -> Result<Box<dyn Backend>> {
        Ok(Box::new(MultipletPacked { cfg: PackedConfig::of(config)? }))
    }
}

/// Where planning writes the classes of the stages that do not run, with the reasons.
pub fn left_out_path(run_dir: &Path) -> PathBuf {
    run_dir.join("left_out.json")
}

impl Backend for MultipletPacked {
    fn name(&self) -> &str {
        NAME
    }

    fn build_id(&self) -> String {
        format!("gammaloop-renorm-forest/{}/{NAME}", env!("CARGO_PKG_VERSION"))
    }

    fn science(&self) -> Result<toml::Value> {
        Ok(toml::Value::try_from(&self.cfg)?)
    }

    fn phases(&self) -> Result<Vec<PhaseSpec>> {
        Ok(vec![PhaseSpec {
            id: "classes".into(),
            order: self.cfg.order,
            deps: Vec::new(),
            has_units: true,
            plan_inputs: INPUTS.iter().map(|s| (*s).to_owned()).collect(),
            optional_inputs: vec![PART_INPUT.to_owned(), ATTEMPTS_INPUT.to_owned(), AGAIN_INPUT.to_owned()],
        }])
    }

    fn units(&self, ctx: &PlanContext) -> Result<Vec<UnitSpec>> {
        let frozen = freeze(ctx.run_dir, ctx.inputs, &self.cfg)?;
        // refused here, not by the first worker
        MultipletRoute::open(ctx.inputs, &self.cfg, frozen.0.clone())?;
        let (index, chosen) = plan_of(&self.cfg, ctx.inputs, &frozen)?;
        write_atomic(&left_out_path(ctx.run_dir), (serde_json::to_string_pretty(&chosen.left_out)? + "\n").as_bytes())?;
        let plans = chosen
            .run
            .iter()
            .map(|(class, stage)| {
                let e = &index.classes[class];
                let seconds = self.cfg.seconds_of(class);
                let at = STAGE_ORDER.iter().position(|s| s == stage).unwrap_or(STAGE_ORDER.len());
                let plan = ClassPlan {
                    stage: stage.clone(),
                    stratum: format!("{}pt-gh{}", e.legs, e.ghost_number),
                    // the stages in order, in a stage the cheap classes first
                    rank: format!("{at:02}|{:012}|{class}", (e.graphs as f64 * seconds) as u64),
                    seconds_per_graph: seconds,
                    graphs_per_process: self.cfg.graphs_per_process_of(class),
                };
                (class.clone(), plan)
            })
            .collect();
        plan_units(&index, &plans, self.cfg.order, &INPUTS.map(str::to_owned), part_of(ctx.inputs)?.as_deref(), &again_of(ctx.inputs)?)
    }

    fn classes(&self, ctx: &PlanContext) -> Result<Vec<String>> {
        let frozen = freeze(ctx.run_dir, ctx.inputs, &self.cfg)?;
        let all = plan_of(&self.cfg, ctx.inputs, &frozen)?.1.run.into_keys();
        Ok(match part_of(ctx.inputs)? {
            Some(part) => classes_of(&part).into_iter().collect(),
            None => all.collect(),
        })
    }

    fn open_worker(&self, ctx: &WorkerContext) -> Result<Box<dyn UnitEvaluator>> {
        let (frozen, _) = freeze(ctx.run_dir, ctx.inputs, &self.cfg)?;
        let route = MultipletRoute::open(ctx.inputs, &self.cfg, frozen)?;
        let limits = Limits {
            wall_s: ctx.engine_wall_limit_s,
            second_wall_s: ctx.engine_second_wall_limit_s,
            rss_guard_mb: ctx.engine_rss_guard_mb,
        };
        let index = Index::read(input(ctx.inputs, "packed_index")?)?;
        Ok(Box::new(PackedEvaluator::new(ctx.run_dir, index, route, limits)?.with_attempts(ctx.inputs)?))
    }

    fn not_home(&self, inputs: &BTreeMap<String, PathBuf>) -> Result<BTreeMap<String, String>> {
        not_home(inputs, &Index::read(input(inputs, "packed_index")?)?)
    }

    /// The account against the seal and the complete classes with their packs; no class is summed here. A cut (a repair, a
    /// sample) holds no whole class: its seal is its own, and the plan is not compared with it. What its graphs are worth
    /// the gate says, of a repair beside the run they were cut out of.
    fn barrier(&self, ctx: &BarrierContext) -> Result<BarrierOutcome> {
        if part_of(ctx.inputs)?.is_some() {
            return close(ctx, None);
        }
        let index = Index::read(input(ctx.inputs, "packed_index")?)?;
        let left_out = serde_json::from_slice(&std::fs::read(left_out_path(ctx.run_dir))?).wrap_err("left_out.json")?;
        let mut out = close(ctx, Some(&account(&index, &self.cfg.stages.iter().cloned().collect(), &left_out, ctx.sums)?))?;
        out.notes.insert(
            "class_sums".to_owned(),
            "not made here: the contraction and the sums work on the packs of the gate's passed_packs.tsv".into(),
        );
        out.notes.insert(
            "passing".to_owned(),
            format!("not decided here: the gate lets a class pass, with the answers of the checkers {:?}", self.cfg.checkers),
        );
        if let Some([seal, _]) = &index.cut_from {
            out.notes.insert("cut".to_owned(), format!("not whole classes: graphs cut out of the seal {seal}; the plan is not compared with the cut's own"));
        } else {
            let (frozen, plan) = freeze(ctx.run_dir, ctx.inputs, &self.cfg)?;
            let model = read_bound(input(ctx.inputs, "rules")?, &frozen["model_sha256"], "run model")?;
            let lacks = plan_lacks(&self.cfg, &plan, &index, std::str::from_utf8(&model)?)?;
            out.checks.insert("the_plan_is_complete_and_its_classes_are_the_seal_s".to_owned(), lacks.is_empty());
            if !lacks.is_empty() {
                out.notes.insert("the_plan_lacks".to_owned(), format!("{}: {}", lacks.len(), lacks[..lacks.len().min(5)].join("; ")));
            }
        }
        Ok(out)
    }

    fn taken_over(&self) -> Vec<String> {
        [
            "the values in the engine's records: the control sample and the acceptance sample speak for them",
            "seconds and memory",
        ]
        .map(str::to_owned)
        .into()
    }

    fn values_of(&self) -> BTreeMap<String, String> {
        let max = self.cfg.max_vertex_loop_order.max().map_or_else(|| "none".to_owned(), |m| m.to_string());
        let mut of = BTreeMap::from([("order".to_owned(), self.cfg.order.to_string()), (MAX_VERTEX_LOOP_ORDER_FIELD.to_owned(), max)]);
        of.extend(self.cfg.sample.clone().map(|s| ("sample".to_owned(), s)));
        of
    }

    fn judged_by(&self, inputs: &BTreeMap<String, PathBuf>) -> Result<BTreeMap<String, String>> {
        let (_, model, _, _) = model_identity(input(inputs, "rules")?)?;
        Ok(BTreeMap::from([
            ("checkers".to_owned(), json!(self.cfg.checkers).to_string()),
            (COMPARE_TOOL.to_owned(), file_sha256(input(inputs, "compare_tool")?)?),
            ("plan_sha256".to_owned(), file_sha256(input(inputs, "plan")?)?),
            ("record_settings".to_owned(), text_or_json(Some(&json!(self.cfg.record_settings)))),
            ("regularization_sha256".to_owned(), regularization_sha256(&model)?),
        ]))
    }

    fn checkers(&self) -> Vec<String> {
        self.cfg.checkers.clone()
    }

    fn insertion_model(&self, _ctx: &OrderContext) -> Result<()> {
        Err(eyre!("{NAME} makes no insertion model"))
    }

    fn add_values(&self, _a: &str, _b: &str) -> Result<String> {
        Err(eyre!("{NAME} has no rows outside its packs"))
    }

    fn values_equal(&self, _a: &str, _b: &str) -> Result<bool> {
        Err(eyre!("{NAME} has no rows outside its packs"))
    }
}

#[cfg(test)]
mod tests;
