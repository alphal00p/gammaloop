//! The forest back-end of the driver at order 1 (`[backend] name = "forest"`).
//!
//! ```toml
//! [inputs]
//! frozen_model = "inputs/sm_one_family_bmhv_bstar_insertions.json"  # the format-2 model of the order-1 store
//! classes = "inputs/classes.txt"            # only with class_list = "input": one class per line, fields by spaces
//! empty_classes = "inputs/empty_classes.json"  # proofs of the classes without a generated diagram
//! [backend]
//! name = "forest"
//! port_model = "sm_one_family"  # the port's model whose enumeration is the class list ("sm": three families)
//! class_list = "enumeration"    # or "input": the run's `classes` file, checked against the enumeration
//! max_split_gammas = 100000
//! loop_momentum_rule = true
//! predicted_s = 1.0          # per graph, until measured
//! predicted_rss_mb = 2000.0
//! ```
//!
//! - One phase, `o1` (order 1); its plan inputs are `frozen_model` (and
//!   `classes` with `class_list = "input"`): the class list and the model
//!   decide the units.
//! - The class list (the class-list guard, [`run_class_list`]): the port's
//!   enumeration of the fit classes of `port_model`
//!   (`feynkit_renorm::orders::model_fit_classes`, ghost number 0 then 1). A
//!   handed-in list (`class_list = "input"`) is read in its own order but must
//!   equal the enumeration as a set of the port's canonical classes
//!   (`feynkit_renorm::classes::canonical`); else the plan is refused naming
//!   the missing, the extra and the repeated classes.
//! - One unit = one generated graph at component level (`<class>#<position>`, the position of the forest run's
//!   runner); `evaluate` regenerates the unit's class (cached per class in the worker) and runs the forest on the
//!   graph; the unit's record is the runner's record, its rows the canonical keys (`loops` = 1), its checks the
//!   engine's (`engine_clean`, `c12_clean`, `canonical`). A graph the forest refuses is `Refused` (its class has no
//!   sum); a class whose fields have no written particle has no unit.
//! - The barrier writes the records as the forest run's directory (`outputs/forest_run/<class dir>/{graphs.json,
//!   <position>.json}`) and as one bundle file (`outputs/forest_records.json`, the output the driver records with
//!   its sha256): the forest run's readers (`feynkit_renorm::forest_keys::RecordSource`, its fits and models) read
//!   either. Its checks: every class with units has every graph `ok` with clean engine checks (`complete`), and
//!   every class without a unit is a class of the proof file `empty_classes` (`empty_classes_proved`); a class
//!   without a unit and without a proof, or a proof of a class that has units, fails it.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Instant;

use eyre::{Result, WrapErr, eyre};
use gammaloop_renorm::backend::{
    Backend, BackendFactory, BarrierContext, BarrierOutcome, DeltaStore, OrderContext, PhaseSpec,
    PlanContext, Row, UnitEvaluator, UnitFailure, UnitOutcome, UnitSpec, WorkerContext,
};
use serde::{Deserialize, Serialize};
use symbolica::atom::{Atom, AtomCore};

use crate::order1::{self, RouteSettings};

/// The phase of order 1.
pub const PHASE: &str = "o1";

/// Factory of the forest back-end.
pub struct ForestFactory;

impl BackendFactory for ForestFactory {
    fn name(&self) -> &str {
        "forest"
    }
    fn create(&self, config: &toml::Table, _run_dir: &Path) -> Result<Box<dyn Backend>> {
        let cfg: ForestConfig = toml::Value::Table(config.clone())
            .try_into()
            .wrap_err("[backend] of the forest back-end")?;
        if cfg.predicted_s <= 0.0 || cfg.predicted_rss_mb <= 0.0 {
            return Err(eyre!(
                "[backend] predicted_s and predicted_rss_mb must be > 0"
            ));
        }
        let reason = cfg.subset_reason.as_deref().map(str::trim).unwrap_or("");
        match (cfg.class_list, reason.is_empty()) {
            (ClassList::Subset, true) => {
                return Err(eyre!(
                    "[backend] class_list = \"subset\" needs its subset_reason (refused)"
                ));
            }
            (ClassList::Enumeration | ClassList::Input, false) => {
                return Err(eyre!(
                    "[backend] subset_reason is given but class_list is not \"subset\" (refused)"
                ));
            }
            _ => {}
        }
        // the port knows the model (refused here, before any plan)
        feynkit_renorm::spec::Model::builtin(&cfg.port_model)
            .map_err(|e| eyre!("[backend] port_model {:?}: {e}", cfg.port_model))?;
        Ok(Box::new(Forest { cfg }))
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ForestConfig {
    name: String,
    #[serde(default = "default_split")]
    max_split_gammas: usize,
    #[serde(default = "yes")]
    loop_momentum_rule: bool,
    #[serde(default = "one")]
    predicted_s: f64,
    #[serde(default = "rss")]
    predicted_rss_mb: f64,
    /// The port's model (`feynkit_renorm::spec::Model::builtin`) whose
    /// enumeration is the run's class list (required: no default model).
    port_model: String,
    #[serde(default)]
    class_list: ClassList,
    /// Why a run reads a subset (required with `class_list = "subset"`).
    #[serde(default)]
    subset_reason: Option<String>,
}

/// Where the class list of a run comes from.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
enum ClassList {
    /// The port's enumeration of the model's fit classes.
    #[default]
    Enumeration,
    /// The run input `classes`, checked against the enumeration.
    Input,
    /// The run input `classes` as a named subset (`subset_reason`): recorded
    /// as such and never closes an order.
    Subset,
}

fn default_split() -> usize {
    100_000
}
fn yes() -> bool {
    true
}
fn one() -> f64 {
    1.0
}
fn rss() -> f64 {
    2000.0
}

struct Forest {
    cfg: ForestConfig,
}

impl Forest {
    /// The run's class list through the guard ([`run_class_list`]).
    fn class_list(&self, ctx: &PlanContext) -> Result<Vec<Vec<String>>> {
        match self.cfg.class_list {
            ClassList::Enumeration => run_class_list(&self.cfg.port_model, None),
            ClassList::Input => {
                let given = read_classes(input(ctx.inputs, "classes")?)?;
                run_class_list(&self.cfg.port_model, Some(&given))
            }
            ClassList::Subset => read_classes(input(ctx.inputs, "classes")?),
        }
    }

    /// The port's record of the class selection: `None` for the enumeration,
    /// else `subset of <n> classes: <reason>`
    /// (`feynkit_renorm::orders::ClassSelection::record`).
    fn selection_record(&self, ctx_inputs: &BTreeMap<String, PathBuf>) -> Result<Option<String>> {
        use feynkit_renorm::orders::ClassSelection;
        Ok(match self.cfg.class_list {
            ClassList::Enumeration | ClassList::Input => ClassSelection::Enumeration.record(),
            ClassList::Subset => ClassSelection::subset(
                &read_classes(input(ctx_inputs, "classes")?)?,
                self.cfg.subset_reason.as_deref().unwrap_or(""),
            )
            .record(),
        })
    }

    fn route(&self) -> RouteSettings {
        RouteSettings {
            max_split_gammas: self.cfg.max_split_gammas,
            loop_momentum_rule: self.cfg.loop_momentum_rule,
        }
    }
}

/// The class list of a run (the class-list guard): the port's enumeration of
/// the fit classes of the model `port_model` (ghost number 0, then 1:
/// `feynkit_renorm::orders::model_fit_classes`), or the handed-in list
/// `given` in its own order when it equals the enumeration as a set of the
/// port's canonical classes (`feynkit_renorm::classes::canonical`). A
/// handed-in list that differs is refused naming the missing, the extra and
/// the repeated classes.
///
/// # Errors
///
/// An unknown model; the port's enumeration; a list that differs.
pub fn run_class_list(port_model: &str, given: Option<&[Vec<String>]>) -> Result<Vec<Vec<String>>> {
    use feynkit_renorm::{classes::canonical, orders::model_fit_classes, spec::Model};
    let model = Model::builtin(port_model).map_err(|e| eyre!("port_model {port_model:?}: {e}"))?;
    let mut want = Vec::new();
    for ghost in [0, 1] {
        want.extend(model_fit_classes(&model, ghost).map_err(|e| {
            eyre!("the port's enumeration of {port_model} (ghost number {ghost}): {e}")
        })?);
    }
    let Some(given) = given else {
        return Ok(want);
    };
    let name = |c: &Vec<String>| c.join(" ");
    let want_set: BTreeSet<Vec<String>> = want.iter().cloned().collect();
    let mut have: BTreeSet<Vec<String>> = BTreeSet::new();
    let mut repeated = Vec::new();
    for c in given {
        if !have.insert(canonical(&model, c)) {
            repeated.push(c.join(" "));
        }
    }
    let missing: Vec<String> = want_set.difference(&have).map(name).collect();
    let extra: Vec<String> = have.difference(&want_set).map(name).collect();
    if !missing.is_empty() || !extra.is_empty() || !repeated.is_empty() {
        return Err(eyre!(
            "the class list handed to the run differs from the enumeration of {port_model} ({} classes): missing [{}], extra [{}], repeated [{}] (refused)",
            want_set.len(),
            missing.join("; "),
            extra.join("; "),
            repeated.join("; ")
        ));
    }
    Ok(given.to_vec())
}

/// The classes of a class-list file (one per line, fields by spaces; `#`
/// comments). An empty list is refused.
pub fn read_classes(path: &Path) -> Result<Vec<Vec<String>>> {
    let text =
        std::fs::read_to_string(path).wrap_err_with(|| format!("reading {}", path.display()))?;
    let classes: Vec<Vec<String>> = text
        .lines()
        .map(|l| l.trim())
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| l.split_whitespace().map(str::to_owned).collect())
        .collect();
    if classes.is_empty() {
        return Err(eyre!("{}: no class", path.display()));
    }
    Ok(classes)
}

fn input<'a>(inputs: &'a BTreeMap<String, PathBuf>, name: &str) -> Result<&'a PathBuf> {
    inputs
        .get(name)
        .ok_or_else(|| eyre!("the forest back-end needs the run input {name:?}"))
}

/// What a unit carries to its worker.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
struct Payload {
    fields: Vec<String>,
    position: usize,
    tuple: Vec<String>,
    index: usize,
    name: String,
    /// The class's `graphs.json` (on the class's first unit only).
    #[serde(default, skip_serializing_if = "serde_json::Value::is_null")]
    listing: serde_json::Value,
}

fn initialise() -> Result<()> {
    gammalooprs::initialisation::initialise().map_err(|e| eyre!("initialising GammaLoop: {e}"))
}

/// Runs `f`, turning a panic of the route into a named error.
fn guarded<T>(what: &str, f: impl FnOnce() -> T) -> Result<T> {
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).map_err(|p| {
        let text = p
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| p.downcast_ref::<&str>().map(|s| (*s).to_owned()))
            .unwrap_or_default();
        eyre!("{what}: {text}")
    })
}

pub(crate) fn parse_atom(text: &str) -> Result<Atom> {
    Atom::parse(text, "gammalooprs", Default::default())
        .map_err(|e| eyre!("not a value: {text:.80}: {e}"))
}

impl Backend for Forest {
    fn name(&self) -> &str {
        "forest"
    }

    /// The forest back-end's science: EVERY member of its typed table, each read by the factory or the evaluation:
    /// name; max_split_gammas and loop_momentum_rule (the forest's route); predicted_s and predicted_rss_mb (sealed
    /// estimates of the plan); port_model (the model whose enumeration is the class list); class_list (where the
    /// class list comes from); subset_reason (the sealed reason of a subset). Defaults are written.
    fn science(&self) -> Result<toml::Value> {
        Ok(toml::Value::try_from(&self.cfg)?)
    }

    fn build_id(&self) -> String {
        format!(
            "gammaloop-renorm-forest/{}/order1",
            env!("CARGO_PKG_VERSION")
        )
    }

    fn phases(&self) -> Result<Vec<PhaseSpec>> {
        Ok(vec![PhaseSpec {
            id: PHASE.into(),
            order: 1,
            deps: vec![],
            has_units: true,
            plan_inputs: match self.cfg.class_list {
                ClassList::Enumeration => vec!["frozen_model".into()],
                ClassList::Input | ClassList::Subset => {
                    vec!["frozen_model".into(), "classes".into()]
                }
            },
            optional_inputs: vec![],
        }])
    }

    fn classes(&self, ctx: &PlanContext) -> Result<Vec<String>> {
        Ok(self.class_list(ctx)?.iter().map(|c| c.join(" ")).collect())
    }

    fn units(&self, ctx: &PlanContext) -> Result<Vec<UnitSpec>> {
        initialise()?;
        let text = std::fs::read_to_string(input(ctx.inputs, "frozen_model")?)?;
        let written = guarded("reading the model's reverse map", || order1::written(&text))?;
        let model = order1::model(&text)?;
        let mut out = Vec::new();
        for fields in self.class_list(ctx)? {
            let t0 = Instant::now();
            let (graphs, no_particle) = guarded(&format!("generating {fields:?}"), || {
                order1::class_graphs(&written, &model, &fields)
            })?;
            let listing = guarded("listing", || {
                order1::listing(
                    &written,
                    &model,
                    &fields,
                    &graphs,
                    &no_particle,
                    t0.elapsed().as_secs_f64(),
                )
            })?;
            let class = fields.join(" ");
            for (position, g) in graphs.iter().enumerate() {
                let payload = Payload {
                    fields: fields.clone(),
                    position,
                    tuple: g.tuple.clone(),
                    index: g.index,
                    name: g.diagram.name().to_string(),
                    listing: if position == 0 {
                        listing.clone()
                    } else {
                        serde_json::Value::Null
                    },
                };
                out.push(UnitSpec {
                    id: format!("{class}#{position:05}"),
                    class: class.clone(),
                    stratum: format!("L1.legs{}.gh{}", fields.len(), g.ghost),
                    loops: 1,
                    sort_key: format!("{:05}", position),
                    predicted_s: self.cfg.predicted_s,
                    predicted_rss_mb: self.cfg.predicted_rss_mb,
                    sample: false,
                    last: false,
                    inputs: vec!["frozen_model".into()],
                    payload: serde_json::to_value(&payload)?,
                    // one number for every graph: the driver's measurements replace it
                    assumed: true,
                    alone: false,
                    rss_ceiling_mb: None,
                    schedule: None,
                    after: Vec::new(),
                    start_check: None,
                });
            }
        }
        Ok(out)
    }

    fn open_worker(&self, ctx: &WorkerContext) -> Result<Box<dyn UnitEvaluator>> {
        initialise()?;
        let text = std::fs::read_to_string(input(ctx.inputs, "frozen_model")?)?;
        let written = guarded("reading the model's reverse map", || order1::written(&text))?;
        let model = order1::model(&text)?;
        let settings = order1::bmhv(self.route());
        let ratio = guarded("the loop ratio", || order1::loop_ratio(&settings.vakint))?
            .to_canonical_string();
        Ok(Box::new(ForestWorker {
            written,
            model,
            settings,
            route: self.route(),
            ratio,
            class: Mutex::new(None),
        }))
    }

    fn barrier(&self, ctx: &BarrierContext) -> Result<BarrierOutcome> {
        let layout = gammaloop_renorm::config::Layout::new(ctx.run_dir);
        let manifest = gammaloop_renorm::manifest::Manifest::read(&layout.manifest(&ctx.phase.id))?;
        // The forest run's directory, written as it is read (memory independent of the number of
        // records); the bundle file is streamed from it at the end
        let run = ctx.out_dir.join("forest_run");
        let mut with_units = std::collections::BTreeSet::new();
        for chunk in &manifest.chunks {
            for u in &chunk.units {
                let p: Payload = serde_json::from_value(u.payload.clone())?;
                with_units.insert(u.class.clone());
                if !p.listing.is_null() {
                    gammaloop_renorm::fsutil::write_atomic(
                        &run.join(p.fields.join("_")).join("graphs.json"),
                        serde_json::to_string_pretty(&p.listing)?.as_bytes(),
                    )?;
                }
            }
        }
        // the classes without a unit: their (empty) graph lists, as the runner writes them
        let missing: Vec<Vec<String>> = manifest
            .header
            .classes
            .iter()
            .filter(|c| !with_units.contains(*c))
            .map(|c| c.split_whitespace().map(str::to_owned).collect())
            .collect();
        if !missing.is_empty() {
            initialise()?;
            let text = std::fs::read_to_string(input(ctx.inputs, "frozen_model")?)?;
            let written = guarded("reading the model's reverse map", || order1::written(&text))?;
            let model = order1::model(&text)?;
            for fields in missing {
                let t0 = Instant::now();
                let (graphs, no_particle) = guarded(&format!("generating {fields:?}"), || {
                    order1::class_graphs(&written, &model, &fields)
                })?;
                if !graphs.is_empty() {
                    return Err(eyre!(
                        "class {fields:?} has graphs now but no unit in the plan: the plan is stale"
                    ));
                }
                let listing = guarded("listing", || {
                    order1::listing(
                        &written,
                        &model,
                        &fields,
                        &graphs,
                        &no_particle,
                        t0.elapsed().as_secs_f64(),
                    )
                })?;
                gammaloop_renorm::fsutil::write_atomic(
                    &run.join(fields.join("_")).join("graphs.json"),
                    serde_json::to_string_pretty(&listing)?.as_bytes(),
                )?;
            }
        }
        let (unclean, duplicates) = gather_records(ctx.result_files, &run)?;
        // the bundle file, streamed from the run directory (before the model file is copied in)
        let bundle_path = ctx.out_dir.join("forest_records.json");
        write_bundle(&run, &bundle_path)?;
        // the model file the graphs were generated from, as in the runner's directories
        std::fs::copy(input(ctx.inputs, "frozen_model")?, run.join("model.json"))?;
        let mut out = BarrierOutcome::default();
        out.outputs
            .insert(format!("{}.forest_records", ctx.phase.id), bundle_path);
        // the classes without units against the proofs
        let proofs: serde_json::Value =
            gammaloop_renorm::fsutil::read_json(input(ctx.inputs, "empty_classes")?)?;
        let proved: BTreeMap<String, String> = proof_map(&proofs)?;
        let (checks, notes) = class_checks(&ctx.sums.incomplete, &with_units, &unclean, &proved);
        out.checks.extend(checks);
        out.notes.extend(notes);
        out.notes.insert(
            "records delivered twice with the same content (kept once)".into(),
            duplicates.to_string(),
        );
        out.notes.insert(
            "class list".into(),
            self.selection_record(ctx.inputs)?.unwrap_or_else(|| {
                format!(
                    "the enumeration of {} (the class-list guard)",
                    self.cfg.port_model
                )
            }),
        );
        Ok(out)
    }

    fn insertion_model(&self, ctx: &OrderContext) -> Result<()> {
        if self.cfg.class_list == ClassList::Subset {
            return Err(eyre!(
                "a run of a subset of the classes never closes an order ({}): no insertion model (refused)",
                self.selection_record(ctx.inputs)?.unwrap_or_default()
            ));
        }
        Err(eyre!(
            "the forest back-end of part 2 stops at the barrier of order 1 (the insertion model of order 2 is not written here)"
        ))
    }

    fn add_values(&self, a: &str, b: &str) -> Result<String> {
        Ok((parse_atom(a)? + parse_atom(b)?)
            .expand()
            .to_canonical_string())
    }

    /// Equal as values, or equal up to the renaming of summed labels per
    /// term: the port's one comparison (`summed_labels::equal`).
    fn values_equal(&self, a: &str, b: &str) -> Result<bool> {
        let (x, y) = (parse_atom(a)?, parse_atom(b)?);
        if (&x - &y).expand().is_zero() {
            return Ok(true);
        }
        feynkit_renorm::summed_labels::equal(&x, &y)
            .map_err(|e| eyre!("comparing two values by their summed labels: {e}"))
    }

    /// Two deliveries of one graph: equal outcomes kind, equal check flags,
    /// equal rows by value and the same record by content ([`same_record`]).
    fn same_delivery(&self, a: &UnitOutcome, b: &UnitOutcome) -> Result<bool> {
        match (a, b) {
            (
                UnitOutcome::Values {
                    rows: ra,
                    checks: ca,
                    record: xa,
                },
                UnitOutcome::Values {
                    rows: rb,
                    checks: cb,
                    record: xb,
                },
            ) => {
                if ca != cb || ra.len() != rb.len() {
                    return Ok(false);
                }
                for (p, q) in ra.iter().zip(rb) {
                    if (p.key, p.loops, &p.channel, &p.invariant, &p.coupling)
                        != (q.key, q.loops, &q.channel, &q.invariant, &q.coupling)
                        || !self.values_equal(&p.value, &q.value)?
                    {
                        return Ok(false);
                    }
                }
                same_record(xa, xb)
            }
        }
    }
}

/// Whether two records of one graph (two processes, two hosts) are the same
/// result: every field equal except what depends on the process or the clock
/// (timings `*_seconds`, the raw keys, the key form and a canonicalisation
/// error: a process may fall back to the raw form), the engine's flags
/// compared by their `clean` verdict, and the keys by value or through the
/// port's form of summed labels (`summed_labels::equal`).
pub fn same_record(a: &serde_json::Value, b: &serde_json::Value) -> Result<bool> {
    let (Some(a), Some(b)) = (a.as_object(), b.as_object()) else {
        return Ok(a == b);
    };
    let skip = |k: &str| {
        k.ends_with("_seconds")
            || matches!(
                k,
                "raw_keys"
                    | "key_form"
                    | "canonical_error"
                    | "keys"
                    | "engine_checks"
                    | "engine_c12"
            )
    };
    let names: BTreeSet<&String> = a.keys().chain(b.keys()).collect();
    for k in names {
        if !skip(k) && a.get(k) != b.get(k) {
            return Ok(false);
        }
    }
    for flag in ["engine_checks", "engine_c12"] {
        if a.get(flag).map(|f| &f["clean"]) != b.get(flag).map(|f| &f["clean"]) {
            return Ok(false);
        }
    }
    let empty = serde_json::Map::new();
    let (ka, kb) = (
        a.get("keys").and_then(|k| k.as_object()).unwrap_or(&empty),
        b.get("keys").and_then(|k| k.as_object()).unwrap_or(&empty),
    );
    let keys: BTreeSet<&String> = ka.keys().chain(kb.keys()).collect();
    for k in keys {
        let text = |m: &serde_json::Map<String, serde_json::Value>| {
            m.get(k).and_then(|v| v.as_str()).unwrap_or("0").to_owned()
        };
        let (x, y) = (parse_atom(&text(ka))?, parse_atom(&text(kb))?);
        if !(&x - &y).expand().is_zero()
            && !feynkit_renorm::summed_labels::equal(&x, &y)
                .map_err(|e| eyre!("key {k}: comparing by summed labels: {e}"))?
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The bundle file of a run directory: `{class directory: {file: text}}`, keys
/// in order, exactly as `serde_json::to_string` of that map writes it, but
/// streamed file by file (one record in memory at a time).
fn write_bundle(run: &std::path::Path, out: &std::path::Path) -> Result<()> {
    use std::io::Write;
    let tmp = out.with_extension(format!("json.{}.tmp", std::process::id()));
    let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp)?);
    let sorted = |p: &std::path::Path, dirs: bool| -> Result<Vec<String>> {
        let mut v: Vec<String> = std::fs::read_dir(p)?
            .flatten()
            .filter(|e| e.file_type().is_ok_and(|t| t.is_dir() == dirs))
            .map(|e| e.file_name().to_string_lossy().into_owned())
            .collect();
        v.sort();
        Ok(v)
    };
    w.write_all(b"{")?;
    for (i, dir) in sorted(run, true)?.iter().enumerate() {
        if i > 0 {
            w.write_all(b",")?;
        }
        write!(w, "{}:{{", serde_json::to_string(dir)?)?;
        for (j, name) in sorted(&run.join(dir), false)?.iter().enumerate() {
            if j > 0 {
                w.write_all(b",")?;
            }
            let text = std::fs::read_to_string(run.join(dir).join(name))?;
            write!(
                w,
                "{}:{}",
                serde_json::to_string(name)?,
                serde_json::to_string(&text)?
            )?;
        }
        w.write_all(b"}")?;
    }
    w.write_all(b"}")?;
    w.flush()?;
    drop(w);
    std::fs::rename(&tmp, out)?;
    Ok(())
}

/// The per-graph records of the phase's result files, written into the run
/// directory `run` (`<class directory>/<position>.json`) as they are read;
/// returns the units whose checks
/// are not all clean, by class.
///
/// A graph is counted once. A second delivery of a position is compared
/// with the first by content hash: equal, kept once and counted (the second
/// value of the result); different, refused by name with both hashes. A
/// graph is identified by its component tuple, its index among that tuple's
/// diagrams and its diagram name, not by its position: the same graph under
/// a second position is refused by name (it would be summed twice).
fn gather_records(
    files: &[std::path::PathBuf],
    run: &std::path::Path,
) -> Result<(BTreeMap<String, Vec<String>>, usize)> {
    let mut unclean: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut duplicates = 0usize;
    // (class directory, file) -> sha256 of the delivered outcome
    // (class directory, file) -> sha256 and checks of the first delivery
    let mut delivered: BTreeMap<(String, String), (String, BTreeMap<String, bool>)> =
        BTreeMap::new();
    // class directory -> graph identity -> its position
    let mut seen: BTreeMap<String, BTreeMap<String, u64>> = BTreeMap::new();
    for f in files {
        let file = gammaloop_renorm::chunkfile::read_result(f, None)
            .map_err(|e| eyre!("{}: {e:?}", f.display()))?;
        for r in file.units {
            let UnitOutcome::Values { record, checks, .. } = &r.outcome;
            let fields: Vec<String> = record["fields"]
                .as_array()
                .ok_or_else(|| eyre!("{}: a record without fields", r.unit))?
                .iter()
                .filter_map(|x| x.as_str().map(str::to_owned))
                .collect();
            let position = record["position"]
                .as_u64()
                .ok_or_else(|| eyre!("{}: a record without position", r.unit))?;
            let dir = fields.join("_");
            let name = format!("{position:05}.json");
            let text = serde_json::to_string_pretty(record)?;
            // the whole outcome (record, checks, rows) is compared, not the record alone
            let digest =
                gammaloop_renorm::fsutil::sha256_hex(serde_json::to_string(&r.outcome)?.as_bytes());
            if let Some((a, first_checks)) = delivered.get(&(dir.clone(), name.clone())) {
                let b = &digest;
                // other bytes: the same result by content (the first record read back from
                // the run directory), else refused
                if a != b {
                    let first: serde_json::Value =
                        gammaloop_renorm::fsutil::read_json(&run.join(&dir).join(&name))?;
                    if first_checks != checks || !same_record(&first, record)? {
                        return Err(eyre!(
                            "class {} graph {position} ({}) delivered twice with different results (compared on their content; sha256 {a} and {b}): refused",
                            fields.join(" "),
                            r.unit
                        ));
                    }
                }
                duplicates += 1;
                continue;
            }
            if !(record["particles"].is_array()
                && record["index"].is_u64()
                && record["name"].is_string())
            {
                return Err(eyre!(
                    "{}: a record without its graph identity (particles, index, name)",
                    r.unit
                ));
            }
            let identity =
                serde_json::json!([record["particles"], record["index"], record["name"]])
                    .to_string();
            if let Some(other) = seen
                .entry(dir.clone())
                .or_default()
                .insert(identity.clone(), position)
            {
                return Err(eyre!(
                    "class {}: the same graph {identity} at positions {other} and {position}: refused (it would be summed twice)",
                    fields.join(" ")
                ));
            }
            if checks.values().any(|v| !v) {
                unclean
                    .entry(fields.join(" "))
                    .or_default()
                    .push(r.unit.clone());
            }
            delivered.insert((dir.clone(), name.clone()), (digest, checks.clone()));
            gammaloop_renorm::fsutil::write_atomic(&run.join(&dir).join(&name), text.as_bytes())?;
        }
    }
    Ok((unclean, duplicates))
}

/// The barrier's verdicts on the classes: `complete` (every class with units
/// has a sum and clean records) and `empty_classes_proved` (every class
/// without a unit has an accepted proof, and no proof names a class with
/// units), with the proofs and the failures as notes.
fn class_checks(
    incomplete: &BTreeMap<String, Vec<String>>,
    with_units: &BTreeSet<String>,
    unclean: &BTreeMap<String, Vec<String>>,
    proved: &BTreeMap<String, String>,
) -> (BTreeMap<String, bool>, BTreeMap<String, String>) {
    let mut out = BarrierOutcome::default();
    let mut unproved = Vec::new();
    for (class, reasons) in incomplete {
        if with_units.contains(class) {
            continue;
        }
        let mut key: Vec<String> = class.split_whitespace().map(str::to_owned).collect();
        key.sort();
        match proved.get(&key.join(" ")) {
            Some(proof) => {
                out.notes
                    .insert(format!("empty class {class}"), proof.clone());
            }
            None => unproved.push(format!("{class}: {}", reasons.join("; "))),
        }
    }
    let proof_with_units: Vec<&String> = proved
        .keys()
        .filter(|k| {
            with_units.iter().any(|c| {
                let mut f: Vec<&str> = c.split_whitespace().collect();
                f.sort();
                f.join(" ") == **k
            })
        })
        .collect();
    let incomplete_with_units: Vec<&String> = incomplete
        .keys()
        .filter(|c| with_units.contains(*c))
        .collect();
    out.checks.insert(
        "complete".into(),
        incomplete_with_units.is_empty() && unclean.is_empty(),
    );
    out.checks.insert(
        "empty_classes_proved".into(),
        unproved.is_empty() && proof_with_units.is_empty(),
    );
    if !incomplete_with_units.is_empty() {
        out.notes.insert(
            "classes with units but without a sum".into(),
            format!("{incomplete_with_units:?}"),
        );
    }
    if !unproved.is_empty() || !proof_with_units.is_empty() {
        out.notes.insert(
            "classes without a unit and without a proof, or proofs of classes with units".into(),
            format!("{unproved:?} {proof_with_units:?}"),
        );
    }
    (out.checks, out.notes)
}

/// A proof file of empty classes: a list of `{"fields": [...], "proof": "...",
/// "accepted": true}`. Returns: class (sorted fields, space separated) -> proof
/// text. Field names contain `_`, so the class is read from `fields` only; an
/// entry without fields, or an accepted one without a proof text, is refused;
/// an entry without `accepted: true` does not count.
fn proof_map(v: &serde_json::Value) -> Result<BTreeMap<String, String>> {
    let entries = v
        .as_array()
        .ok_or_else(|| eyre!("empty_classes: not a list of proofs"))?;
    let mut out = BTreeMap::new();
    for e in entries {
        let mut fields: Vec<String> = e["fields"]
            .as_array()
            .ok_or_else(|| eyre!("empty_classes: an entry without fields: {e}"))?
            .iter()
            .map(|x| {
                x.as_str()
                    .map(str::to_owned)
                    .ok_or_else(|| eyre!("empty_classes: field {x}"))
            })
            .collect::<Result<_>>()?;
        if fields.is_empty() {
            return Err(eyre!("empty_classes: an entry with no field"));
        }
        // a proof counts only when it says so: `accepted: true` (fail closed)
        if e.get("accepted") != Some(&serde_json::Value::Bool(true)) {
            continue;
        }
        let proof = e["proof"].as_str().unwrap_or_default().trim().to_owned();
        if proof.is_empty() {
            return Err(eyre!(
                "empty_classes: class {fields:?} without a proof text"
            ));
        }
        fields.sort();
        out.insert(fields.join(" "), proof);
    }
    Ok(out)
}

struct ForestWorker {
    written: order1::Written,
    model: gammalooprs::model::Model,
    settings: gammalooprs::uv::UVgenerationSettings,
    route: RouteSettings,
    ratio: String,
    /// The graphs of the last class (chunks hold units of one class).
    class: Mutex<Option<(Vec<String>, Vec<order1::ClassGraph>)>>,
}

impl ForestWorker {
    fn run(&self, unit: &UnitSpec) -> Result<UnitOutcome> {
        let p: Payload = serde_json::from_value(unit.payload.clone())?;
        let mut cache = self
            .class
            .lock()
            .map_err(|_| eyre!("class cache poisoned"))?;
        if cache.as_ref().is_none_or(|(f, _)| *f != p.fields) {
            let (graphs, _) = guarded(&format!("generating {:?}", p.fields), || {
                order1::class_graphs(&self.written, &self.model, &p.fields)
            })?;
            *cache = Some((p.fields.clone(), graphs));
        }
        let (_, graphs) = cache.as_ref().expect("cached");
        let g = graphs.get(p.position).ok_or_else(|| {
            eyre!(
                "{}: no graph at position {} after generation",
                unit.id,
                p.position
            )
        })?;
        // the plan's graph and the worker's: the same tuple and diagram
        if g.tuple != p.tuple || g.index != p.index || g.diagram.name() != p.name {
            return Err(eyre!(
                "{}: the worker's generation gives another graph at position {} ({:?} #{} {} against {:?} #{} {})",
                unit.id,
                p.position,
                g.tuple,
                g.index,
                g.diagram.name(),
                p.tuple,
                p.index,
                p.name
            ));
        }
        let record = guarded(&format!("{} through the forest", unit.id), || {
            order1::evaluate_graph(
                &self.written,
                &self.model,
                &self.settings,
                self.route,
                &self.ratio,
                &p.fields,
                p.position,
                g,
            )
        })??;
        if record["status"] != "ok" {
            // a failure, never a result: the record's status and text as observed
            return Err(eyre!(
                "the forest's record of the graph: status {}: {}",
                record["status"],
                record["error"].as_str().unwrap_or("")
            ));
        }
        let mut rows = Vec::new();
        if let Some(keys) = record["keys"].as_object() {
            for (rk, v) in keys {
                let (r, k) = rk
                    .split_once(',')
                    .ok_or_else(|| eyre!("{}: key {rk}", unit.id))?;
                rows.push(Row {
                    key: (r.trim().parse()?, k.trim().parse()?),
                    loops: 1,
                    channel: String::new(),
                    invariant: String::new(),
                    coupling: String::new(),
                    value: v.as_str().unwrap_or_default().to_owned(),
                });
            }
        }
        let mut checks = BTreeMap::new();
        checks.insert(
            "engine_clean".to_owned(),
            record["engine_checks"]["clean"].as_bool() == Some(true),
        );
        checks.insert(
            "c12_clean".to_owned(),
            record["engine_c12"]["clean"].as_bool() == Some(true),
        );
        // records version 2: keys in the port's canonical form of summed labels
        checks.insert(
            "canonical".to_owned(),
            record["key_form"] == feynkit_renorm::summed_labels::KEY_FORM,
        );
        Ok(UnitOutcome::Values {
            rows,
            checks,
            record,
        })
    }
}

impl UnitEvaluator for ForestWorker {
    fn evaluate(
        &mut self,
        unit: &UnitSpec,
        _store: &mut dyn DeltaStore,
    ) -> std::result::Result<UnitOutcome, UnitFailure> {
        // every `Err` (a refusal of the forest, a generation, a panic caught, a file) is a failure
        self.run(unit)
            .map_err(|e| UnitFailure::new("forest", format!("{e:#}")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // the class-list guard: the run's class list is the port's enumeration
    // (85 + 171 = 256 fit classes for one and for three families); a
    // handed-in list equal to it as a set of canonical classes is read in its
    // own order; one that differs is refused naming the missing, the extra
    // and the repeated classes
    #[test]
    fn a_run_reads_the_ports_enumeration_and_refuses_another_list_by_name() {
        use feynkit_renorm::{orders::model_fit_classes, spec::Model};
        for name in ["sm_one_family", "sm"] {
            let m = Model::builtin(name).unwrap();
            let want: Vec<Vec<String>> = [0, 1]
                .iter()
                .flat_map(|g| model_fit_classes(&m, *g).unwrap())
                .collect();
            assert_eq!(want.len(), 256, "{name}");
            assert_eq!(run_class_list(name, None).unwrap(), want, "{name}");
        }
        let want = run_class_list("sm_one_family", None).unwrap();
        // the same set in another order, the fields of a class in another order
        let mut given = want.clone();
        given.reverse();
        given[0].reverse();
        assert_eq!(
            run_class_list("sm_one_family", Some(&given)).unwrap(),
            given
        );
        let refused = |g: &[Vec<String>]| {
            run_class_list("sm_one_family", Some(g))
                .unwrap_err()
                .to_string()
        };
        let mut removed = want.clone();
        let gone = removed.remove(7).join(" ");
        let e = refused(&removed);
        assert!(e.contains(&format!("missing [{gone}]")), "{e}");
        assert!(e.contains("extra []") && e.contains("(refused)"), "{e}");
        let mut added = want.clone();
        added.push(vec!["B".into(); 7]);
        let e = refused(&added);
        assert!(
            e.contains("missing []") && e.contains("extra [B B B B B B B]"),
            "{e}"
        );
        let mut twice = want.clone();
        twice.push(want[3].clone());
        let e = refused(&twice);
        assert!(
            e.contains(&format!("repeated [{}]", want[3].join(" "))),
            "{e}"
        );
        let e = run_class_list("no_such_model", None)
            .unwrap_err()
            .to_string();
        assert!(e.contains("no_such_model"), "{e}");
    }

    // the class list of the configuration: the enumeration reads no class
    // file; "input" and "subset" read the run input `classes`; a subset needs
    // its reason, carries the port's record and never closes an order; the
    // model is required and must be one the port knows
    #[test]
    fn a_subset_needs_its_reason_and_never_closes_an_order() {
        let make = |extra: &str| {
            let t: toml::Table = toml::from_str(&format!("name = \"forest\"\n{extra}")).unwrap();
            ForestFactory.create(&t, Path::new("/nonexistent"))
        };
        let err = |extra: &str| format!("{:?}", make(extra).err().unwrap());
        assert!(err("").contains("port_model"));
        assert!(err("port_model = \"no_such_model\"").contains("no_such_model"));
        assert!(err("port_model = \"sm\"\nclass_list = \"subset\"").contains("subset_reason"));
        assert!(
            err("port_model = \"sm\"\nclass_list = \"subset\"\nsubset_reason = \" \"")
                .contains("subset_reason")
        );
        assert!(
            err("port_model = \"sm\"\nclass_list = \"input\"\nsubset_reason = \"why\"")
                .contains("not \"subset\"")
        );
        let plan_inputs = |b: &dyn Backend| b.phases().unwrap()[0].plan_inputs.clone();
        let e = make("port_model = \"sm_one_family\"").unwrap();
        assert_eq!(plan_inputs(e.as_ref()), vec!["frozen_model".to_owned()]);
        let i = make("port_model = \"sm_one_family\"\nclass_list = \"input\"").unwrap();
        assert_eq!(plan_inputs(i.as_ref()), ["frozen_model", "classes"]);
        let s = make(
            "port_model = \"sm_one_family\"\nclass_list = \"subset\"\nsubset_reason = \"a test\"",
        )
        .unwrap();
        assert_eq!(plan_inputs(s.as_ref()), ["frozen_model", "classes"]);
        let dir = tempfile::tempdir().unwrap();
        let classes = dir.path().join("classes.txt");
        std::fs::write(&classes, "B B\nB gh_B\n").unwrap();
        let inputs: BTreeMap<String, PathBuf> = [("classes".to_owned(), classes)].into();
        let ctx = OrderContext {
            run_dir: dir.path(),
            order: 1,
            inputs: &inputs,
            out: &dir.path().join("model.json"),
        };
        let e = s.insertion_model(&ctx).unwrap_err().to_string();
        assert!(
            e.contains("never closes an order") && e.contains("subset of 2 classes: a test"),
            "{e}"
        );
    }

    // a record with a check that is not clean is counted as unclean
    #[test]
    fn records_with_a_failed_check_are_unclean() {
        use gammaloop_renorm::chunkfile::{RESULT_SCHEMA, ResultHeader, UnitResult, result_text};
        let dir = tempfile::tempdir().unwrap();
        let unit = |id: &str, pos: u64, clean: bool| UnitResult {
            unit: id.into(),
            stratum: "s".into(),
            loops: 1,
            outcome: UnitOutcome::Values {
                rows: vec![],
                checks: [("engine_clean".to_owned(), clean)].into(),
                record: serde_json::json!({"fields": ["G", "U", "Ubar"], "position": pos,
                    "particles": ["G", "U1", "U1~"], "index": pos, "name": format!("d{pos}")}),
            },
            store: vec![],
            content_sha: None,
        };
        let header = ResultHeader {
            schema: RESULT_SCHEMA.into(),
            phase: "o1".into(),
            item: "c".into(),
            chunk: "c".into(),
            class: "G U Ubar".into(),
            input_hash: "h".into(),
            build: "b".into(),
            units: vec!["G U Ubar#00000".into(), "G U Ubar#00001".into()],
            deferred: vec![],
            proof: Default::default(),
        };
        let f = dir.path().join("r.json");
        let text = result_text(
            &header,
            &[
                unit("G U Ubar#00000", 0, true),
                unit("G U Ubar#00001", 1, false),
            ],
        )
        .unwrap();
        std::fs::write(&f, text).unwrap();
        let run = dir.path().join("run");
        let (unclean, _) = gather_records(&[f], &run).unwrap();
        assert_eq!(unclean["G U Ubar"], vec!["G U Ubar#00001".to_owned()]);
        assert_eq!(std::fs::read_dir(run.join("G_U_Ubar")).unwrap().count(), 2);
    }

    // the bundle streamed file by file is the map serde_json would write
    #[test]
    fn the_streamed_bundle_is_the_maps_json() {
        let dir = tempfile::tempdir().unwrap();
        let run = dir.path().join("run");
        let mut map: BTreeMap<String, BTreeMap<String, String>> = BTreeMap::new();
        for (d, f, t) in [
            ("B_B", "graphs.json", "{\n  \"graphs\": []\n}"),
            ("B_B", "00000.json", "{\"a\": \"q\\\"uote\\n\"}"),
            ("A_B", "00001.json", "\u{3b5} text"),
            ("A_B", "00000.json", ""),
        ] {
            std::fs::create_dir_all(run.join(d)).unwrap();
            std::fs::write(run.join(d).join(f), t).unwrap();
            map.entry(d.into()).or_default().insert(f.into(), t.into());
        }
        // a file at the top (the model) is not part of the bundle
        std::fs::write(run.join("model.json"), "{}").unwrap();
        let out = dir.path().join("b.json");
        write_bundle(&run, &out).unwrap();
        assert_eq!(
            std::fs::read_to_string(&out).unwrap(),
            serde_json::to_string(&map).unwrap()
        );
    }

    // verification 4, m3: two deliveries are compared on their content; what a
    // process or the clock decides (timings, raw keys, the key form) is not compared
    #[test]
    fn two_deliveries_are_compared_on_their_content() {
        gammalooprs::initialisation::initialise().unwrap();
        let rec = |key: &str, secs: f64, form: &str, clean: bool| {
            serde_json::json!({"class": "G G", "position": 0, "particles": ["G", "G"],
                "keys": {"0,1": key}, "raw_keys": {"0,1": format!("{key}+0")},
                "key_form": form, "forest_seconds": secs, "canonical_seconds": secs / 2.0,
                "engine_checks": {"clean": clean, "canonical_fallbacks": secs as u64},
                "engine_c12": {"clean": true}})
        };
        let v2 = feynkit_renorm::summed_labels::KEY_FORM;
        let a = rec("x^2+2*y", 1.5, v2, true);
        // another process: other timings and fallback count, the raw form, the terms in
        // another order
        let b = rec("2*y+x^2", 7.25, "raw", true);
        assert!(same_record(&a, &b).unwrap());
        // another value, another clean verdict, another particle: not the same result
        assert!(!same_record(&a, &rec("x^2+3*y", 1.5, v2, true)).unwrap());
        assert!(!same_record(&a, &rec("x^2+2*y", 1.5, v2, false)).unwrap());
        let mut c = a.clone();
        c["particles"] = serde_json::json!(["G", "B"]);
        assert!(!same_record(&a, &c).unwrap());
    }

    // the merge of records: a second delivery compared, never kept last; the
    // same graph under a second position refused
    #[test]
    fn a_graph_is_counted_once() {
        use gammaloop_renorm::chunkfile::{RESULT_SCHEMA, ResultHeader, UnitResult, result_text};
        let dir = tempfile::tempdir().unwrap();
        let unit = |id: &str, pos: u64, index: u64, value: &str| UnitResult {
            unit: id.into(),
            stratum: "s".into(),
            loops: 1,
            outcome: UnitOutcome::Values {
                rows: vec![],
                checks: [("engine_clean".to_owned(), true)].into(),
                record: serde_json::json!({"fields": ["G", "U", "Ubar"], "position": pos,
                    "particles": ["G", "U1", "U1~"], "index": index, "name": format!("d{index}"),
                    "keys": {"0,1": value}}),
            },
            store: vec![],
            content_sha: None,
        };
        let file = |name: &str, units: &[UnitResult]| {
            let header = ResultHeader {
                schema: RESULT_SCHEMA.into(),
                phase: "o1".into(),
                item: name.into(),
                chunk: name.into(),
                class: "G U Ubar".into(),
                input_hash: "h".into(),
                build: "b".into(),
                units: units.iter().map(|u| u.unit.clone()).collect(),
                deferred: vec![],
                proof: Default::default(),
            };
            let f = dir.path().join(format!("{name}.json"));
            std::fs::write(&f, result_text(&header, units).unwrap()).unwrap();
            f
        };
        let a = file("a", &[unit("G U Ubar#00000", 0, 0, "x")]);
        // the same delivery again: kept once, counted
        let same = file("b", &[unit("G U Ubar#00000", 0, 0, "x")]);
        let run = dir.path().join("run");
        let (_, dup) = gather_records(&[a.clone(), same], &run).unwrap();
        assert_eq!(
            (
                dup,
                std::fs::read_dir(run.join("G_U_Ubar")).unwrap().count()
            ),
            (1, 1)
        );
        // another content for the same position: refused with both hashes
        let other = file("c", &[unit("G U Ubar#00000", 0, 0, "y")]);
        let e = gather_records(&[a.clone(), other], &dir.path().join("run1"))
            .unwrap_err()
            .to_string();
        assert!(e.contains("delivered twice") && e.contains("sha256"), "{e}");
        // an equal record whose checks differ: refused as another delivery
        let mut flagged = unit("G U Ubar#00000", 0, 0, "x");
        let UnitOutcome::Values { checks, .. } = &mut flagged.outcome;
        checks.insert("engine_clean".into(), false);
        let flagged = file("e", &[flagged]);
        let e = gather_records(&[a.clone(), flagged], &dir.path().join("run2"))
            .unwrap_err()
            .to_string();
        assert!(e.contains("delivered twice"), "{e}");
        // the same graph (tuple, index, name) under a second position: refused
        let moved = file("d", &[unit("G U Ubar#00007", 7, 0, "x")]);
        let e = gather_records(&[a, moved], &dir.path().join("run3"))
            .unwrap_err()
            .to_string();
        assert!(e.contains("positions 0 and 7"), "{e}");
    }

    // the barrier's two guards on classes: an unclean record and a proof of
    // a class with units each fail their check by name
    #[test]
    fn the_class_checks_fail_on_unclean_records_and_on_proofs_of_classes_with_units() {
        let with_units: BTreeSet<String> = ["G U Ubar".to_owned()].into();
        let incomplete: BTreeMap<String, Vec<String>> =
            [("B gh_B src_B".to_owned(), vec!["no unit".to_owned()])].into();
        let proved: BTreeMap<String, String> =
            [("B gh_B src_B".to_owned(), "no graph".to_owned())].into();
        let clean = BTreeMap::new();
        let (c, n) = class_checks(&incomplete, &with_units, &clean, &proved);
        assert_eq!((c["complete"], c["empty_classes_proved"]), (true, true));
        assert_eq!(n["empty class B gh_B src_B"], "no graph");
        // a unit whose engine checks are not clean
        let unclean: BTreeMap<String, Vec<String>> =
            [("G U Ubar".to_owned(), vec!["G U Ubar#00000".to_owned()])].into();
        let (c, _) = class_checks(&incomplete, &with_units, &unclean, &proved);
        assert!(!c["complete"]);
        // a proof of a class that has units
        let mut proved2 = proved.clone();
        proved2.insert("G U Ubar".to_owned(), "bogus".to_owned());
        let (c, _) = class_checks(&incomplete, &with_units, &clean, &proved2);
        assert!(!c["empty_classes_proved"]);
        // a class without a unit and without a proof
        let (c, _) = class_checks(&incomplete, &with_units, &clean, &BTreeMap::new());
        assert!(!c["empty_classes_proved"]);
    }

    #[test]
    fn proofs_are_keyed_by_their_fields_with_underscores_kept() {
        let v = serde_json::json!([
            {"accepted": true, "fields": ["B", "gh_B", "src_B"], "proof": "no graph"},
            {"accepted": false, "fields": ["W", "W"], "proof": "x"},
            // without `accepted: true` a proof does not count
            {"fields": ["G", "G"], "proof": "x"},
            {"accepted": "yes", "fields": ["Z", "Z"], "proof": "x"}
        ]);
        let m = proof_map(&v).unwrap();
        assert_eq!(m.keys().collect::<Vec<_>>(), vec!["B gh_B src_B"]);
        assert!(
            proof_map(&serde_json::json!([{"accepted": true, "fields": ["A"], "proof": ""}]))
                .is_err()
        );
        assert!(proof_map(&serde_json::json!([{"proof": "p"}])).is_err());
    }
}
