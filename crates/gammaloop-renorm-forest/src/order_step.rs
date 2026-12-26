//! The port's order step as a back-end of the driver (`[backend] name = "order-step"`).
//!
//! ```toml
//! [inputs]
//! lower_store = "inputs/order1_loop_store_T2.json"   # the store the loop wrote at order L - 1
//! own_model = "inputs/order2.json"                   # the loop's own insertion model of order L
//! plan = "inputs/plan.json"                         # the run's plan (its generator: tool commit, selection, model)
//! basis_counterterm = "inputs/sm_one_family_counterterm_Q.json.gz"
//! basis_breaking = "inputs/sm_one_family_breaking_N.json.gz"
//! basis_singular = "inputs/singular1.json.gz"
//! directories = "inputs/directories.json"            # the engine's work directories, file by file
//! [backend]
//! name = "order-step"
//! port_model = "sm_one_family"
//! order = 2
//! target = 2
//! selection = "subset"            # or "enumeration" (the full step)
//! ghost0 = ["B B"]                # with "subset": the classes per ghost number
//! ghost1 = ["B gh_B"]
//! subset_reason = "the first order-2 drive"
//! generator_commit = "<commit of the port's build>"   # this build's generator, compared with the plan's
//! ```
//!
//! - One phase, `o<order>`, without units: the record sets exist (no engine run). Its
//!   barrier calls `feynkit_renorm::order_loop::order_step` once, with the inputs above,
//!   and nothing else of the step: the fits, the zero proofs, the completeness (against the
//!   native generator, in process, after the generator identity against the plan's), the
//!   couplings and the closing are the port's.
//! - The barrier writes the report (`outputs/order_step_report.json`, the port's
//!   `to_json`) and its comparable form (`outputs/order_step_comparable.json`, the port's
//!   `comparable`). Check `order step` is whether the step ran. Check
//!   `order <L> closed` holds only for a report of the full step with nothing missing
//!   ([`closes_order`]). A partial step (a named subset) never closes the order: the drive
//!   ends with that check failed, the note `partial step, order not closed`, and the
//!   report's missing inputs in the notes.
//! - A refusal of the step (`OrderStepRefusal`) fails check `order step`. The notes name
//!   its stage, input and reason.
//! - `directories` lists every file of the engine's work directories (`sets_dirs`) with its
//!   sha256. The driver hashes this
//!   one file as an input. The barrier checks every listed file, and that no other file is
//!   there, before the step reads them.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::{
    order_loop::{BasesPaths, OrderStepInputs, order_step},
    orders::ClassSelection,
    spec::Model,
};
use gammaloop_renorm::backend::{
    Backend, BackendFactory, BarrierContext, BarrierOutcome, OrderContext, PhaseSpec, PlanContext,
    UnitEvaluator, UnitSpec, WorkerContext,
};
use serde::{Deserialize, Serialize};

/// Factory of the order-step back-end.
pub struct OrderStepFactory;

impl BackendFactory for OrderStepFactory {
    fn name(&self) -> &str {
        "order-step"
    }
    fn create(&self, config: &toml::Table, _run_dir: &Path) -> Result<Box<dyn Backend>> {
        let cfg: StepConfig = toml::Value::Table(config.clone())
            .try_into()
            .wrap_err("[backend] of the order-step back-end")?;
        Model::builtin(&cfg.port_model)
            .map_err(|e| eyre!("[backend] port_model {:?}: {e}", cfg.port_model))?;
        if cfg.selection == Selection::Enumeration
            && (!cfg.ghost0.is_empty() || !cfg.ghost1.is_empty() || cfg.subset_reason.is_some())
        {
            return Err(eyre!(
                "[backend] selection = \"enumeration\" takes no ghost0, ghost1 or subset_reason (refused)"
            ));
        }
        Ok(Box::new(OrderStep { cfg }))
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct StepConfig {
    name: String,
    port_model: String,
    order: u32,
    target: u32,
    selection: Selection,
    #[serde(default)]
    ghost0: Vec<String>,
    #[serde(default)]
    ghost1: Vec<String>,
    /// Passed to the port as it is: a subset without its reason is the port's refusal.
    #[serde(default)]
    subset_reason: Option<String>,
    /// The commit the port was built from (its generator's identity, compared with the
    /// run's plan before any set: `feynkit_renorm::native_enumeration::check_generator`).
    generator_commit: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
enum Selection {
    Subset,
    Enumeration,
}

/// The back-end.
pub struct OrderStep {
    cfg: StepConfig,
}

/// The run inputs the barrier reads (each a file the driver hashes).
pub const INPUTS: [&str; 7] = [
    "lower_store",
    "own_model",
    "plan",
    "basis_counterterm",
    "basis_breaking",
    "basis_singular",
    "directories",
];

fn input<'a>(inputs: &'a BTreeMap<String, PathBuf>, name: &str) -> Result<&'a PathBuf> {
    inputs
        .get(name)
        .ok_or_else(|| eyre!("the order-step back-end needs the run input {name:?}"))
}

/// The file `directories`: the engine's work directories, with the sha256 of every file
/// below them (paths relative to their directory).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Directories {
    /// Per work directory: its path and its files.
    pub sets_dirs: Vec<Listed>,
}

/// A directory and the sha256 of every file below it.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Listed {
    /// The directory.
    pub path: PathBuf,
    /// Relative path -> sha256.
    pub files: BTreeMap<String, String>,
}

fn files_below(dir: &Path) -> Result<Vec<PathBuf>> {
    let mut out = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        for e in std::fs::read_dir(&d).wrap_err_with(|| format!("reading {}", d.display()))? {
            let p = e?.path();
            if p.is_dir() {
                stack.push(p);
            } else {
                out.push(p);
            }
        }
    }
    out.sort();
    Ok(out)
}

impl Listed {
    /// The listing of a directory as it is now.
    ///
    /// # Errors
    ///
    /// A directory or a file that does not read.
    pub fn of(dir: &Path) -> Result<Listed> {
        let mut files = BTreeMap::new();
        for f in files_below(dir)? {
            let rel = f.strip_prefix(dir)?.display().to_string();
            files.insert(rel, gammaloop_renorm::fsutil::sha256_file(&f)?);
        }
        Ok(Listed {
            path: dir.to_path_buf(),
            files,
        })
    }

    /// The differences between the listing and the directory, by name (empty: the same).
    ///
    /// # Errors
    ///
    /// A directory that does not read.
    pub fn differences(&self) -> Result<Vec<String>> {
        let now = Listed::of(&self.path)?;
        let mut out = Vec::new();
        for (f, sha) in &self.files {
            match now.files.get(f) {
                None => out.push(format!("{}: {f} is missing", self.path.display())),
                Some(s) if s != sha => out.push(format!("{}: {f} changed", self.path.display())),
                _ => {}
            }
        }
        for f in now.files.keys().filter(|f| !self.files.contains_key(*f)) {
            out.push(format!("{}: {f} is not listed", self.path.display()));
        }
        Ok(out)
    }
}

/// Whether a report closes its order: the full step (no subset mark, the enumeration for
/// both ghost numbers) with nothing missing. Read from the port's JSON of the report, so a
/// report presented as another (a selection rewritten, a subset mark kept) is judged by
/// every field that says what it is.
///
/// # Errors
///
/// The reasons by name: a subset mark, a selection that is not the enumeration, a missing
/// input, a report without these fields.
pub fn closes_order(report: &serde_json::Value) -> Result<()> {
    let mut why = Vec::new();
    match report["subsets"].as_array() {
        Some(s) if s.is_empty() => {}
        Some(s) => why.push(format!(
            "a partial step: {} fits made from a named subset (first: {})",
            s.len(),
            s[0]
        )),
        None => why.push("the report has no subset marks (refused)".into()),
    }
    for g in ["ghost 0", "ghost 1"] {
        match report["selection"].get(g) {
            Some(serde_json::Value::Null) => {}
            Some(s) => why.push(format!("selection of {g}: {s}")),
            None => why.push(format!("the report has no selection of {g} (refused)")),
        }
    }
    match report["missing"].as_array() {
        Some(m) if m.is_empty() => {}
        Some(m) => why.push(format!("{} missing inputs", m.len())),
        None => why.push("the report has no missing list (refused)".into()),
    }
    if why.is_empty() {
        Ok(())
    } else {
        Err(eyre!(
            "order {} not closed: {}",
            report["order"],
            why.join("; ")
        ))
    }
}

fn classes(list: &[String]) -> Vec<Vec<String>> {
    list.iter()
        .map(|c| c.split_whitespace().map(str::to_owned).collect())
        .collect()
}

impl OrderStep {
    fn phase_id(&self) -> String {
        format!("o{}", self.cfg.order)
    }

    fn selection(&self) -> [ClassSelection; 2] {
        match self.cfg.selection {
            Selection::Enumeration => [ClassSelection::Enumeration, ClassSelection::Enumeration],
            Selection::Subset => {
                let r = self.cfg.subset_reason.as_deref().unwrap_or("");
                [
                    ClassSelection::subset(&classes(&self.cfg.ghost0), r),
                    ClassSelection::subset(&classes(&self.cfg.ghost1), r),
                ]
            }
        }
    }

    /// The barrier's work: the listing checked, the port's step called once, its report
    /// written and judged.
    ///
    /// # Errors
    ///
    /// A missing run input; an output that cannot be written.
    pub fn step(
        &self,
        inputs: &BTreeMap<String, PathBuf>,
        out_dir: &Path,
    ) -> Result<BarrierOutcome> {
        let mut out = BarrierOutcome::default();
        let dirs: Directories = gammaloop_renorm::fsutil::read_json(input(inputs, "directories")?)?;
        let mut changed = Vec::new();
        for l in &dirs.sets_dirs {
            changed.extend(l.differences()?);
        }
        out.checks
            .insert("directories as listed".into(), changed.is_empty());
        if !changed.is_empty() {
            out.notes
                .insert("directories not as listed".into(), changed.join("; "));
            return Ok(out);
        }
        let model = Model::builtin(&self.cfg.port_model)
            .map_err(|e| eyre!("port_model {:?}: {e}", self.cfg.port_model))?;
        let step_inputs = OrderStepInputs {
            model: &model,
            order: self.cfg.order,
            target: self.cfg.target,
            lower_store: input(inputs, "lower_store")?.clone(),
            sets_dirs: dirs.sets_dirs.iter().map(|l| l.path.clone()).collect(),
            own_model: input(inputs, "own_model")?.clone(),
            plan: input(inputs, "plan")?.clone(),
            generator_commit: self.cfg.generator_commit.clone(),
            bases: BasesPaths {
                counterterm: input(inputs, "basis_counterterm")?.clone(),
                breaking: input(inputs, "basis_breaking")?.clone(),
                singular: input(inputs, "basis_singular")?.clone(),
            },
            selection: self.selection(),
        };
        let closed_check = format!("order {} closed", self.cfg.order);
        match order_step(&step_inputs) {
            Err(refusal) => {
                out.checks.insert("order step".into(), false);
                out.checks.insert(closed_check, false);
                out.notes.insert(
                    "order step refused".into(),
                    serde_json::to_string(&refusal.to_json())?,
                );
                out.notes.insert(
                    "order step refused: stage".into(),
                    refusal.stage.name().into(),
                );
                out.notes
                    .insert("order step refused: input".into(), refusal.input.clone());
            }
            Ok(report) => {
                out.checks.insert("order step".into(), true);
                let full = report.to_json(&model);
                let comparable = report.comparable(&model);
                std::fs::create_dir_all(out_dir)?;
                let rp = out_dir.join("order_step_report.json");
                let cp = out_dir.join("order_step_comparable.json");
                gammaloop_renorm::fsutil::write_atomic(
                    &rp,
                    serde_json::to_string_pretty(&full)?.as_bytes(),
                )?;
                gammaloop_renorm::fsutil::write_atomic(
                    &cp,
                    serde_json::to_string_pretty(&comparable)?.as_bytes(),
                )?;
                let id = self.phase_id();
                out.outputs.insert(format!("{id}.order_step_report"), rp);
                out.outputs
                    .insert(format!("{id}.order_step_comparable"), cp);
                out.notes
                    .insert("closed".into(), serde_json::to_string(&full["closed"])?);
                out.notes.insert(
                    "missing (by check)".into(),
                    serde_json::to_string(&full["missing (by check)"])?,
                );
                out.notes
                    .insert("missing inputs".into(), report.missing.len().to_string());
                match closes_order(&full) {
                    Ok(()) => {
                        out.checks.insert(closed_check, true);
                    }
                    Err(e) => {
                        out.checks.insert(closed_check, false);
                        out.notes.insert(
                            if report.subsets.is_empty() {
                                "order not closed".into()
                            } else {
                                "partial step, order not closed".into()
                            },
                            e.to_string(),
                        );
                    }
                }
            }
        }
        Ok(out)
    }
}

impl Backend for OrderStep {
    fn name(&self) -> &str {
        "order-step"
    }

    /// The order-step back-end's science: EVERY member of its typed table, each read by the factory or the
    /// barrier: name; port_model; order and target (the step); selection, ghost0 and ghost1 (the classes);
    /// subset_reason (the sealed reason of a subset); generator_commit (the generator's identity, checked against
    /// the plan). Defaults are written.
    fn science(&self) -> Result<toml::Value> {
        Ok(toml::Value::try_from(&self.cfg)?)
    }

    fn build_id(&self) -> String {
        format!(
            "gammaloop-renorm-forest {} order-step",
            env!("CARGO_PKG_VERSION")
        )
    }

    fn phases(&self) -> Result<Vec<PhaseSpec>> {
        Ok(vec![PhaseSpec {
            id: self.phase_id(),
            order: self.cfg.order,
            deps: vec![],
            has_units: false,
            plan_inputs: vec![],
            optional_inputs: vec![],
        }])
    }

    fn units(&self, _ctx: &PlanContext) -> Result<Vec<UnitSpec>> {
        Ok(Vec::new())
    }

    /// The classes the step takes (no unit: the record sets exist, their sums are the
    /// port's): the named subset, or the model's enumeration of both ghost numbers. The
    /// port checks them (stage `selection`).
    fn classes(&self, _ctx: &PlanContext) -> Result<Vec<String>> {
        match self.cfg.selection {
            // a class listed twice is the port's refusal (stage selection): listed once here
            Selection::Subset => {
                let mut seen = BTreeSet::new();
                Ok(self
                    .cfg
                    .ghost0
                    .iter()
                    .chain(&self.cfg.ghost1)
                    .filter(|c| seen.insert((*c).clone()))
                    .cloned()
                    .collect())
            }
            Selection::Enumeration => {
                let model = Model::builtin(&self.cfg.port_model)
                    .map_err(|e| eyre!("port_model {:?}: {e}", self.cfg.port_model))?;
                let mut out = Vec::new();
                for g in [0, 1] {
                    out.extend(
                        feynkit_renorm::orders::model_fit_classes(&model, g)
                            .map_err(|e| eyre!("the port's enumeration: {e}"))?
                            .iter()
                            .map(|c| c.join(" ")),
                    );
                }
                Ok(out)
            }
        }
    }

    fn open_worker(&self, _ctx: &WorkerContext) -> Result<Box<dyn UnitEvaluator>> {
        Err(eyre!("the order-step back-end has no units (refused)"))
    }

    fn barrier(&self, ctx: &BarrierContext) -> Result<BarrierOutcome> {
        self.step(ctx.inputs, ctx.out_dir)
    }

    fn insertion_model(&self, _ctx: &OrderContext) -> Result<()> {
        Err(eyre!(
            "the order-step back-end runs the order L = T only: no insertion model of a later order (refused)"
        ))
    }

    fn add_values(&self, _a: &str, _b: &str) -> Result<String> {
        Err(eyre!(
            "the order-step back-end has no unit values (refused)"
        ))
    }

    fn values_equal(&self, _a: &str, _b: &str) -> Result<bool> {
        Err(eyre!(
            "the order-step back-end has no unit values (refused)"
        ))
    }
}

/// The fields of two reports' comparable forms: equal, differing (by name), only in one.
#[derive(Debug, Default, Serialize)]
pub struct Comparison {
    /// Equal by value (functionals by value).
    pub equal: Vec<String>,
    /// Differing, with what differs.
    pub differing: BTreeMap<String, String>,
    /// Only in the reference.
    pub only_in_reference: Vec<String>,
    /// Only in the driver's report.
    pub only_in_driver: Vec<String>,
}

/// Two functionals' canonical texts equal by value (their difference expands to zero).
fn same_functional(a: &str, b: &str) -> Result<bool> {
    use symbolica::atom::AtomCore;
    let parse = crate::backend::parse_atom;
    Ok((parse(a)? - parse(b)?).expand().is_zero())
}

/// Compares the driver's comparable report with a reference report (the port's JSON;
/// the timings it carries are left out as `comparable` leaves them out). Every top-level
/// field is compared by value; the functionals (`deltaS^(L) per pole`, the `text` of
/// `X_L on the ghost-1 classes taken`) by value of their expressions.
///
/// # Errors
///
/// A functional that does not parse.
pub fn compare_reports(
    driver: &serde_json::Value,
    reference: &serde_json::Value,
) -> Result<Comparison> {
    let mut r = reference.clone();
    if let Some(o) = r.as_object_mut() {
        o.remove("seconds");
    }
    if let Some(o) = r["restoring solve"].as_object_mut() {
        o.remove("seconds");
    }
    let empty = serde_json::Map::new();
    let d = driver.as_object().unwrap_or(&empty);
    let r = r.as_object().unwrap_or(&empty);
    let mut out = Comparison::default();
    let keys: BTreeSet<&String> = d.keys().chain(r.keys()).collect();
    for k in keys {
        match (d.get(k), r.get(k)) {
            (Some(_), None) => out.only_in_driver.push(k.clone()),
            (None, Some(_)) => out.only_in_reference.push(k.clone()),
            (Some(a), Some(b)) => {
                let diff = match k.as_str() {
                    "deltaS^(L) per pole" => functional_map_diff(a, b, None)?,
                    "X_L on the ghost-1 classes taken" => functional_map_diff(a, b, Some("text"))?,
                    _ => (a != b).then(|| "differs by value".to_owned()),
                };
                match diff {
                    None => out.equal.push(k.clone()),
                    Some(w) => {
                        out.differing.insert(k.clone(), w);
                    }
                }
            }
            (None, None) => {}
        }
    }
    Ok(out)
}

/// The difference of two maps of functionals (the functional itself, or its field
/// `text`; the other fields by value), or `None`.
fn functional_map_diff(
    a: &serde_json::Value,
    b: &serde_json::Value,
    text_field: Option<&str>,
) -> Result<Option<String>> {
    let (Some(a), Some(b)) = (a.as_object(), b.as_object()) else {
        return Ok(Some("not a map".into()));
    };
    if a.keys().ne(b.keys()) {
        return Ok(Some(format!(
            "entries differ: {:?} / {:?}",
            a.keys().collect::<Vec<_>>(),
            b.keys().collect::<Vec<_>>()
        )));
    }
    for (k, x) in a {
        let y = &b[k];
        let (tx, ty, rest_equal) = match text_field {
            None => (x.as_str(), y.as_str(), true),
            Some(f) => {
                let strip = |v: &serde_json::Value| {
                    let mut v = v.clone();
                    if let Some(o) = v.as_object_mut() {
                        o.remove(f);
                    }
                    v
                };
                (x[f].as_str(), y[f].as_str(), strip(x) == strip(y))
            }
        };
        let (Some(tx), Some(ty)) = (tx, ty) else {
            return Ok(Some(format!("{k}: no functional text")));
        };
        if !rest_equal {
            return Ok(Some(format!(
                "{k}: fields other than the functional differ"
            )));
        }
        if !same_functional(tx, ty)? {
            return Ok(Some(format!("{k}: the functionals differ by value")));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make(extra: &str) -> Result<Box<dyn Backend>> {
        let t: toml::Table = toml::from_str(&format!(
            "name = \"order-step\"\ngenerator_commit = \"test\"\nport_model = \"sm_one_family\"\norder = 2\ntarget = 2\n{extra}"
        ))
        .unwrap();
        OrderStepFactory.create(&t, Path::new("/nonexistent"))
    }

    // a report of a partial step never closes the order: not as it is, and not presented
    // as a full one (its selection rewritten to the enumeration, its subset marks kept);
    // a report with every mark of the full step and nothing missing closes it
    #[test]
    fn a_partial_report_never_closes_the_order_even_presented_as_full() {
        let partial = serde_json::json!({
            "order": 2,
            "subsets": ["ghost number 0, key (1, 1): subset of 1 classes: a test"],
            "selection": {"ghost 0": "subset of 1 classes: a test", "ghost 1": "subset of 1 classes: a test"},
            "missing": [{"check": "C6", "class": "W W", "order": 2, "object": "fit"}],
        });
        let e = closes_order(&partial).unwrap_err().to_string();
        assert!(
            e.contains("a partial step") && e.contains("missing inputs"),
            "{e}"
        );
        let mut planted = partial.clone();
        planted["selection"] = serde_json::json!({"ghost 0": null, "ghost 1": null});
        planted["missing"] = serde_json::json!([]);
        let e = closes_order(&planted).unwrap_err().to_string();
        assert!(
            e.contains("a partial step") && e.contains("order 2 not closed"),
            "{e}"
        );
        let mut no_marks = planted.clone();
        no_marks.as_object_mut().unwrap().remove("subsets");
        assert!(closes_order(&no_marks).is_err());
        let mut full = planted.clone();
        full["subsets"] = serde_json::json!([]);
        closes_order(&full).unwrap();
        let mut sel = full.clone();
        sel["selection"]["ghost 1"] = serde_json::json!("subset of 1 classes: x");
        assert!(closes_order(&sel).is_err());
    }

    // the step's refusals at the stage `selection` (before any file is read) reach the
    // barrier by stage and input: a class outside the model's enumeration, a class twice,
    // a subset without its reason; check `order step` fails
    #[test]
    fn the_steps_selection_refusals_fail_the_barrier_by_stage_and_input() {
        let dir = tempfile::tempdir().unwrap();
        let sets = dir.path().join("sets");
        std::fs::create_dir_all(&sets).unwrap();
        let listing = Directories {
            sets_dirs: vec![Listed::of(&sets).unwrap()],
        };
        let lp = dir.path().join("directories.json");
        std::fs::write(&lp, serde_json::to_string(&listing).unwrap()).unwrap();
        let mut inputs: BTreeMap<String, PathBuf> = INPUTS
            .iter()
            .map(|n| ((*n).to_owned(), dir.path().join(format!("{n}.absent"))))
            .collect();
        inputs.insert("directories".into(), lp);
        for (extra, input, what) in [
            (
                "selection = \"subset\"\nghost0 = [\"B B B B B B B\"]\nghost1 = [\"B gh_B\"]\nsubset_reason = \"t\"",
                "selection[0]",
                "outside",
            ),
            (
                "selection = \"subset\"\nghost0 = [\"B B\", \"B B\"]\nghost1 = [\"B gh_B\"]\nsubset_reason = \"t\"",
                "selection[0]",
                "twice",
            ),
            (
                "selection = \"subset\"\nghost0 = [\"B B\"]\nghost1 = [\"B gh_B\"]",
                "selection",
                "reason",
            ),
        ] {
            make(extra).unwrap();
            let o = OrderStep {
                cfg: toml::Value::Table(
                    toml::from_str(&format!(
                        "name = \"order-step\"\ngenerator_commit = \"test\"\nport_model = \"sm_one_family\"\norder = 2\ntarget = 2\n{extra}"
                    ))
                    .unwrap(),
                )
                .try_into()
                .unwrap(),
            }
            .step(&inputs, &dir.path().join("out"))
            .unwrap();
            assert!(!o.checks["order step"], "{what}: {o:?}");
            assert!(!o.checks["order 2 closed"], "{what}");
            assert_eq!(
                o.notes["order step refused: stage"], "selection",
                "{what}: {o:?}"
            );
            assert!(
                o.notes["order step refused: input"].starts_with(input),
                "{what}: {o:?}"
            );
        }
    }

    // a work directory not as listed (a file added, changed or removed) fails the barrier
    // by name before the step reads it
    #[test]
    fn a_directory_not_as_listed_fails_the_barrier_by_name() {
        let dir = tempfile::tempdir().unwrap();
        let sets = dir.path().join("sets");
        std::fs::create_dir_all(sets.join("sets/a")).unwrap();
        std::fs::write(sets.join("sets/a/records.jsonl"), "x\n").unwrap();
        let listed = Listed::of(&sets).unwrap();
        assert!(listed.differences().unwrap().is_empty());
        std::fs::write(sets.join("sets/a/records.jsonl"), "y\n").unwrap();
        std::fs::write(sets.join("planted.json"), "{}").unwrap();
        let d = listed.differences().unwrap();
        assert!(
            d.iter()
                .any(|x| x.ends_with("sets/a/records.jsonl changed"))
                && d.iter().any(|x| x.ends_with("planted.json is not listed")),
            "{d:?}"
        );
    }

    // the configuration: the enumeration takes no subset fields; the model must be the
    // port's; the phase has no units and no plan input
    #[test]
    fn the_configuration_of_the_order_step() {
        assert!(make("selection = \"enumeration\"\nghost0 = [\"B B\"]").is_err());
        let t: toml::Table = toml::from_str(
            "name = \"order-step\"\ngenerator_commit = \"test\"\nport_model = \"no_such\"\norder = 2\ntarget = 2\nselection = \"enumeration\"",
        )
        .unwrap();
        assert!(OrderStepFactory.create(&t, Path::new("/x")).is_err());
        let b = make("selection = \"enumeration\"").unwrap();
        let p = b.phases().unwrap();
        assert_eq!(
            (p[0].id.as_str(), p[0].order, p[0].has_units),
            ("o2", 2, false)
        );
        assert!(p[0].plan_inputs.is_empty());
    }

    // the comparison: by value, functionals by value (a functional written in another
    // order of its terms is equal; one with another coefficient differs, by name); the
    // timings are not compared; a field only in one report is named
    #[test]
    fn reports_are_compared_by_value_functionals_by_value() {
        let d = serde_json::json!({
            "order": 2,
            "deltaS^(L) per pole": {"eps^-1": "a*b+2*c"},
            "X_L on the ghost-1 classes taken": {"B gh_B": {"zero": false, "text": "x+y"}},
            "restoring solve": {"rank": 41},
        });
        let r = serde_json::json!({
            "order": 2,
            "deltaS^(L) per pole": {"eps^-1": "2*c+b*a"},
            "X_L on the ghost-1 classes taken": {"B gh_B": {"zero": false, "text": "y+x"}},
            "restoring solve": {"rank": 41, "seconds": 3.0},
            "seconds": {"read": 1.0},
            "control: a": true,
        });
        let c = compare_reports(&d, &r).unwrap();
        assert!(c.differing.is_empty(), "{c:?}");
        assert_eq!(c.only_in_reference, ["control: a"]);
        assert_eq!(c.equal.len(), 4);
        let mut r2 = r.clone();
        r2["deltaS^(L) per pole"]["eps^-1"] = serde_json::json!("a*b+3*c");
        r2["restoring solve"]["rank"] = serde_json::json!(40);
        let c = compare_reports(&d, &r2).unwrap();
        assert_eq!(
            c.differing.keys().collect::<Vec<_>>(),
            ["deltaS^(L) per pole", "restoring solve"]
        );
    }
}
