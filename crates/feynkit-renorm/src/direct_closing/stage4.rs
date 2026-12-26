//! The post-solve stage-4 check: an order-`l` store already solved under the stage scope `stages_1_2` against the
//! run's stage-4 records. It changes no store.
//!
//! 1. The solved store: its bytes against its pin (`SolvedStoreNotThePin`); its provenance states `stages_1_2`
//!    (`Stage4CheckScopeMismatch`) and THIS run (producer, order, target, option, binding pin, and at `l >= 2` the
//!    admitted lower store's pins: `Stage4CheckNotThisRun`).
//! 2. The direct step's steps 0 to 13 rerun under `no_stage5` (the solved scope plus stage 4; the run's scope must
//!    cover it, `StageScopeNotCovered`): the stage-4 records are read, fitted and solved on.
//! 3. The recomputed `deltaS<l>` and `DeltaS<l>` equal the solved store's, every field, strings byte for byte:
//!    `Stage4CheckSingularMismatch`, `Stage4DeltaSMismatch` (stage 4 is an EXTENSION: the stored `DeltaS` must be the
//!    wider solve's; a recomputed `DeltaS` that differs IS the failure, named, and by itself proves no rank defect).
//!    3b. The classes with no plan row the solved store dropped (its `stage_scope_planless_dropped`), each by name,
//!    reported apart from the residual: the wider fit restores it (every fit element reaching it retained under
//!    `no_stage5`) and C2 at the simple pole (`j = 1`) holds on it in the rerun; and the rerun drops no class with no
//!    plan row. Else `Stage4PlanlessNotRestored`.
//! 4. `b DeltaS + X_l = 0` decided per class with the STORE's `DeltaS<l>` (loop factor stripped) on every class of
//!    stages 1, 2a-2c and 4 (`OrderCheck`, stage `stage4_residual`), the stage-4 classes reported apart:
//!    `Stage4CheckFails` names the failing classes with their stages.
//! 5. Step 15's release gate over the rerun's decisions; the verdict ([`STAGE4_CHECK_FORMAT`]).

use std::path::Path;
use std::time::Instant;

use serde_json::{Value, json};

use super::closing::{Closed, Core, at, read_and_close, release_with};
use super::decide::{Ask, Decider};
use super::step::{DirectStepInputs, Refused};
use super::{DirectClosingError as E, PRODUCER, layer, restoring_name, serial, singular_name};
use crate::certificate::{self, Boundary, Certificate};
use crate::functional::LocalFunctional;
use crate::group_plan::StageScope;
use crate::matching::OrderContext;
use crate::store::{OrderStore, StoreDialect};

/// The format of the post-solve stage-4 check's verdict.
pub const STAGE4_CHECK_FORMAT: &str = "feynkit-renorm/direct-stage4-check/1";

/// The solved store the check reads: its path and its pin (sha256 of its bytes).
#[derive(Clone, Copy, Debug)]
pub struct SolvedStore<'a> {
    /// The store (native format, written by `direct-step --stage-scope stages_1_2`).
    pub path: &'a Path,
    /// Its sha256.
    pub pin: &'a str,
}

/// What the check returns: it writes NO file and changes no store.
#[derive(Debug)]
pub struct Stage4Output {
    /// The verdict (unsealed; the CLI writes the certificates first, then the verdict).
    pub verdict: Value,
    /// The released certificate records of the rerun and of the stage-4 decision.
    pub certificates: Vec<Certificate>,
}

fn refused(refusal: E, evidence: Value) -> Refused {
    Refused { refusal, evidence }
}

/// The solved store as admitted before the rerun: its text, provenance and parse.
struct Admitted {
    store: OrderStore,
    doc: Value,
    provenance: Value,
    /// The classes with no plan row its scope dropped (fields sorted), with their unretained elements.
    planless_dropped: Vec<(Vec<String>, Value)>,
}

/// The solved store's record of the classes with no plan row its scope dropped (absent: none).
fn planless_of(provenance: &Value) -> Result<Vec<(Vec<String>, Value)>, String> {
    let rec = &provenance[super::scope::PLANLESS_DROPPED_FIELD];
    if rec.is_null() {
        return Ok(Vec::new());
    }
    let items = rec.as_array().ok_or_else(|| format!("{} is not an array", super::scope::PLANLESS_DROPPED_FIELD))?;
    let mut out = Vec::new();
    for it in items {
        let class = it["class"].as_str().ok_or_else(|| format!("an item of {} has no class", super::scope::PLANLESS_DROPPED_FIELD))?;
        let mut key: Vec<String> = class.split_whitespace().map(str::to_owned).collect();
        key.sort();
        out.push((key, it["unretained_elements"].clone()));
    }
    Ok(out)
}

/// Step 1 before the rerun: the pin, the scope, and what the inputs state of this run.
fn admit_solved(inp: &DirectStepInputs<'_>, solved: &SolvedStore<'_>, ev: &Value) -> Result<Admitted, Refused> {
    let bytes = std::fs::read(solved.path).map_err(|e| {
        refused(E::SolvedStoreNotThePin(format!("the solved store {} is unreadable: {e} (refused)", solved.path.display())), ev.clone())
    })?;
    let got = certificate::sha256_hex(&bytes);
    if solved.pin.is_empty() || got != solved.pin {
        return Err(refused(
            E::SolvedStoreNotThePin(format!(
                "the solved store {} has sha256 {got}; its pin is {:?} (refused)",
                solved.path.display(),
                solved.pin
            )),
            ev.clone(),
        ));
    }
    let doc: Value = serde_json::from_slice(&bytes)
        .map_err(|e| refused(E::Layer(format!("the solved store is not JSON: {e} (refused)")), ev.clone()))?;
    let provenance = doc["header"]["provenance"].clone();
    let scope = StageScope::read_stamp(&provenance).map_err(|e| refused(E::UnknownStageScope(format!("the solved store: {e}")), ev.clone()))?;
    if scope != StageScope::Stages12 {
        return Err(refused(
            E::Stage4CheckScopeMismatch(format!(
                "the solved store states the stage scope {scope}; the post-solve stage-4 check reads a store solved under {} only (refused)",
                StageScope::Stages12
            )),
            ev.clone(),
        ));
    }
    let mut differ = Vec::new();
    let want = [
        ("producer", json!(PRODUCER)),
        ("order", json!(inp.order)),
        ("target", json!(inp.target)),
        (crate::direct::OPTION_FIELD, json!(inp.option.label())),
    ];
    for (k, v) in want {
        if provenance[k] != v {
            differ.push(format!("{k}: the store's {}, this run's {v}", provenance[k]));
        }
    }
    if provenance["binding"]["pin"] != json!(inp.binding.pin) {
        differ.push(format!("binding.pin: the store's {}, this run's {:?}", provenance["binding"]["pin"], inp.binding.pin));
    }
    // Both of one campaign (neither names a join), or of the same two and the same proof
    let join = json!(super::second::digests(inp));
    if provenance["join"] != join {
        differ.push(format!("join: the store's {}, this run's {join}", provenance["join"]));
    }
    if !differ.is_empty() {
        return Err(refused(
            E::Stage4CheckNotThisRun(format!("the solved store is not of this run: {} (refused)", differ.join("; "))),
            ev.clone(),
        ));
    }
    let text = std::str::from_utf8(&bytes)
        .map_err(|e| refused(E::Layer(format!("the solved store is not UTF-8: {e} (refused)")), ev.clone()))?;
    let store = OrderStore::from_native_json(inp.model, text)
        .map_err(|e| refused(layer("the solved store", e), ev.clone()))?;
    let planless_dropped = planless_of(&provenance).map_err(|e| {
        refused(E::Stage4CheckScopeMismatch(format!("the solved store's provenance: {e} (refused)")), ev.clone())
    })?;
    Ok(Admitted { store, doc, provenance, planless_dropped })
}

/// Step 1 after the reading: the admitted lower store's pins (`l >= 2`) are the solved store's.
fn same_lower(core: &Core<'_>, provenance: &Value) -> super::Res<()> {
    let Some(a) = core.lower else { return Ok(()) };
    let lp = a.provenance();
    let differ: Vec<String> = ["lower_store_sha256", "producer_report_sha256", "producer_report_pin"]
        .into_iter()
        .filter(|f| provenance[*f] != lp[*f])
        .map(|f| format!("{f}: the store's {}, this run's {}", provenance[f], lp[f]))
        .collect();
    if differ.is_empty() {
        Ok(())
    } else {
        Err(E::Stage4CheckNotThisRun(format!("the solved store's lower chain is not this run's: {} (refused)", differ.join("; "))))
    }
}

/// The entry `name` of a store document (`None`: absent).
fn entry_of<'v>(doc: &'v Value, name: &str) -> Option<&'v Value> {
    doc["entries"].as_array()?.iter().find(|e| e["name"] == name)
}

/// Step 3 on one entry: the recomputed entry against the solved store's, every field, strings byte for byte. Returns
/// the record `{entry, equal, sha256_store, sha256_recomputed}` (the sha256 of each entry's compact JSON text).
fn same_entry(name: &str, solved: &Value, recomputed: &Value) -> (bool, Value) {
    let (a, b) = (entry_of(solved, name), entry_of(recomputed, name));
    let sha = |e: Option<&Value>| e.map(|e| certificate::sha256_hex(e.to_string().as_bytes()));
    let equal = a.is_some() && a == b;
    (equal, json!({"entry": name, "equal": equal, "sha256_store": sha(a), "sha256_recomputed": sha(b)}))
}

/// Step 3b: each class with no plan row the solved store dropped, by name: restored by the rerun's wider fit (every
/// fit element reaching it retained, so the rerun's scope keeps it) and C2 at `j = 1` zero on it (the rerun's C2
/// record of the class); the rerun itself drops no class with no plan row. Returns the report (its own lines).
fn planless_restored(core: &Core<'_>, closed: &Closed, dropped: &[(Vec<String>, Value)]) -> super::Res<Value> {
    let c2_j1 = closed
        .passed
        .iter()
        .find(|r| r["check"].as_str().is_some_and(|c| c.starts_with("C2 direct")))
        .and_then(|r| r["per_pole"].as_array())
        .and_then(|p| p.iter().find(|x| x["j"] == 1))
        .cloned()
        .unwrap_or(Value::Null);
    let mut lines = Vec::new();
    let mut gaps = Vec::new();
    for (class, unretained) in dropped {
        let name = class.join(" ");
        let reach = core.scope.planless.get(class);
        let restored = !core.scope.drops(class) && reach.is_some();
        let c2 = c2_j1["planless_classes"]
            .as_array()
            .and_then(|a| a.iter().find(|x| x["class"] == name.as_str()))
            .cloned()
            .unwrap_or(Value::Null);
        let c2_zero = c2["zero"] == true;
        if !restored {
            gaps.push(format!("{name}: not restored by the wider fit (still unretained: {})",
                reach.map_or_else(|| "not reached by a subset fit".to_owned(), |r| format!("{:?}", r.unretained))));
        }
        if !c2_zero {
            gaps.push(format!("{name}: C2 at j = 1 not decided zero on it ({c2})"));
        }
        lines.push(json!({
            "class": name,
            "unretained_under_stages_1_2": unretained,
            "fit_elements_reaching_under_no_stage5": reach.map(|r| r.reaching),
            "unretained_under_no_stage5": reach.map(|r| r.unretained.clone()),
            "restored_by_the_wider_fit": restored,
            "c2_j1": c2,
            "c2_j1_zero": c2_zero,
        }));
    }
    let still: Vec<String> = core.scope.planless_dropped().map(|(c, r)| format!("{} ({:?})", c.join(" "), r.unretained)).collect();
    if !still.is_empty() {
        gaps.push(format!("the rerun under no_stage5 drops the classes with no plan row [{}]", still.join("; ")));
    }
    if !gaps.is_empty() {
        return Err(E::Stage4PlanlessNotRestored(format!(
            "the classes with no plan row the solved store dropped: {} (refused)",
            gaps.join("; ")
        )));
    }
    Ok(json!({
        "check": "the classes with no plan row the solved store dropped: restored by the wider fit, C2 at j = 1 by name",
        "dropped_by_the_solved_store": dropped.len(),
        "classes": lines,
        "dropped_by_the_rerun": still,
    }))
}

/// Step 4: `b DeltaS + X_l` with the store's `DeltaS<l>` (loop factor stripped), decided per class on the rerun's
/// (`no_stage5`) classes. Returns the report, the stage-4 classes apart.
fn decide_stage4(
    ctx: &OrderContext<'_>,
    core: &Core<'_>,
    dec: &mut Decider<'_>,
    store: &OrderStore,
    closed: &Closed,
) -> super::Res<Value> {
    let l = ctx.order;
    let fields = ctx.model.fields();
    let name = restoring_name(l);
    let what = format!("order {l}, the stage-4 check b DeltaS^({l}) (the solved store's) + X_{l}");
    let stored = store
        .entry(&name)
        .map(|e| e.coefficient((0, 0)))
        .ok_or_else(|| E::Stage4DeltaSMismatch(format!("{what}: the solved store has no {name} (refused)")))?;
    let delta = crate::brst::without_loop_factor(fields, &stored, l).map_err(|e| layer(&what, e))?;
    let b = ctx.brst.b().map_err(|e| layer(&what, e))?;
    let bd = b.apply(fields, delta.density()).map_err(|e| layer(&what, e))?;
    let r = LocalFunctional::integrate(&bd + closed.input.x.density()).map_err(|e| layer(&what, e))?;
    let r = core.scope.restrict(&r, &what)?;
    let ask = Ask::new(Boundary::OrderCheck, "stage4_residual", "b DeltaS(solved store) + X = 0", "(0, 0)", None);
    let decided = dec.decide_by_class(&ask, &r, &what)?;
    let stage = |c: &Vec<String>| core.scope.classes.stage_of.get(c).cloned().unwrap_or_default();
    let mut by_stage: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
    let mut stage4 = Vec::new();
    let mut bad = Vec::new();
    for (c, zero) in &decided {
        let s = stage(c);
        *by_stage.entry(s.clone()).or_default() += 1;
        if s == "4" {
            stage4.push(json!({"class": c.join(" "), "zero": zero}));
        }
        if !zero {
            bad.push(format!("{} (stage {s})", c.join(" ")));
        }
    }
    if !bad.is_empty() {
        return Err(E::Stage4CheckFails(format!(
            "order {l}: b DeltaS^({l}) + X_{l} != 0 with the solved store's DeltaS<{l}> on the classes [{}] (decided per class by the module; refused)",
            bad.join("; ")
        )));
    }
    Ok(json!({
        "check": "stage 4: b DeltaS(solved store) + X = 0",
        "classes_decided_zero": decided.len(),
        "classes_decided_by_stage": by_stage,
        "stage4_classes": stage4,
    }))
}

/// THE post-solve stage-4 check of order `l` (module doc): under the module's lock and a certificate scope. `inp` is
/// the direct step's inputs under the stage scope `no_stage5` (the run's chain; `admission_only` refused).
///
/// # Errors
///
/// Every refusal by name (module doc), with the evidence gathered up to it ([`Refused`]).
pub fn stage4_check(inp: &DirectStepInputs<'_>, solved: &SolvedStore<'_>) -> Result<Stage4Output, Refused> {
    let _lock = serial();
    let _scope = certificate::ScopeGuard::hold();
    let total = Instant::now();
    let head = json!({"format": STAGE4_CHECK_FORMAT, "order": inp.order, "target": inp.target,
        "solved_store": {"path": solved.path.display().to_string(), "sha256": solved.pin}});
    if inp.stage_scope != StageScope::NoStage5 || inp.admission_only {
        return Err(refused(
            E::Stage4CheckScopeMismatch(format!(
                "the post-solve stage-4 check reruns the step under {} (got {}{}; refused)",
                StageScope::NoStage5,
                inp.stage_scope,
                if inp.admission_only { ", admission only" } else { "" }
            )),
            head,
        ));
    }
    let admitted = admit_solved(inp, solved, &head)?;
    read_and_close(
        inp,
        total,
        |_, _, ev| Err(at(E::Stage4CheckScopeMismatch("admission only (refused)".into()), &ev)),
        |ctx, core, dec, closed, mut ev| {
            let l = ctx.order;
            same_lower(core, &admitted.provenance).map_err(|e| at(e, &ev))?;
            let recomputed = closed
                .store
                .to_document_in(StoreDialect::Native)
                .map_err(|e| at(layer("the recomputed store", e), &ev))?
                .to_serde();
            let (s_ok, s_rec) = same_entry(&singular_name(l), &admitted.doc, &recomputed);
            let (d_ok, d_rec) = same_entry(&restoring_name(l), &admitted.doc, &recomputed);
            ev["stage4_check"] = json!({"deltaS": s_rec, "DeltaS": d_rec});
            if !s_ok {
                return Err(at(
                    E::Stage4CheckSingularMismatch(format!(
                        "order {l}: the recomputed {} (stages 1, 2a-2c and 4) differs from the solved store's: {s_rec} (refused)",
                        singular_name(l)
                    )),
                    &ev,
                ));
            }
            if !d_ok {
                return Err(at(
                    E::Stage4DeltaSMismatch(format!(
                        "order {l}: the recomputed {} (stages 1, 2a-2c and 4) differs from the solved store's (stages 1, 2a-2c): {d_rec}; the wider solve does not reproduce the stored entry (refused)",
                        restoring_name(l)
                    )),
                    &ev,
                ));
            }
            // 3b. the classes with no plan row the store dropped, by name (apart from the residual)
            let planless = planless_restored(core, &closed, &admitted.planless_dropped).map_err(|e| at(e, &ev))?;
            ev["stage4_check"]["planless"] = planless;
            let decided = decide_stage4(ctx, core, dec, &admitted.store, &closed).map_err(|e| at(e, &ev))?;
            ev["stage4_check"]["residual"] = decided;
            let (gate, certificates, limits) =
                release_with(core, dec, closed.fitted_keys, closed.fits_guarded).map_err(|e| at(e, &ev))?;
            super::step::push_limits(&mut ev, &limits);
            let mut verdict = json!({
                "format": STAGE4_CHECK_FORMAT,
                "order": l,
                "target": core.target,
                crate::direct::OPTION_FIELD: core.option.label(),
                "binding": {"kind": core.binding.0.report_kind(), "pin": core.binding.1},
                "solved_store": {"path": solved.path.display().to_string(), "sha256": solved.pin, "stage_scope": StageScope::Stages12.label()},
                "check_scope": inp.stage_scope.label(),
                "stage_scope": ev["stage_scope"].clone(),
                "deltaS": ev["stage4_check"]["deltaS"].clone(),
                "DeltaS": ev["stage4_check"]["DeltaS"].clone(),
                "planless_classes": ev["stage4_check"]["planless"].clone(),
                "residual": ev["stage4_check"]["residual"].clone(),
                "rerun_checks_passed": closed.passed,
                "x_l_sha256": closed.input.digest,
                "decisions": dec.ledger.report(),
                "gate": gate,
                "documented_limits": ev["documented_limits"].clone(),
                "certificates": {"records": certificates.len(), "sha256": null},
                "store_written": false,
                "pass": true,
            });
            verdict["seconds_total"] = json!(total.elapsed().as_secs_f64());
            Ok(Stage4Output { verdict, certificates })
        },
    )
}
