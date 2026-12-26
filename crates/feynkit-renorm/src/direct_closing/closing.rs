//! Steps 6 to 16 of the direct step over what steps 0 to 5 read, and the public [`step`]: the closing core
//! ([`close_order`]: the fits, the readouts, C2, `X_l`, D-4, the solve, the residual, the order's entries, the source,
//! C5 and C10 (c) on every entry), the release gate of step 15 ([`release_with`]), the report of step 16 with EVERY
//! check by name ([`checks_by_name`]) and the store's provenance. `step` writes no file: the CLI writes the store and
//! the certificates first and seals the report last.
//!
//! Step 14 (flavour covariance) is the symbolic model's: on a numeric model the check is `not_applicable` by name; a
//! symbolic model closes and step 14 is `owed` by name (not run by the direct step). The fit verification
//! (`matching::verify`, step 6) has no boundary on this tree (`FitVerification` is owed): its obligations cannot be
//! formed, and step 15 refuses `UnaccountedDecision` whenever a key was fitted (the module does not write records on a
//! decider's behalf; under `#[cfg(test)]` a double stands for the emitter). Under `--provisional-direct` ONLY: step 6
//! runs the tagged step's guard ([`fit_guard`]) and step 15 then releases the fitted keys
//! ([`LIMIT_FIT_VERIFICATION_BOUNDARY_OWED`]); step 11's two obligations without a record are set apart before
//! `certificate::verify`, listed by identity ([`LIMIT_RESTORING_SOLVE_RECORDS_OWED`]); the store is not final. Without
//! the flag the release is refused.

use std::collections::BTreeSet;
use std::time::Instant;

use serde_json::{Value, json};

use super::admission::AdmittedLower;
use super::close::{self, RestoringInput};
use super::compose::RunModelAdmission;
use super::decide::Decider;
use super::step::{
    DirectStepInputs, LIMIT_FIT_VERIFICATION_BOUNDARY_OWED, LIMIT_RESTORING_SOLVE_RECORDS_OWED, Read, Refused,
    push_limits, read_step,
};
use super::{DirectClosingError as E, PRODUCER, Res, VALUE_FORM, entries, gate, is_symbolic, layer, restore, serial};
use crate::certificate::{self, Boundary, Certificate, Identity};
use crate::direct::{DirectOptionLabel, ExternalSpace};
use crate::matching::{ClassData, OrderContext};
use crate::mu_ladder::binding::BindingKind;
use crate::orders::{FitOptions, Verification};
use crate::store::OrderStore;

/// What the direct step returns: it writes NO file.
#[derive(Debug)]
pub struct StepOutput {
    /// The UNSEALED report (the CLI writes the store and the certificates first, puts their sha256 in, then seals
    /// it with `mu_ladder::provenance::seal` and writes it last).
    pub report: Value,
    /// The order-`l` store (`None` only with `admission_only`).
    pub store: Option<OrderStore>,
    /// The released certificate records: the admitted lower store's, the step's, and the marked `Prune` records.
    pub certificates: Vec<Certificate>,
}

/// What the closing core takes beyond the context and the data: what steps 0 to 5 settled.
pub(crate) struct Core<'a> {
    /// The target `T`.
    pub(crate) target: u32,
    /// The run's direct option.
    pub(crate) option: DirectOptionLabel,
    /// The external space of the run's ghost-one records (step 3; `DDimensional` when no ghost-one record is read).
    pub(crate) space: ExternalSpace,
    /// The admitted lower store (`l >= 2`).
    pub(crate) lower: Option<&'a AdmittedLower>,
    /// M13's admission (`l >= 2`).
    pub(crate) run_model: Option<&'a RunModelAdmission>,
    /// The binding's kind and pin (the provenance's `binding`).
    pub(crate) binding: (BindingKind, String),
    /// The three digests of an order joined from two campaigns (the provenance's `join`; `None`: one campaign).
    pub(crate) join: Option<Value>,
    /// The prime sampling record (`order_l::Sampling::apply`).
    pub(crate) sampling: Value,
    /// The producer fields the step declared (step 4b).
    pub(crate) fields: Vec<u64>,
    /// Whether the port model is symbolic ([`super::is_symbolic`]): step 14's status.
    pub(crate) symbolic: bool,
    /// `--provisional-direct` (the step's `provisional`): the guard of step 6, the set-apart of step 15, a store not
    /// final; `false`: nothing changes.
    pub(crate) provisional: bool,
    /// The step's stage scope: `full` is today's step, unchanged.
    pub(crate) scope: super::scope::StepScope,
}

/// What the closing core made, before the gate.
pub(crate) struct Closed {
    /// The order-`l` store, provenance not yet set.
    pub(crate) store: OrderStore,
    /// The keys fitted, per ghost number (the fit verification's obligations, owed).
    pub(crate) fitted_keys: [usize; 2],
    /// Whether [`fit_guard`] passed at step 6 (run under `provisional` only).
    pub(crate) fits_guarded: bool,
    /// The records of the checks that passed, by name (step 16).
    pub(crate) passed: Vec<Value>,
    /// `X_l`.
    pub(crate) input: RestoringInput,
}

pub(crate) fn at(refusal: E, evidence: &Value) -> Refused {
    Refused { refusal, evidence: evidence.clone() }
}

/// The tagged step's guard on the fits (`mu_ladder::order_l::refuse_unverified_fits`, as `order_l::solve_on` calls it
/// after its fits), for a `--provisional-direct` step at step 6: every fit `(label, verification)` verified on
/// independent samples, and no fit verification reaching the hook as `Unverified` during the fits (`hook_unverified`:
/// the increase of `order_l::unverified_fit_records`). Returns the report `{fits, verified, unverified, guard}`.
///
/// # Errors
///
/// `UnverifiedFit`.
pub(crate) fn fit_guard<'v>(
    fits: impl IntoIterator<Item = (String, &'v Verification)>,
    hook_unverified: u64,
) -> Res<Value> {
    let fits: Vec<(String, &Verification)> = fits.into_iter().collect();
    crate::mu_ladder::order_l::refuse_unverified_fits(fits.iter().map(|(l, v)| (l.clone(), *v)), hook_unverified)
        .map_err(|t| {
            let prefix = format!("{}: ", crate::mu_ladder::order_l::UNVERIFIED_FIT);
            E::UnverifiedFit(t.strip_prefix(&prefix).map_or_else(|| t.clone(), str::to_owned))
        })?;
    let verified = fits.iter().filter(|(_, v)| matches!(v, Verification::Verified(_))).count();
    Ok(json!({"fits": fits.len(), "verified": verified, "unverified": fits.len() - verified,
        "hook_unverified": hook_unverified,
        "guard": "order_l::refuse_unverified_fits, after the fits (step 6) and before the closing (--provisional-direct)"}))
}

/// One of step 11's two obligations whose records are the restoring solve's emitter's (`restore::solve`):
/// `StrictNormalisation` at `restoring_solve`, `OrderCheck` at `restoring_verification`.
fn owed_solve_obligation(i: &Identity) -> bool {
    (i.boundary == Boundary::StrictNormalisation && i.stage == "restoring_solve")
        || (i.boundary == Boundary::OrderCheck && i.stage == "restoring_verification")
}

/// An identity in a report (step 15's set-apart list).
fn identity_json(i: &Identity) -> Value {
    json!({"boundary": i.boundary.name(), "scope": i.scope, "stage": i.stage, "check": i.check, "class": i.class,
        "key": i.key, "power": i.power, "occurrence": i.occurrence})
}

/// The decider's scope of an order-`l` step.
#[must_use]
pub fn producer_scope_step(l: u32, target: u32) -> String {
    format!("direct_closing/step/order{l}/target{target}")
}

/// Steps 6 to 13 and C5, C10 (c) on every entry, under `dec`, on the bound data `data`, writing what each step found
/// into `ev`.
///
/// # Errors
///
/// Every refusal of steps 6 to 13, C5 and C10 (c) by name, with `ev` as evidence (the solve's existence outcome on
/// success AND refusal).
pub(crate) fn close_order(
    ctx: &OrderContext,
    data: &dyn ClassData,
    core: &Core<'_>,
    dec: &mut Decider<'_>,
    ev: &mut Value,
) -> Result<Closed, Refused> {
    let (l, t, model) = (ctx.order, core.target, ctx.model);
    let mut seconds = serde_json::Map::new();
    let form = data.form().map_err(|e| at(layer("the data's form", e), ev))?;
    // 6. the fits on ALL bound classes
    let clock = Instant::now();
    let unverified_before = crate::mu_ladder::order_l::unverified_fit_records();
    let fitted = close::fits_in(ctx, data, core.space, &FitOptions::default(), &core.scope).map_err(|e| at(e, ev))?;
    seconds.insert("fits".into(), json!(clock.elapsed().as_secs_f64()));
    ev["fits"] = fitted.report.clone();
    let fitted_keys = [fitted.g0.len(), fitted.g1.len()];
    // `--provisional-direct` only: the tagged step's guard, so that step 15 may release the fitted keys
    let fits_guarded = if core.provisional {
        let hook = crate::mu_ladder::order_l::unverified_fit_records().saturating_sub(unverified_before);
        let labelled = [(0, &fitted.g0), (1, &fitted.g1)].into_iter().flat_map(|(g, fits)| {
            fits.iter().map(move |(k, m)| (format!("ghost {g} key {k:?}"), &m.dimensions.verification))
        });
        let report = fit_guard(labelled, hook).map_err(|e| at(e, ev))?;
        ev["fit_verification"] = report;
        true
    } else {
        false
    };
    // 7. the readouts
    let ro = close::readouts_in(ctx, &fitted, form, &core.scope).map_err(|e| at(e, ev))?;
    // 8. the tree side and C2
    let empty;
    let lower_store = match core.lower {
        Some(a) => a.store(),
        None => {
            empty = order_one_lower(model, t).map_err(|e| at(layer("the order-1 store", e), ev))?;
            &empty
        }
    };
    let clock = Instant::now();
    let tree = close::tree_side(ctx, dec, lower_store, &ro.singular, None, 0, &format!("order {l}, step 8, the tree side T^({l})"))
        .map_err(|e| at(e, ev))?;
    let c2 = close::c2_in(ctx, dec, &ro.c1, &tree, core.space, &core.scope).map_err(|e| at(e, ev))?;
    // 9. X_l, built once (restricted to the scope's classes, both parts by class); its hatted part
    let input = scoped_input(ctx, &core.scope, close::restoring_input_from(ctx, &ro.c1, &tree).map_err(|e| at(e, ev))?)
        .map_err(|e| at(e, ev))?;
    ev["restoring_input"] = input.report();
    let hatted = close::hatted_part(ctx, dec, &input.calx).map_err(|e| at(e, ev))?;
    // 10. D-4 (not run under a restricted scope, named by status in step 16)
    let d4 = if core.scope.is_restricted() { None } else { Some(close::d4(ctx, dec, &input).map_err(|e| at(e, ev))?) };
    seconds.insert("tree_side_and_checks".into(), json!(clock.elapsed().as_secs_f64()));
    // 11. the solve (its existence outcome persisted on success AND refusal)
    let clock = Instant::now();
    let (existence, solved) = restore::solve(ctx, dec, &input);
    ev["existence"] = existence;
    let solved = solved.map_err(|e| at(e, ev))?;
    seconds.insert("solve".into(), json!(clock.elapsed().as_secs_f64()));
    // 12. the residual
    let residual = restore::residual_in(ctx, dec, &solved.functional, &input, &core.scope, ("residual", "b DeltaS + X = 0"))
        .map_err(|e| at(e, ev))?;
    // the order's entries on the admitted lower store (its entries unchanged), check 8b on DeltaS<l>
    let mut store = lower_store.clone();
    let own = restore::own_entries(ctx, dec, &mut store, &ro.singular, &solved.functional).map_err(|e| at(e, ev))?;
    // 13. the source (l < T)
    let clock = Instant::now();
    let source = if l < t {
        let s = restore::source_in(ctx, dec, &store, &input.calx, &core.scope).map_err(|e| at(e, ev))?;
        store.add(s.entry).map_err(|e| at(layer(&format!("order {l}, the source"), e), ev))?;
        Some(s.report)
    } else {
        None
    };
    seconds.insert("source".into(), json!(clock.elapsed().as_secs_f64()));
    ev["source"] = source.clone().unwrap_or(Value::Null);
    // C5 and C10 (c) on EVERY entry of the order-l store
    let c5 = entries::c5(model, &store).map_err(|e| at(e, ev))?;
    let c10 = entries::c10c(model, dec, &store).map_err(|e| at(e, ev))?;
    ev["seconds"] = Value::Object(seconds);
    let mut passed = vec![c2, json!({"check": "hatted part of calX", "record": hatted})];
    passed.extend(d4);
    passed.push(json!({"check": "restoring solve strict (N1)-(N4), unique, verified", "rule": solved.rule}));
    passed.extend([residual, json!({"check": "8b on DeltaS<l>", "record": own})]);
    if let Some(s) = source {
        passed.push(json!({"check": "source projection", "record": s["source_projection"]}));
        passed.push(json!({"check": "N1 (read-back) on a<l>", "classes_decided": s["n1_read_back_classes_decided"]}));
    }
    passed.extend([c5, c10]);
    Ok(Closed { store, fitted_keys, fits_guarded, passed, input })
}

/// `X_l` restricted to the step's stage scope's classes: `calX_l` and `P[T^(l)]_0` each restricted by class
/// ([`super::scope::StepScope::restrict`]) and assembled by [`close::restoring_input_of_parts`]; under `full`
/// `input` itself, unchanged.
///
/// # Errors
///
/// `UnlistedStageInScope`; the functional layer (`Layer`).
pub(crate) fn scoped_input(ctx: &OrderContext, scope: &super::scope::StepScope, input: RestoringInput) -> Res<RestoringInput> {
    if !scope.is_restricted() {
        return Ok(input);
    }
    let l = ctx.order;
    let what = format!("order {l}, X_{l} in the stage scope {}", scope.scope);
    let calx = scope.restrict(&input.calx, &format!("{what}: calX_{l}"))?;
    let tree0 = scope.restrict(&input.tree0, &format!("{what}: P[T^({l})]_0"))?;
    close::restoring_input_of_parts(ctx, calx, tree0)
}

/// The checks a restricted stage scope does not run, by name (none under `full`): D-4 and stage 4 (under
/// `stages_1_2`: the post-solve check's), each with its status.
#[must_use]
pub(crate) fn scope_checks(scope: &super::scope::StepScope) -> Vec<Value> {
    if !scope.is_restricted() {
        return Vec::new();
    }
    let mut out = vec![status("D-4", "not_performed_no_credit", json!(super::scope::D4_NOT_RUN_IN_SCOPE))];
    if !scope.scope.checks_stage4() {
        out.push(status(
            "stage 4 (the extension of DeltaS<l> to the stage-4 classes: b DeltaS + X = 0 on them)",
            "owed",
            json!(format!("the stage scope {} has no stage-4 class: the post-solve check (direct-stage4-check) is owed; this store is never read as checked by stage 4", scope.scope)),
        ));
    }
    out
}

/// Whether the fit verification's records exist (`FitVerification` emitter): never on this tree; the
/// `#[cfg(test)]` double stands for it.
fn fit_verification_recorded() -> bool {
    #[cfg(test)]
    if super::decide::test_double::fit_is_on() {
        return true;
    }
    false
}

/// Step 15: the release gate. The fit verification first (its boundary owed: `UnaccountedDecision` whenever a key was
/// fitted); M13's exact comparison consumed in process (`equal_by_vertex_value == 0`, its group count); then the
/// whole sink drained (a `Prune` record there refused: certified prunes come by value, in the ONE prune list of the
/// admission and the step, listed in the report with their records) and the TWO calls of
/// `certificate::verify` over the admitted lower store's records plus the step's, against the obligations and kept
/// candidates of both ledgers (computed from the bound pre-decision inputs), replayed from those ledgers' digests.
/// Returns the gate's two reports and every record released.
///
/// Under `core.provisional` ONLY: the fitted keys are released without the fit verification's records when the tagged
/// step's guard passed at step 6 (`fits_guarded`, [`fit_guard`]), with [`LIMIT_FIT_VERIFICATION_BOUNDARY_OWED`]; and
/// step 11's two obligations of the step's own ledger that have no record ([`owed_solve_obligation`]) are set apart
/// before `certificate::verify`, listed by identity in the report (`set_apart_obligations`), with
/// [`LIMIT_RESTORING_SOLVE_RECORDS_OWED`]. Every other obligation and record goes through `certificate::verify`
/// unchanged. Returns the limits taken too (none without `provisional`: the release is refused).
///
/// # Errors
///
/// `UnaccountedDecision`, `ExactComparisonUnavailable`; the gate's refusals by their names.
pub(crate) fn release_with(
    core: &Core<'_>,
    dec: &Decider<'_>,
    fitted_keys: [usize; 2],
    fits_guarded: bool,
) -> Res<(Value, Vec<Certificate>, Vec<&'static str>)> {
    let mut limits: Vec<&'static str> = Vec::new();
    let n = fitted_keys[0] + fitted_keys[1];
    if n > 0 && !fit_verification_recorded() {
        if !(core.provisional && fits_guarded) {
            return Err(E::UnaccountedDecision(format!(
                "the fit verification (matching::verify) of {n} fitted keys ({} ghost zero, {} ghost one) is a decision without a boundary to certify it under: FitVerification and its emitter are not built; refused at step 15",
                fitted_keys[0], fitted_keys[1]
            )));
        }
        limits.push(LIMIT_FIT_VERIFICATION_BOUNDARY_OWED);
    }
    let m13 = match core.run_model {
        None => Value::Null,
        // A symbolic model's M13 is M13-ng's (no (A) comparison)
        Some(RunModelAdmission { equivalence: None, report }) => json!({"m13_ng": report["m13_ng"]["operators"]}),
        Some(RunModelAdmission { equivalence: Some(e), .. }) => {
            if e.equal_by_vertex_value > 0 {
                return Err(E::ExactComparisonUnavailable(format!(
                    "step 15: M13 (A)'s comparison has equal_by_vertex_value = {} (refused, never passed)",
                    e.equal_by_vertex_value
                )));
            }
            json!({"equal_by_vertex_value": 0, "groups": e.groups})
        }
    };
    let rest = gate::drain()?;
    let mut prunes = core.lower.map(|a| a.prunes().clone()).unwrap_or_default();
    prunes.extend(&dec.prunes)?;
    let mut records: Vec<Certificate> = core.lower.map(|a| a.records().to_vec()).unwrap_or_default();
    records.extend(rest);
    let mut obligations: Vec<Identity> = core.lower.map(|a| a.ledger().obligations().to_vec()).unwrap_or_default();
    obligations.extend(dec.ledger.obligations().iter().cloned());
    let mut kept: Vec<Identity> = core.lower.map(|a| a.ledger().kept().to_vec()).unwrap_or_default();
    kept.extend(dec.ledger.kept().iter().cloned());
    // `provisional` only: step 11's two obligations without a record (their emitter is owed)
    let set_apart: Vec<Identity> = if core.provisional {
        let recorded: BTreeSet<&Identity> = records.iter().map(|c| &c.identity).collect();
        dec.ledger
            .obligations()
            .iter()
            .filter(|o| owed_solve_obligation(o) && !recorded.contains(o))
            .cloned()
            .collect()
    } else {
        Vec::new()
    };
    if !set_apart.is_empty() {
        obligations.retain(|o| !set_apart.contains(o));
        limits.push(LIMIT_RESTORING_SOLVE_RECORDS_OWED);
    }
    let replay = |c: &Certificate| {
        dec.ledger
            .operand(&c.identity)
            .or_else(|| core.lower.and_then(|a| a.ledger().operand(&c.identity)))
            .cloned()
    };
    let released = gate::release(&obligations, &kept, &records, &core.fields, &replay)?;
    let mut report = json!({
        "invariants": gate_report(&released.invariants),
        "classifications": gate_report(&released.classifications),
        "records": records.len(), "prunes": prunes.report(), "prune_records": prunes.records(),
        "m13_exact_comparison": m13,
    });
    if core.provisional {
        report["set_apart_obligations"] = json!(set_apart.iter().map(identity_json).collect::<Vec<_>>());
    }
    records.extend(prunes.entries().iter().flat_map(|p| p.prune().records.iter().cloned()));
    Ok((report, records, limits))
}

/// `OrderThreeTreeTermsOwed` at `l >= 3`: the tree terms of order 3 are not verified. [`step`] calls it after
/// the reading and the admissions (an `admission_only` step returns before it), so the refusal carries their
/// evidence.
///
/// # Errors
///
/// `OrderThreeTreeTermsOwed`.
pub(crate) fn tree_terms_reviewed(l: u32) -> Res<()> {
    if l >= 3 {
        return Err(E::OrderThreeTreeTermsOwed(format!(
            "order {l}: the tree terms U2 (order 3) and U3 are not verified in this build: the reading and the admissions passed, the closing is refused"
        )));
    }
    Ok(())
}

/// [`release_with`] without the step-6 guard (the unit tests' release).
#[cfg(test)]
pub(crate) fn release(core: &Core<'_>, dec: &Decider<'_>, fitted_keys: [usize; 2]) -> Res<(Value, Vec<Certificate>)> {
    release_with(core, dec, fitted_keys, false).map(|(report, records, _)| (report, records))
}

fn gate_report(r: &certificate::GateReport) -> Value {
    json!({"obligations": r.obligations, "kept": r.kept, "holds": r.holds, "fails": r.fails})
}

/// One check's status by name.
fn status(check: &str, status: &str, detail: Value) -> Value {
    json!({"check": check, "status": status, "detail": detail})
}

/// EVERY check of the direct method with exactly one status: passed (the records of `passed`), `not_applicable`
/// (reason), owed (by whom), made elsewhere (where). On physical-only ghost-one data C2, C1 and the groups are named
/// in their reduced form.
#[must_use]
pub(crate) fn checks_by_name(l: u32, t: u32, space: ExternalSpace, symbolic: bool, passed: &[Value]) -> Vec<Value> {
    let physical = space == ExternalSpace::FourDimensional;
    let mut out: Vec<Value> = passed.iter().map(|p| status(p["check"].as_str().unwrap_or("?"), "passed", p.clone())).collect();
    out.push(status("C10 (a)", "passed", json!("the plan's rows equal the model's enumeration (step 2: check_plan_rows, plan_rows)")));
    out.push(status("certificate gate", "passed", json!("step 15: both calls of certificate::verify released")));
    if l >= 2 {
        out.push(status("admission of the lower store", "passed", json!("section 2, checks 0-9 (step 5)")));
        out.push(status("N1 (read-back) on admitted sources a<1>..a<l-1>", "passed", json!("section 2, check 9 (step 5)")));
        out.push(status("M13 direct", "passed", json!("section 2, check 10 (step 5)")));
    } else {
        for c in ["admission of the lower store", "N1 (read-back) on admitted sources a<1>..a<l-1>", "M13 direct"] {
            out.push(status(c, "not_applicable", json!("order 1 has no lower store")));
        }
    }
    if l == t {
        for c in ["source projection", "N1 (read-back) on a<l>"] {
            out.push(status(c, "not_applicable", json!("no source of order T is written (deviation 2)")));
        }
    }
    let c1 = if physical { "C1 (physical keys)" } else { "C1" };
    out.push(status(c1, "made elsewhere", json!("the locality flags, by the engine; read through the run evidence (step 4)")));
    let d21 = if physical { "flagged groups (physical keys)" } else { "flagged groups" };
    out.push(status(d21, "made elsewhere", json!("the engine's groups gate; read through the run evidence (step 4)")));
    if l < t {
        // Check 10 at order l + 1 runs up to the highest admitted composition order
        if l + 1 <= super::compose::REVIEWED_COMPOSITION_ORDER {
            out.push(status("C13 on a<l>", "made elsewhere", json!("by M1 of check 10 at order l + 1 (multiplet consistency)")));
        } else {
            out.push(status("C13 on a<l>", "owed", json!("owed (order-(l + 1) composition): DirectAdmissionBeyondOrderThree stops that M1")));
        }
    } else {
        out.push(status("C13 on a<l>", "not_applicable", json!("no source of order T is written")));
    }
    out.push(status("C9", "owed", json!("the analogue for projected constants: not built")));
    out.push(status("C3", "not_applicable", json!(crate::order_loop::C3_DIRECT_REASON)));
    for c in ["C4 (key windows)", "C6", "C10 (b)", "C11", "C12"] {
        out.push(status(c, "not_applicable", json!(crate::order_loop::TAGGED_ONLY_REASON)));
    }
    for c in ["C7", "C8"] {
        out.push(status(c, "not_applicable", json!("optional checks and references, not run by a closing")));
    }
    if symbolic {
        // A symbolic model closes; its flavour covariance is not run by the direct step
        out.push(status("flavour covariance (step 14)", "owed", json!("a symbolic model: step 14 (the flavour covariance of the order's entries) is not run by the direct step (a documented limit)")));
    } else {
        out.push(status("flavour covariance (step 14)", "not_applicable", json!("a numeric model: step 14 is the symbolic model's")));
    }
    out
}

/// The store's provenance and the report's `provenance` (with `inputs_allow_final` for the CLI's seal). `final` in
/// the store is `order_l::inputs_allow_final` (the step has passed when it is set), and never under
/// `--provisional-direct` (a provisional store is not final).
pub(crate) fn provenance(l: u32, core: &Core<'_>) -> Res<(Value, bool)> {
    let (kind, pin) = (&core.binding.0, &core.binding.1);
    let lower_prov = core.lower.map(AdmittedLower::provenance);
    let allow = !core.provisional && crate::mu_ladder::order_l::inputs_allow_final(*kind, lower_prov);
    let mut spaces = serde_json::Map::new();
    if let Some(a) = core.lower {
        let below = a.store().provenance().map(|p| p["external_space"].clone()).unwrap_or(Value::Null);
        for j in 1..l {
            let s = below[j.to_string()].clone();
            if s.is_null() {
                return Err(E::Layer(format!(
                    "the admitted lower store states no ghost-one external space for order {j} (section 1: per order j <= l; refused)"
                )));
            }
            spaces.insert(j.to_string(), s);
        }
    }
    spaces.insert(l.to_string(), json!(core.space.as_str()));
    let mut p = json!({
        "producer": PRODUCER, "order": l, "target": core.target, "value_form": VALUE_FORM,
        crate::direct::OPTION_FIELD: core.option.label(),
        "binding": {"kind": kind.report_kind(), "pin": pin},
        "final": allow,
        "prime_sampling": core.sampling,
        "external_space": spaces,
    });
    if let Some(lp) = lower_prov {
        for f in ["lower_store_sha256", "producer_report_sha256", "producer_report_pin"] {
            p[f] = lp[f].clone();
        }
    }
    // A restricted step's store states its scope (`full` writes nothing: today's bytes)
    core.scope.stamp(&mut p);
    // An order joined from two campaigns names both verdicts and the proof (one campaign writes nothing)
    if let Some(join) = &core.join {
        p["join"] = join.clone();
    }
    Ok((p, allow))
}

/// The empty lower store of an order-1 step (step 8's tree side reads it; step 13's source is read back from a store
/// cloned from it): [`OrderStore::for_model`], so a symbolic model's store carries its multiplicity's symbol
/// (`generations`) and `restore::source`'s read-back (`OrderStore::from_json`, whose header check compares it) agrees;
/// on a numeric model it equals `OrderStore::new(model name, T)` (as compose.rs builds the composition).
///
/// # Errors
///
/// The store's refusals.
pub(crate) fn order_one_lower(model: &crate::spec::Model, t: u32) -> Result<OrderStore, crate::store::StoreError> {
    OrderStore::for_model(model, t)
}

/// For a step's report: its sampling (the step's own, `sampling`) and the offsets of every producer of its
/// store, sorted, each once: its own (`sampling.prime_offset`) and, at `l >= 2`, those its admitted lower report
/// states ([`super::admission::producer_offsets_of`] on `order_l::lower_provenance`'s `producer_provenance`).
///
/// # Errors
///
/// `ProducerFieldsMissing`, `Layer` (`UnsupportedPrimeOffset`), as [`super::admission::producer_offsets_of`].
pub(crate) fn step_offsets(sampling: &Value, lower: Option<&AdmittedLower>) -> Res<(Value, Vec<usize>)> {
    let own = super::admission::stated_offset(&sampling["prime_offset"], "sampling.prime_offset (the step's own)")?;
    let mut out = std::collections::BTreeSet::from([own]);
    if let Some(a) = lower {
        let (_, below) =
            super::admission::producer_offsets_of(&a.provenance()["producer_provenance"], u64::from(a.order()))?;
        out.extend(below);
    }
    Ok((sampling.clone(), out.into_iter().collect()))
}

/// Steps 15 and 16 over a closed order: the gate, the store's provenance, the report.
///
/// # Errors
///
/// The gate's refusals; the provenance's.
pub(crate) fn finish(l: u32, core: &Core<'_>, dec: &Decider<'_>, closed: Closed, mut ev: Value) -> Result<StepOutput, Refused> {
    let (gate, certificates, limits) =
        release_with(core, dec, closed.fitted_keys, closed.fits_guarded).map_err(|e| at(e, &ev))?;
    // `--provisional-direct` only: step 15's limits, onto the ONE documented_limits array
    push_limits(&mut ev, &limits);
    let (prov, allow) = provenance(l, core).map_err(|e| at(e, &ev))?;
    let mut store = closed.store;
    store.set_provenance(prov.clone());
    let mut checks = checks_by_name(l, core.target, core.space, core.symbolic, &closed.passed);
    checks.extend(scope_checks(&core.scope));
    let not_applicable: Vec<Value> = checks.iter().filter(|c| c["status"] == "not_applicable").cloned().collect();
    let mut report_prov = prov;
    report_prov["inputs_allow_final"] = json!(allow);
    // The report states the step's sampling and every producer offset of its store for the writer
    // (`order_l::producer_offsets`); additive (the store above keeps `prime_sampling` only, its bytes unchanged;
    // both keys are `PROVENANCE_REPORT_ONLY`, so check 6 at the next order compares as before)
    let (sampling, offsets) = step_offsets(&core.sampling, core.lower).map_err(|e| at(e, &ev))?;
    report_prov["sampling"] = sampling;
    report_prov["producer_offsets"] = json!(offsets);
    ev["order"] = json!(l);
    ev["target"] = json!(core.target);
    ev["producer"] = json!(PRODUCER);
    ev["value_form"] = json!(VALUE_FORM);
    ev[crate::direct::OPTION_FIELD] = json!(core.option.label());
    ev["direct"] = json!({"value_form": VALUE_FORM, crate::direct::OPTION_FIELD: core.option.label(), "external_space": core.space.as_str()});
    ev["binding"] = json!({"kind": core.binding.0.report_kind(), "pin": core.binding.1});
    ev["producer_fields"] = json!(core.fields);
    ev["provenance"] = report_prov;
    ev["checks"] = json!(checks);
    ev["not_applicable"] = json!(not_applicable);
    ev["x_l_sha256"] = json!(closed.input.digest);
    // The scope in every report (`full` included) and whether stage 4 was checked
    ev["stage_scope"]["stage4_checked"] = json!(core.scope.scope.checks_stage4());
    ev["decisions"] = dec.ledger.report();
    ev["gate"] = gate;
    ev["store"] = json!({"entries": store.entries().iter().map(|e| e.name.clone()).collect::<Vec<_>>(), "sha256": null});
    ev["certificates"] = json!({"records": certificates.len(), "sha256": null});
    // every check passed (each refusal is an error, by name)
    ev["pass"] = json!(true);
    Ok(StepOutput { report: ev, store: Some(store), certificates })
}

/// THE direct step of order `l`: under the module's lock (taken ONCE) and a certificate scope, steps 0 to 5
/// ([`read_step`]), then (unless `admission_only`) steps 6 to 16. It writes no file.
///
/// # Errors
///
/// Every refusal by name, with the evidence gathered up to it ([`Refused`]).
pub fn step(inp: &DirectStepInputs<'_>) -> Result<StepOutput, Refused> {
    let _lock = serial();
    let _scope = certificate::ScopeGuard::hold();
    #[cfg(test)]
    if super::decide::test_double::step_reentry_is_on() {
        // THE MUTANT (unit tests only): a public locking entry under the step's lock
        let none = std::path::Path::new("/nonexistent/dc_step_mutant");
        let lower = crate::mu_ladder::order_l::LowerInput { store: none, producer: none, producer_pin: "" };
        let _ = super::admit_lower(inp.model, &lower, 2, 2, inp.option, &[]);
    }
    let total = Instant::now();
    let mut out = read_and_close(
        inp,
        total,
        |ctx, core, mut ev| {
            ev["stopped"] = json!("after the reading and the admissions (admission_only): no fit, no solve, no store");
            let dec = Decider::new(ctx.model, &producer_scope_step(inp.order, inp.target));
            let (gate, certificates, _) = release_with(core, &dec, [0, 0], false).map_err(|e| at(e, &ev))?;
            ev["gate"] = gate;
            ev["provenance"] = json!({"inputs_allow_final": false});
            // the admissions passed (every refusal is an error); nothing was fitted
            ev["pass"] = json!(true);
            Ok(StepOutput { report: ev, store: None, certificates })
        },
        |_, core, dec, closed, ev| finish(inp.order, core, dec, closed, ev),
    )?;
    if !inp.admission_only {
        out.report["seconds_total"] = json!(total.elapsed().as_secs_f64());
    }
    Ok(out)
}

/// Steps 0 to 13 of the direct step under the caller's lock and certificate scope ([`read_step`], the closing core's
/// [`Core`] and class data, [`close_order`]), then `then` over the closed order (the step: [`finish`]; the post-solve
/// stage-4 check: its own comparison and decision). With `admission_only`, `admitted` after the reading instead.
///
/// # Errors
///
/// Every refusal by name, with the evidence gathered up to it ([`Refused`]).
pub(crate) fn read_and_close<R>(
    inp: &DirectStepInputs<'_>,
    total: Instant,
    admitted: impl FnOnce(&OrderContext<'_>, &Core<'_>, Value) -> Result<R, Refused>,
    then: impl FnOnce(&OrderContext<'_>, &Core<'_>, &mut Decider<'_>, Closed, Value) -> Result<R, Refused>,
) -> Result<R, Refused> {
    let scope = producer_scope_step(inp.order, inp.target);
    read_and_bind(inp, total, &scope, admitted, |ctx, data, core, dec, mut ev| {
        let closed = close_order(ctx, data, core, dec, &mut ev)?;
        then(ctx, core, dec, closed, ev)
    })
}

/// Steps 0 to 5 of the direct step under the caller's lock and certificate scope ([`read_step`]), the closing core's
/// [`Core`], the bound class data (the classes the plan proves empty stamped, the key-text bound) and the step's
/// decider under the certificate scope `cert_scope`, then `closer` over them: [`read_and_close`]'s [`close_order`] (the
/// direct step, the post-solve stage-4 check; [`producer_scope_step`]). With `admission_only`, `admitted` after the
/// reading instead.
///
/// # Errors
///
/// Every refusal by name, with the evidence gathered up to it ([`Refused`]).
pub(crate) fn read_and_bind<R>(
    inp: &DirectStepInputs<'_>,
    total: Instant,
    cert_scope: &str,
    admitted: impl FnOnce(&OrderContext<'_>, &Core<'_>, Value) -> Result<R, Refused>,
    closer: impl FnOnce(&OrderContext<'_>, &dyn ClassData, &Core<'_>, &mut Decider<'_>, Value) -> Result<R, Refused>,
) -> Result<R, Refused> {
    let read = read_step(inp)?;
    let Read { ctx, bound, settled, key_text, evidence, lower, run_model, report, binding, fields, scope, .. } = read;
    let mut ev = report;
    ev["seconds_reading"] = json!(total.elapsed().as_secs_f64());
    let core = Core {
        target: inp.target,
        option: inp.option,
        space: evidence.ghost_one,
        lower: lower.as_ref(),
        run_model: run_model.as_ref(),
        binding: (binding.kind(), inp.binding.pin.to_owned()),
        join: super::second::digests(inp),
        sampling: ev["sampling"].clone(),
        fields,
        symbolic: is_symbolic(ctx.model),
        provisional: inp.provisional,
        scope,
    };
    if inp.admission_only {
        return admitted(&ctx, &core, ev);
    }
    // The order-3 closing is refused here, after the reading and the admissions, so that the refusal carries their
    // evidence (binding, records, run evidence, lower store, M13)
    tree_terms_reviewed(inp.order).map_err(|e| at(e, &ev))?;
    // A symbolic model closes on the same path (the graded route in the solve, step 11); step 14 is recorded `owed`
    // by name ([`checks_by_name`]) the classes the plan proves empty, stamped by ghost number; ghost one in the
    // VERIFIED declared space (step 3)
    let empty: Vec<Vec<String>> = settled.proved_empty.iter().map(|(c, _)| c.clone()).collect();
    let stamp = super::diagnostic::EmptyStamp::Direct { option: inp.option, ghost_one: evidence.ghost_one };
    let with_empty = super::diagnostic::WithProvedEmpty::new(ctx.model, &bound, &empty, inp.order, stamp)
        .map_err(|e| at(e, &ev))?;
    let bare = crate::laurent_data::LaurentData::new(&with_empty, inp.order, &ctx.space)
        .map_err(|e| at(layer("the class data", e), &ev))?;
    let data = crate::orders::KeyTextData { data: &bare, bound: key_text };
    let mut dec = Decider::new(ctx.model, cert_scope);
    closer(&ctx, &data, &core, &mut dec, ev)
}

#[cfg(test)]
mod tests;
