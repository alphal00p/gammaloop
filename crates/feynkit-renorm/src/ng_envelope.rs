//! The `N_g` envelope of one order, BOUND to its solve and to its EVIDENCE (step 14 and admission check 9).
//!
//! The envelope is the canonical JSON [`ENVELOPE_SCHEMA`] of `{order, graded_report, covariance_verdicts}` (the
//! graded report of the `N_g` solve as `GradedReport::to_json` writes it, and the flavour-covariance verdicts of the
//! solve's slots) together with what binds it to the ACTUAL solve of that order:
//!
//! - `solve_input_sha256`: the sha256 of the solve's input `X_l` (the producer report's digest);
//! - `slots`: every slot `<entry>|<key>` of the entries the solve of order `l` writes ([`solve_entries`]: DERIVED
//!   from the order and the store's target by the store contract, never a caller's list), each with the sha256 of its
//!   coefficient's canonical text, a zero slot included (the store keeps a zero as a zero functional: a STRUCTURAL
//!   ZERO);
//! - `zero_slots`: the slots whose coefficient is zero (listed, so that a structural zero is covered by name);
//! - `powers`: the powers `k` of `N_g` the GRADED REPORT covers ([`graded_coverage`]: derived from the report's own
//!   per-power results, never stated beside them), which must be `0..=order`;
//! - `covariance_verdicts`: one verdict per REQUIRED covariance slot ([`required_covariance`]: every slot of the
//!   solve's entries at each of its dimensions), a slot stored as zero by the explicit zero verdict.
//!
//! Neither payload may be null or of another shape. [`NgEnvelope::bind`] derives the coverage from the evidence and
//! refuses incomplete evidence; [`NgEnvelope::from_json`] reads the record back. Every refusal is
//! [`RefusalName::NgEvidenceMismatch`].
//!
//! The envelope is a RECORD only. Nothing admits a store or a result by it; an `N_g` result is admitted only by the
//! reader of the result file ([`crate::d18_result`]), whose const of admitted results is empty.
//!
//! PROVIDER HELPERS (what the producer of the evidence calls; the code is consumed, not changed): [`solve_entries`],
//! [`covariance_dimensions`], [`covariance_key`], [`required_covariance`], [`covariance_verdict`] (a slot checked by
//! `flavour_checks::covariance` at one dimension), [`zero_slot_verdict`] (a slot stored as zero), [`graded_coverage`]
//! (the powers `GradedReport::to_json` covers) and [`NgEnvelope::bind`].

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use symbolica::atom::AtomCore;

use crate::certificate::{GateRefusal, RefusalName, sha256_hex};
use crate::flavour_checks::FlavourCheck;
use crate::store::{OrderStore, key_text};

/// The schema of the envelope (the coverage derived from the evidence, the covariance verdicts per slot).
pub const ENVELOPE_SCHEMA: &str = "gamma5-ng-envelope/2";

/// The schema, whose power list and entry list stood beside the evidence: refused by name.
pub const ENVELOPE_SCHEMA_R6: &str = "gamma5-ng-envelope/1";

/// The envelope of one order (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NgEnvelope {
    /// The order `l`.
    pub order: u32,
    /// The graded report of the `N_g` solve, as its producer writes it.
    pub graded_report: Value,
    /// The flavour-covariance verdicts, one per required covariance slot ([`covariance_key`]).
    pub covariance_verdicts: Value,
    /// The sha256 of the solve's input `X_l`.
    pub solve_input_sha256: String,
    /// Every slot `<entry>|<key>` of the solve's entries, with the sha256 of its coefficient's canonical text.
    pub slots: BTreeMap<String, String>,
    /// The slots whose coefficient is zero (structural zeros), sorted.
    pub zero_slots: Vec<String>,
    /// The powers `k` of `N_g` the graded report covers, ascending.
    pub powers: Vec<u32>,
}

fn mismatch(detail: String) -> GateRefusal {
    GateRefusal {
        name: RefusalName::NgEvidenceMismatch,
        identity: None,
        detail,
    }
}

fn kind(v: &Value) -> &'static str {
    match v {
        Value::Null => "null",
        Value::Bool(_) => "a boolean",
        Value::Number(_) => "a number",
        Value::String(_) => "a string",
        Value::Array(_) => "a list",
        Value::Object(_) => "an object",
    }
}

/// The entries the solve of order `order` writes into a store of target `target` (steps 13 and 14, check 9): the
/// counterterms `deltaS<l>` and `DeltaS<l>`, and the source `a<l>` while `l < T`. The envelope's entry set is
/// derived from these two numbers alone.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::ng_envelope::solve_entries;
///
/// assert_eq!(solve_entries(1, 2), ["deltaS1", "DeltaS1", "a1"]);
/// assert_eq!(solve_entries(2, 2), ["deltaS2", "DeltaS2"]);
/// ```
pub fn solve_entries(order: u32, target: u32) -> Vec<String> {
    let mut out = vec![format!("deltaS{order}"), format!("DeltaS{order}")];
    if order < target {
        out.push(format!("a{order}"));
    }
    out
}

/// The dimensions of the covariance check of a slot of `entry`: `4` for `DeltaS<l>` (four-dimensional by
/// construction), the rule-1 deciding dimensions `6` and `8` for `deltaS<l>` and `a<l>`.
pub fn covariance_dimensions(entry: &str) -> &'static [usize] {
    if entry.starts_with("DeltaS") {
        &[4]
    } else {
        &[6, 8]
    }
}

/// The key of the covariance verdict of the slot `slot` (`<entry>|<key>`, as [`store_slots`] names it) at
/// `dimension`: `<entry>|<key>|D<dimension>`.
pub fn covariance_key(slot: &str, dimension: usize) -> String {
    format!("{slot}|D{dimension}")
}

/// PROVIDER HELPER: the verdict of a slot checked by `flavour_checks::covariance` at one dimension (the outcome over
/// the slot's classes): `{"classes", "nonzero", "failed"}`.
pub fn covariance_verdict(check: &FlavourCheck) -> Value {
    json!({
        "classes": check.classes,
        "nonzero": check.nonzero,
        "failed": check.failed,
    })
}

/// PROVIDER HELPER: the EXPLICIT verdict of a slot stored as zero (a structural zero has no class to check:
/// `covariance` refuses it; the contract counts it, never passes it): `{"zero": true}`.
pub fn zero_slot_verdict() -> Value {
    json!({"zero": true})
}

/// The slots of the named entries of `store` (`<entry>|<key>` -> sha256 of the coefficient's canonical text) and the
/// zero slots among them.
///
/// # Errors
///
/// `NgEvidenceMismatch` for an entry the store does not hold.
pub fn store_slots(
    store: &OrderStore,
    entries: &[String],
) -> Result<(BTreeMap<String, String>, Vec<String>), GateRefusal> {
    let mut slots = BTreeMap::new();
    let mut zeros = BTreeSet::new();
    for name in entries {
        let e = store
            .entry(name)
            .ok_or_else(|| mismatch(format!("the entry {name} is not in the store")))?;
        for k in e.keys() {
            let slot = format!("{name}|{}", key_text(k));
            let f = e.coefficient(k);
            if f.is_zero() {
                zeros.insert(slot.clone());
            }
            let text = f.density().expression().to_canonical_string();
            slots.insert(slot, sha256_hex(text.as_bytes()));
        }
    }
    Ok((slots, zeros.into_iter().collect()))
}

/// The slots of the entries the solve of order `order` writes ([`solve_entries`] at the store's target).
fn solve_slots(
    order: u32,
    store: &OrderStore,
) -> Result<(BTreeMap<String, String>, Vec<String>), GateRefusal> {
    let entries = solve_entries(order, store.target());
    store_slots(store, &entries).map_err(|e| {
        mismatch(format!(
            "{} (the solve of order {order} at target {} writes {entries:?})",
            e.detail,
            store.target()
        ))
    })
}

/// The covariance verdicts an envelope of order `order` must carry for `store`: every slot of the solve's entries
/// at each of its dimensions ([`covariance_key`] -> whether the slot is stored as zero).
///
/// # Errors
///
/// `NgEvidenceMismatch` for an entry of the solve the store does not hold.
pub fn required_covariance(
    order: u32,
    store: &OrderStore,
) -> Result<BTreeMap<String, bool>, GateRefusal> {
    let (slots, zeros) = solve_slots(order, store)?;
    let mut out = BTreeMap::new();
    for slot in slots.keys() {
        let entry = slot.split('|').next().unwrap_or_default();
        for d in covariance_dimensions(entry) {
            out.insert(covariance_key(slot, *d), zeros.contains(slot));
        }
    }
    Ok(out)
}

/// The powers of `N_g` a graded report covers, DERIVED from its own results (`GradedReport::to_json`: per power its
/// `power`, `unique` and `stages`, each stage `consistent`): a power is covered when its certificate has a stage,
/// every stage is consistent and the power is unique (the solve refuses otherwise).
///
/// # Errors
///
/// `NgEvidenceMismatch`: a report that is null or not a report, without its list of powers; a certificate without its
/// power or stages, with a stage not consistent or not unique; a power certified twice.
pub fn graded_coverage(graded_report: &Value) -> Result<Vec<u32>, GateRefusal> {
    let powers = graded_report
        .as_object()
        .ok_or_else(|| {
            mismatch(format!(
                "the graded report is {}, not a report",
                kind(graded_report)
            ))
        })?
        .get("powers")
        .and_then(Value::as_array)
        .ok_or_else(|| mismatch("the graded report has no list of powers".into()))?;
    let mut seen = BTreeSet::new();
    for p in powers {
        let k = p
            .get("power")
            .and_then(Value::as_u64)
            .and_then(|k| u32::try_from(k).ok())
            .ok_or_else(|| {
                mismatch(format!(
                    "a power certificate of the graded report has no power: {p}"
                ))
            })?;
        let stages = p
            .get("stages")
            .and_then(Value::as_array)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| mismatch(format!("the graded report's power {k} has no stage")))?;
        if let Some(s) = stages
            .iter()
            .find(|s| s.get("consistent") != Some(&Value::Bool(true)))
        {
            return Err(mismatch(format!(
                "the graded report's power {k}: the stage {} is not consistent",
                s.get("stage").unwrap_or(&Value::Null)
            )));
        }
        if p.get("unique") != Some(&Value::Bool(true)) {
            return Err(mismatch(format!(
                "the graded report's power {k} is not unique"
            )));
        }
        if !seen.insert(k) {
            return Err(mismatch(format!(
                "the graded report certifies the power {k} twice"
            )));
        }
    }
    Ok(seen.into_iter().collect())
}

fn check_powers(order: u32, powers: &[u32]) -> Result<(), GateRefusal> {
    let want: Vec<u32> = (0..=order).collect();
    if powers != want.as_slice() {
        return Err(mismatch(format!(
            "the graded report covers the powers {powers:?} of N_g, the order needs {want:?}"
        )));
    }
    Ok(())
}

fn check_covariance(
    verdicts: &Value,
    required: &BTreeMap<String, bool>,
) -> Result<(), GateRefusal> {
    let v = verdicts.as_object().ok_or_else(|| {
        mismatch(format!(
            "the covariance verdicts are {}, not an object of verdicts",
            kind(verdicts)
        ))
    })?;
    if let Some(k) = required.keys().find(|k| !v.contains_key(k.as_str())) {
        return Err(mismatch(format!("the covariance slot {k} has no verdict")));
    }
    if let Some(k) = v.keys().find(|k| !required.contains_key(k.as_str())) {
        return Err(mismatch(format!(
            "the covariance verdict {k} is not a slot of the solve"
        )));
    }
    for (k, zero) in required {
        let w = v.get(k.as_str()).unwrap_or(&Value::Null);
        if *zero {
            if *w != zero_slot_verdict() {
                return Err(mismatch(format!(
                    "the covariance slot {k} is stored as zero; its verdict is not the explicit zero verdict: {w}"
                )));
            }
            continue;
        }
        let classes = w.get("classes").and_then(Value::as_u64);
        let nonzero = w.get("nonzero").and_then(Value::as_u64);
        let failed = w.get("failed").and_then(Value::as_array);
        match (classes, nonzero, failed) {
            (Some(c), Some(_), Some(f)) if c > 0 && f.is_empty() => {}
            (Some(c), Some(_), Some(f)) if c > 0 => {
                return Err(mismatch(format!(
                    "the covariance slot {k} fails in {} of its {c} classes",
                    f.len()
                )));
            }
            _ => {
                return Err(mismatch(format!(
                    "the covariance slot {k}'s verdict is not the verdict of a checked slot: {w}"
                )));
            }
        }
    }
    Ok(())
}

impl NgEnvelope {
    /// The envelope of the solve of order `order`: its graded report and covariance verdicts, the digest of its input
    /// `X_l`, and the slots of the entries the solve wrote ([`solve_entries`]), read from the store it wrote them to.
    /// The powers are the graded report's coverage ([`graded_coverage`]); incomplete evidence is refused here.
    ///
    /// # Errors
    ///
    /// `NgEvidenceMismatch`: an entry of the solve the store does not hold; a graded report that does not cover
    /// `0..=order`; a covariance slot without its verdict, a failing one, a zero slot without its zero verdict.
    pub fn bind(
        order: u32,
        graded_report: Value,
        covariance_verdicts: Value,
        solve_input_sha256: &str,
        store: &OrderStore,
    ) -> Result<Self, GateRefusal> {
        let powers = graded_coverage(&graded_report)?;
        check_powers(order, &powers)?;
        let (slots, zero_slots) = solve_slots(order, store)?;
        check_covariance(&covariance_verdicts, &required_covariance(order, store)?)?;
        Ok(Self {
            order,
            graded_report,
            covariance_verdicts,
            solve_input_sha256: solve_input_sha256.to_owned(),
            slots,
            zero_slots,
            powers,
        })
    }

    /// The JSON form.
    pub fn to_json(&self) -> Value {
        json!({
            "schema": ENVELOPE_SCHEMA,
            "order": self.order,
            "graded_report": self.graded_report,
            "covariance_verdicts": self.covariance_verdicts,
            "solve_input_sha256": self.solve_input_sha256,
            "slots": self.slots,
            "zero_slots": self.zero_slots,
            "powers": self.powers,
        })
    }

    /// The canonical text ([`crate::index_model::canonical_json_bytes`]: keys sorted, no whitespace).
    pub fn canonical_text(&self) -> String {
        String::from_utf8(crate::index_model::canonical_json_bytes(&self.to_json()))
            .expect("canonical JSON is UTF-8")
    }

    /// The sha256 of [`Self::canonical_text`]: the digest a store states.
    pub fn sha256(&self) -> String {
        sha256_hex(self.canonical_text().as_bytes())
    }

    /// Reads the JSON form (every field, of its type; the schema [`ENVELOPE_SCHEMA`]; both payloads objects, never
    /// null).
    ///
    /// # Errors
    ///
    /// `NgEvidenceMismatch` naming the field; an envelope ([`ENVELOPE_SCHEMA_R6`]) by name.
    pub fn from_json(v: &Value) -> Result<Self, GateRefusal> {
        if v["schema"] == ENVELOPE_SCHEMA_R6 {
            return Err(mismatch(format!(
                "an envelope of an earlier form ({ENVELOPE_SCHEMA_R6}) states its powers and entries beside its evidence: refused (bind it again as {ENVELOPE_SCHEMA})"
            )));
        }
        if v["schema"] != ENVELOPE_SCHEMA {
            return Err(mismatch(format!(
                "the envelope's schema is {}, not {ENVELOPE_SCHEMA}",
                v["schema"]
            )));
        }
        let field = |k: &str| -> Result<&Value, GateRefusal> {
            v.get(k)
                .ok_or_else(|| mismatch(format!("the envelope has no {k}")))
        };
        let order = field("order")?
            .as_u64()
            .and_then(|o| u32::try_from(o).ok())
            .ok_or_else(|| mismatch("the envelope's order is not an order".into()))?;
        let solve_input_sha256 = field("solve_input_sha256")?
            .as_str()
            .ok_or_else(|| mismatch("the envelope's solve input is not a digest".into()))?
            .to_owned();
        let slots = field("slots")?
            .as_object()
            .ok_or_else(|| mismatch("the envelope's slots are not an object".into()))?
            .iter()
            .map(|(k, d)| {
                d.as_str()
                    .map(|d| (k.clone(), d.to_owned()))
                    .ok_or_else(|| mismatch(format!("the slot {k}'s digest is not a string")))
            })
            .collect::<Result<BTreeMap<_, _>, _>>()?;
        let zero_slots = field("zero_slots")?
            .as_array()
            .ok_or_else(|| mismatch("the envelope's zero slots are not a list".into()))?
            .iter()
            .map(|s| {
                s.as_str()
                    .map(str::to_owned)
                    .ok_or_else(|| mismatch("a zero slot is not a string".into()))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let powers = field("powers")?
            .as_array()
            .ok_or_else(|| mismatch("the envelope's powers are not a list".into()))?
            .iter()
            .map(|p| {
                p.as_u64()
                    .and_then(|p| u32::try_from(p).ok())
                    .ok_or_else(|| mismatch("a power is not a power".into()))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let graded_report = field("graded_report")?;
        if !graded_report.is_object() {
            return Err(mismatch(format!(
                "the envelope's graded report is {}, not a report",
                kind(graded_report)
            )));
        }
        let covariance_verdicts = field("covariance_verdicts")?;
        if !covariance_verdicts.is_object() {
            return Err(mismatch(format!(
                "the envelope's covariance verdicts are {}, not an object of verdicts",
                kind(covariance_verdicts)
            )));
        }
        Ok(Self {
            order,
            graded_report: graded_report.clone(),
            covariance_verdicts: covariance_verdicts.clone(),
            solve_input_sha256,
            slots,
            zero_slots,
            powers,
        })
    }
}
