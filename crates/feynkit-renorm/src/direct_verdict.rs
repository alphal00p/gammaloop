//! THE direct end-gate verdict `gamma5-groups-gate-verdict/3`: its constants and its ONE typed admission,
//! [`DirectVerdict::admit`].
//!
//! - The writer is the end gate (`gammaloop-renorm-forest`, `groups_gate::gate_run`). It writes a `/3` EXACTLY when
//!   the run's settings are verified (their sha256 is the sealed one) and declare the direct method by the engine's own
//!   settings type, on a pass and on a refusal; every other run gets the base `/2`, unchanged.
//! - A `/3` holds the `/2` fields and [`DIRECT_SCHEME`], `direct_option`, `not_computed` (the typed C12 entry, never
//!   credited), `limits` (it CONTAINS the three [`DIRECT_LIMITS`] sentences), `direct_records` and
//!   `direct_run_evidence` (the two attestations; `null` unless the gate would pass).
//! - Every reader of a `/3` admits it here, with the option of ITS OWN verified source (`Some`): the gate's status
//!   (`groups_status::gate_state_in`) and the qualification's readers. Only the direct closing's `admit_verdict` passes
//!   `None`; the direct closing's step then compares the option itself. `None` is never a skip of the nested option:
//!   the nested `direct_records.direct_option` always equals the outer one.
//! - Strict decoding: the document is decoded into typed structs, so a member of a decoded object that occurs twice is
//!   refused before any value is used.
//! - NO counts cross-check: neither `refusals.len()` nor any count of `direct_records` or `not_computed` is compared
//!   with another count. A refusal's names and total are the keys of `refusals_by_name` and `refusals_total`.

use std::collections::{BTreeMap, BTreeSet};

use serde::Deserialize;
use serde_json::Value;

use crate::direct_admission::{C12NotComputed, DirectOptionLabel};

/// The format of a direct verdict.
pub const DIRECT_VERDICT_FORMAT: &str = "gamma5-groups-gate-verdict/3";

/// The scheme a direct verdict names (`scheme`; the engine's `UvLorentzScheme::BmhvDirect` tag).
pub const DIRECT_SCHEME: &str = "bmhv_direct";

/// The check whose typed reason a direct verdict states in `not_computed` (never credited).
pub const C12_CHECK: &str = "C12";

/// The three limits every direct verdict states (`limits` CONTAINS them byte for byte; further entries are allowed). Accepted
/// verdicts hold them: another text needs a new format.
pub const DIRECT_LIMITS: [&str; 3] = [
    "In the direct scheme nothing inside this gate stands for check C12 (it reads the evanescent tag, which the direct \
     scheme does not produce); outside the gate its coverage is the two-loop qualification in both forms and, at \
     three loops, the full-form sample the leads will instruct.",
    "The writer receipts (D-21 point 7) are not covered by this verdict.",
    "The settings file, like the model and the plan, is verified at freeze, at worker open and by this gate offline; \
     between a worker's open and its engine's start the engine reads it by path, and a replacement within that window \
     is not detected before the engine starts.",
];

/// The document is not a well-formed direct verdict (its detail says which member).
pub const DIRECT_VERDICT_MALFORMED: &str = "DirectVerdictMalformed";
/// An option of the document differs from the caller's verified option, or the nested option from the outer one.
pub const DIRECT_OPTION_MISMATCH: &str = "DirectOptionMismatch";
/// A pass without both attestations (`direct_records`, `direct_run_evidence`); the detail says which.
pub const DIRECT_ATTESTATION_MISSING: &str = "DirectAttestationMissing";

/// The closed list of the admission's refusal names.
pub const ADMIT_REFUSALS: [&str; 3] = [DIRECT_VERDICT_MALFORMED, DIRECT_OPTION_MISMATCH, DIRECT_ATTESTATION_MISSING];

/// A refusal of the admission: its name (one of [`ADMIT_REFUSALS`]) and what it saw.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AdmitRefusal {
    pub name: &'static str,
    pub detail: String,
}

impl std::fmt::Display for AdmitRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.name, self.detail)
    }
}

impl std::error::Error for AdmitRefusal {}

/// What an admitted direct verdict says.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DirectOutcome {
    /// `verdict: pass`, with no refusal in `refusals`, `refusals_total` or `refusals_by_name`.
    Pass,
    /// `verdict: refused`: the keys of `refusals_by_name` and `refusals_total`.
    Refused { names: BTreeSet<String>, total: u64 },
}

/// The gate's own attestation of a would-be pass (`direct_records`): the run's bindings, NON-optional, and the option.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DirectRecords {
    pub run_id: String,
    pub plan_sha256: String,
    pub barrier_sha256: String,
    pub outputs_digest: String,
    pub direct_option: DirectOptionLabel,
}

/// An admitted direct verdict. It ALWAYS carries its own typed option.
#[derive(Debug, Clone, PartialEq)]
pub struct DirectVerdict {
    pub option: DirectOptionLabel,
    pub outcome: DirectOutcome,
    pub attempt: String,
    /// The top-level bindings: `None` where a genuine early refusal has none.
    pub run_id: Option<String>,
    pub plan_sha256: Option<String>,
    pub barrier_sha256: Option<String>,
    pub outputs_digest: Option<String>,
    /// `Some` on a pass (required there), `None` otherwise.
    pub direct_records: Option<DirectRecords>,
    /// The direct closing's evidence object, untyped here: its validator is the direct closing's.
    /// `Some` on a pass.
    pub direct_run_evidence: Option<Value>,
}

#[derive(Deserialize)]
struct Doc {
    format: String,
    verdict: String,
    attempt: String,
    run_id: Option<String>,
    plan_sha256: Option<String>,
    barrier_sha256: Option<String>,
    outputs_digest: Option<String>,
    counted: Counted,
    refusals_by_name: BTreeMap<String, u64>,
    refusals_total: u64,
    refusals: Vec<Value>,
    classes: Vec<ClassEntry>,
    scheme: String,
    direct_option: String,
    not_computed: Vec<NotComputedEntry>,
    limits: Vec<String>,
    direct_records: Option<RecordsDoc>,
    direct_run_evidence: Option<Value>,
}

#[derive(Deserialize)]
struct Counted {
    witnesses_computed: u64,
    witnesses_not_applicable: u64,
    witnesses_by_outcome: BTreeMap<String, u64>,
}

#[derive(Deserialize)]
struct ClassEntry {
    witnesses_computed: Option<u64>,
}

#[derive(Deserialize)]
struct NotComputedEntry {
    check: String,
    not_computed: String,
}

#[derive(Deserialize)]
struct RecordsDoc {
    run_id: String,
    plan_sha256: String,
    barrier_sha256: String,
    outputs_digest: String,
    direct_option: String,
}

fn malformed(detail: impl Into<String>) -> AdmitRefusal {
    AdmitRefusal { name: DIRECT_VERDICT_MALFORMED, detail: detail.into() }
}

fn mismatch(detail: impl Into<String>) -> AdmitRefusal {
    AdmitRefusal { name: DIRECT_OPTION_MISMATCH, detail: detail.into() }
}

/// Whether `s` is a sha256 in lower-case hexadecimal (64 digits).
pub fn is_sha256_hex(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

impl DirectVerdict {
    /// THE admission of a direct verdict's bytes (module documentation). `expected`: the option of the caller's own
    /// verified source; `None` only from the direct closing's `admit_verdict`, whose step compares the option
    /// itself.
    ///
    /// # Errors
    ///
    /// [`DIRECT_VERDICT_MALFORMED`], [`DIRECT_OPTION_MISMATCH`] or [`DIRECT_ATTESTATION_MISSING`], with what it saw.
    pub fn admit(bytes: &[u8], expected: Option<DirectOptionLabel>) -> Result<DirectVerdict, AdmitRefusal> {
        let d: Doc = serde_json::from_slice(bytes).map_err(|e| malformed(format!("not a direct verdict: {e}")))?;
        if d.format != DIRECT_VERDICT_FORMAT {
            return Err(malformed(format!("format {:?}, not {DIRECT_VERDICT_FORMAT}", d.format)));
        }
        if d.scheme != DIRECT_SCHEME {
            return Err(malformed(format!("scheme {:?}, not {DIRECT_SCHEME}", d.scheme)));
        }
        let option = DirectOptionLabel::from_label(&d.direct_option)
            .ok_or_else(|| malformed(format!("direct_option {:?} is neither A nor C", d.direct_option)))?;
        if let Some(want) = expected.filter(|want| *want != option) {
            return Err(mismatch(format!("direct_option {}, the verified option is {}", option.label(), want.label())));
        }
        let nested = match &d.direct_records {
            None => None,
            Some(r) => Some(DirectOptionLabel::from_label(&r.direct_option).ok_or_else(|| {
                malformed(format!("direct_records.direct_option {:?} is neither A nor C", r.direct_option))
            })?),
        };
        if let Some(n) = nested.filter(|n| *n != option) {
            return Err(mismatch(format!(
                "direct_records.direct_option {}, the verdict's direct_option is {}",
                n.label(),
                option.label()
            )));
        }
        if !d.not_computed.iter().any(|e| e.check == C12_CHECK) {
            return Err(malformed(format!("not_computed holds no {C12_CHECK} entry")));
        }
        for e in d.not_computed.iter().filter(|e| e.check == C12_CHECK) {
            if C12NotComputed::from_label(&e.not_computed).is_none() {
                return Err(malformed(format!("the {C12_CHECK} entry's not_computed {:?} is no typed reason", e.not_computed)));
            }
        }
        if let Some(missing) = DIRECT_LIMITS.iter().find(|l| !d.limits.iter().any(|x| x == *l)) {
            return Err(malformed(format!("limits lacks the sentence {missing:?}")));
        }
        for (name, value) in
            [("plan_sha256", &d.plan_sha256), ("barrier_sha256", &d.barrier_sha256), ("outputs_digest", &d.outputs_digest)]
        {
            if let Some(v) = value.as_deref().filter(|v| !is_sha256_hex(v)) {
                return Err(malformed(format!("{name} {v:?} is not a sha256")));
            }
        }
        let outcome = match d.verdict.as_str() {
            "pass" => {
                if !d.refusals.is_empty() || d.refusals_total != 0 || !d.refusals_by_name.is_empty() {
                    return Err(malformed(format!(
                        "a pass with refusals ({} listed, total {}, names {:?})",
                        d.refusals.len(),
                        d.refusals_total,
                        d.refusals_by_name.keys().collect::<Vec<_>>()
                    )));
                }
                let classes_witnessed = d.classes.iter().filter(|c| c.witnesses_computed.unwrap_or(0) != 0).count();
                if d.counted.witnesses_computed != 0
                    || d.counted.witnesses_not_applicable != 0
                    || d.counted.witnesses_by_outcome.values().any(|n| *n != 0)
                    || classes_witnessed != 0
                {
                    return Err(malformed(format!(
                        "a direct pass with witnesses (computed {}, not applicable {}, by outcome {:?}, {} classes)",
                        d.counted.witnesses_computed,
                        d.counted.witnesses_not_applicable,
                        d.counted.witnesses_by_outcome,
                        classes_witnessed
                    )));
                }
                let missing: Vec<&str> = [
                    ("direct_records", d.direct_records.is_none()),
                    ("direct_run_evidence", d.direct_run_evidence.as_ref().is_none_or(Value::is_null)),
                ]
                .into_iter()
                .filter_map(|(k, gone)| gone.then_some(k))
                .collect();
                if !missing.is_empty() {
                    return Err(AdmitRefusal {
                        name: DIRECT_ATTESTATION_MISSING,
                        detail: format!("a pass without {}", missing.join(" and ")),
                    });
                }
                let r = d.direct_records.as_ref().expect("checked above");
                for (name, inner, outer) in [
                    ("run_id", &r.run_id, &d.run_id),
                    ("plan_sha256", &r.plan_sha256, &d.plan_sha256),
                    ("barrier_sha256", &r.barrier_sha256, &d.barrier_sha256),
                    ("outputs_digest", &r.outputs_digest, &d.outputs_digest),
                ] {
                    if inner.is_empty() || outer.as_deref() != Some(inner.as_str()) {
                        return Err(malformed(format!(
                            "direct_records.{name} {inner:?}, the verdict's {name} is {outer:?}"
                        )));
                    }
                    if name != "run_id" && !is_sha256_hex(inner) {
                        return Err(malformed(format!("direct_records.{name} {inner:?} is not a sha256")));
                    }
                }
                DirectOutcome::Pass
            }
            "refused" => {
                if d.refusals_by_name.is_empty() || d.refusals_total == 0 {
                    return Err(malformed(format!(
                        "a refusal without names or total (names {:?}, total {})",
                        d.refusals_by_name.keys().collect::<Vec<_>>(),
                        d.refusals_total
                    )));
                }
                DirectOutcome::Refused { names: d.refusals_by_name.keys().cloned().collect(), total: d.refusals_total }
            }
            other => return Err(malformed(format!("verdict {other:?} is neither pass nor refused"))),
        };
        let direct_records = match (&outcome, d.direct_records) {
            (DirectOutcome::Pass, Some(r)) => Some(DirectRecords {
                run_id: r.run_id,
                plan_sha256: r.plan_sha256,
                barrier_sha256: r.barrier_sha256,
                outputs_digest: r.outputs_digest,
                direct_option: nested.expect("parsed above"),
            }),
            _ => None,
        };
        let direct_run_evidence =
            if outcome == DirectOutcome::Pass { d.direct_run_evidence.filter(|v| !v.is_null()) } else { None };
        Ok(DirectVerdict {
            option,
            outcome,
            attempt: d.attempt,
            run_id: d.run_id,
            plan_sha256: d.plan_sha256,
            barrier_sha256: d.barrier_sha256,
            outputs_digest: d.outputs_digest,
            direct_records,
            direct_run_evidence,
        })
    }
}
