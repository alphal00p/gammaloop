//! The evidence of ONE certified prune, as a composed receipt's evidence file and the carriers hold it. There is ONE
//! type for the writer's prune evidence and for the direct closing's ([`PruneEvidence`], the field names
//! `invocation` and `report`, with the binding of its producers' fields), ONE reader ([`PruneEvidence::from_json`],
//! [`PruneEvidence::list_from_bytes`]), ONE canonical text ([`PruneEvidence::list_text`]) and ONE carrier of a prune
//! with its binding ([`BoundPrune`]). Nobody copies either: the step, the direct closing and
//! `writer::receipt::check_prune_evidence` call these.
//!
//! The binding is CHECKED, not declared: `"fields"` needs a non-empty sorted list of producers' fields;
//! `"exact_from_model"` needs `[]` and an input that RECOMPUTES from the model by the named exact source
//! ([`EXACT_SOURCES`], [`crate::brst::exact_source_scope`]). Refusals are `writer::receipt`'s text names (`"<Name>:
//! … (refused)"`): `ReceiptRefused`, `ExactInputMismatch`.

use serde_json::{Value, json};

use super::{Boundary, GateReport, INVOCATION_SCHEMA, Invocation};

/// The CLOSED list of exact sources (C11): an input that derives from the model alone by exact algebra, bound to NO
/// producer field, named here. Today ONE entry, `"brst_breaking"`: the input of the prune of
/// `Brst::breaking_certified` (`Brst::breaking_unpruned`, recomputed by [`crate::brst::exact_source_scope`]). The list
/// changes only by a commit with its test.
pub const EXACT_SOURCES: [&str; 1] = ["brst_breaking"];

/// How a prune's producers' fields are bound (C11).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PruneBinding {
    /// `"fields"`: the invocation's `producer_fields`, NON-EMPTY and sorted, are the fields bound to its input.
    Fields,
    /// `"exact_from_model"`: the input derives from the model alone by the exact source `source` (the
    /// [`EXACT_SOURCES`] element itself, found by lookup); `producer_fields` is `[]` exactly.
    ExactFromModel {
        /// The [`EXACT_SOURCES`] element.
        source: &'static str,
    },
}

/// The evidence of ONE certified prune: its invocation record, the gate's report, and the binding of its producers'
/// fields (C11). JSON: `{"invocation": <gamma5-boundary-invocation/1>, "report": {"obligations", "kept", "holds",
/// "fails"}, "producer_binding": "fields" | "exact_from_model"[, "exact_source": <EXACT_SOURCES>]}`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PruneEvidence {
    /// The invocation record (`boundary` `prune`).
    pub invocation: Invocation,
    /// What the prune's gate found.
    pub report: GateReport,
    /// The binding of the invocation's producers' fields.
    pub binding: PruneBinding,
}

fn refused(what: String) -> String {
    format!("ReceiptRefused: {what} (refused)")
}

fn strings(v: &Value, what: &str) -> Result<Vec<String>, String> {
    v.as_array()
        .ok_or_else(|| refused(format!("{what} is not a list")))?
        .iter()
        .map(|x| {
            x.as_str()
                .map(str::to_owned)
                .ok_or_else(|| refused(format!("{what} holds a non-string")))
        })
        .collect()
}

fn count(v: &Value, k: &str, what: &str) -> Result<usize, String> {
    v[k].as_u64()
        .and_then(|n| usize::try_from(n).ok())
        .ok_or_else(|| refused(format!("{what}'s {k} is missing or not a count")))
}

impl Invocation {
    /// The invocation record from its JSON form ([`Self::to_json`]): every member REQUIRED and typed, the schema
    /// [`INVOCATION_SCHEMA`], the boundary a name of the closed list. Digests are read as strings; their form (64 hex)
    /// is checked by the readers that admit by them (`writer::receipt`).
    ///
    /// # Errors
    ///
    /// `ReceiptRefused: …` naming the member.
    pub fn from_json(v: &Value) -> Result<Self, String> {
        if v["schema"] != INVOCATION_SCHEMA {
            return Err(refused(format!(
                "the invocation's schema {}, not {INVOCATION_SCHEMA}",
                v["schema"]
            )));
        }
        let text = |k: &str| -> Result<String, String> {
            v[k].as_str()
                .map(str::to_owned)
                .ok_or_else(|| refused(format!("the invocation's {k} is missing or not a string")))
        };
        let classes = |k: &str| -> Result<Vec<Vec<String>>, String> {
            v[k].as_array()
                .ok_or_else(|| refused(format!("the invocation's {k} is not a list")))?
                .iter()
                .map(|c| strings(c, &format!("the invocation's {k}")))
                .collect()
        };
        let b = text("boundary")?;
        Ok(Self {
            boundary: Boundary::from_name(&b)
                .ok_or_else(|| refused(format!("the invocation's boundary {b:?}")))?,
            input_sha256: text("input_sha256")?,
            candidates: classes("candidates")?,
            survivors: classes("survivors")?,
            result_sha256: text("result_sha256")?,
            records: count(v, "records", "the invocation")?,
            records_sha256: text("records_sha256")?,
            producer_fields: v["producer_fields"]
                .as_array()
                .ok_or_else(|| {
                    refused("the invocation's producer_fields is missing or not a list".into())
                })?
                .iter()
                .map(|x| {
                    x.as_u64().ok_or_else(|| {
                        refused("the invocation's producer_fields holds a non-integer".into())
                    })
                })
                .collect::<Result<_, _>>()?,
        })
    }
}

impl PruneEvidence {
    /// The JSON form of one entry (the canonical form).
    pub fn to_json(&self) -> Value {
        let mut v = json!({
            "invocation": self.invocation.to_json(),
            "report": {
                "obligations": self.report.obligations,
                "kept": self.report.kept,
                "holds": self.report.holds,
                "fails": self.report.fails,
            },
        });
        match self.binding {
            PruneBinding::Fields => v["producer_binding"] = json!("fields"),
            PruneBinding::ExactFromModel { source } => {
                v["producer_binding"] = json!("exact_from_model");
                v["exact_source"] = json!(source);
            }
        }
        v
    }

    /// ONE entry from its JSON form: the UNTYPED part of C11 (a member missing, a non-array, a binding off the
    /// list, an `exact_source` off [`EXACT_SOURCES`]); no other member is admitted. The typed part is
    /// [`Self::check_shape`]'s.
    ///
    /// # Errors
    ///
    /// `ReceiptRefused: …` naming the member.
    pub fn from_json(v: &Value) -> Result<Self, String> {
        let o = v
            .as_object()
            .ok_or_else(|| refused("a prune evidence entry is not an object".into()))?;
        let binding = match o.get("producer_binding").and_then(Value::as_str) {
            Some("fields") => PruneBinding::Fields,
            Some("exact_from_model") => {
                let s = o
                    .get("exact_source")
                    .and_then(Value::as_str)
                    .ok_or_else(|| {
                        refused("an exact_from_model entry without its exact_source".into())
                    })?;
                PruneBinding::ExactFromModel {
                    source: EXACT_SOURCES.iter().copied().find(|e| *e == s).ok_or_else(|| {
                        refused(format!(
                            "the exact_source {s:?} is not on certificate::EXACT_SOURCES {EXACT_SOURCES:?}"
                        ))
                    })?,
                }
            }
            Some(x) => {
                return Err(refused(format!(
                    "the producer_binding {x:?} is neither \"fields\" nor \"exact_from_model\""
                )));
            }
            None => {
                return Err(refused(
                    "a prune evidence entry without its producer_binding".into(),
                ));
            }
        };
        let allowed: &[&str] = match binding {
            PruneBinding::Fields => &["invocation", "report", "producer_binding"],
            PruneBinding::ExactFromModel { .. } => {
                &["invocation", "report", "producer_binding", "exact_source"]
            }
        };
        if let Some(k) = o.keys().find(|k| !allowed.contains(&k.as_str())) {
            return Err(refused(format!(
                "a prune evidence entry holds the member {k:?}"
            )));
        }
        let invocation = Invocation::from_json(
            o.get("invocation")
                .ok_or_else(|| refused("a prune evidence entry without its invocation".into()))?,
        )?;
        let r = o
            .get("report")
            .filter(|r| r.is_object())
            .ok_or_else(|| refused("a prune evidence entry without its report".into()))?;
        let report = GateReport {
            obligations: count(r, "obligations", "the report")?,
            kept: count(r, "kept", "the report")?,
            holds: count(r, "holds", "the report")?,
            fails: count(r, "fails", "the report")?,
        };
        Ok(Self {
            invocation,
            report,
            binding,
        })
    }

    /// The ONE canonical text of a list of entries (C11): the JSON list of [`Self::to_json`], in the order given (the
    /// carrier sorts it by `invocation.input_sha256`, strictly ascending, after its merge).
    pub fn list_text(entries: &[PruneEvidence]) -> String {
        Value::Array(entries.iter().map(Self::to_json).collect()).to_string()
    }

    /// A list of entries from the bytes of an evidence file (a JSON list of [`Self::from_json`]), in file order.
    ///
    /// # Errors
    ///
    /// `ReceiptRefused: …`: not JSON, not a list, an entry that does not read.
    pub fn list_from_bytes(bytes: &[u8]) -> Result<Vec<PruneEvidence>, String> {
        let v: Value = serde_json::from_slice(bytes)
            .map_err(|e| refused(format!("the prune evidence file is not JSON: {e}")))?;
        v.as_array()
            .ok_or_else(|| refused("the prune evidence file is not a list".into()))?
            .iter()
            .enumerate()
            .map(|(i, e)| {
                Self::from_json(e).map_err(|m| {
                    m.replacen(
                        "ReceiptRefused: ",
                        &format!("ReceiptRefused: entry {i}: "),
                        1,
                    )
                })
            })
            .collect()
    }

    /// The TYPED part of C11: `"fields"` needs a non-empty, strictly ascending `producer_fields`;
    /// `"exact_from_model"` needs `[]` and a source on [`EXACT_SOURCES`].
    ///
    /// # Errors
    ///
    /// `ReceiptRefused: …` naming the defect.
    pub fn check_shape(&self) -> Result<(), String> {
        let p = &self.invocation.producer_fields;
        match self.binding {
            PruneBinding::Fields => {
                if p.is_empty() {
                    return Err(refused(format!(
                        "a \"fields\" prune (input {}) with no producers' fields",
                        self.invocation.input_sha256
                    )));
                }
                if p.windows(2).any(|w| w[0] >= w[1]) {
                    return Err(refused(format!(
                        "a \"fields\" prune (input {}) whose producers' fields {p:?} are not sorted without repetition",
                        self.invocation.input_sha256
                    )));
                }
            }
            PruneBinding::ExactFromModel { source } => {
                if !p.is_empty() {
                    return Err(refused(format!(
                        "an \"exact_from_model\" prune (input {}) with the producers' fields {p:?} (it needs [])",
                        self.invocation.input_sha256
                    )));
                }
                if !EXACT_SOURCES.contains(&source) {
                    return Err(refused(format!(
                        "the exact_source {source:?} is not on certificate::EXACT_SOURCES {EXACT_SOURCES:?}"
                    )));
                }
            }
        }
        Ok(())
    }

    /// [`Self::check_shape`], then THE RECOMPUTATION (C11): for `"exact_from_model"`, the named source's prune scope
    /// recomputed from `model` (the model the composition binds; its binding is the caller's) by
    /// [`crate::brst::exact_source_scope`], the ONLY accessor, must equal `invocation.input_sha256`.
    ///
    /// # Errors
    ///
    /// [`Self::check_shape`]'s; `ExactInputMismatch: …` for a recomputation that differs; `ReceiptRefused: …` with the
    /// text of an `ActionError` of the recomputation.
    pub fn check_binding(&self, model: &crate::spec::Model) -> Result<(), String> {
        self.check_shape()?;
        if let PruneBinding::ExactFromModel { source } = self.binding {
            let scope = crate::brst::exact_source_scope(model, source)
                .map_err(|e| refused(format!("the exact source {source:?}: {e}")))?;
            if scope != self.invocation.input_sha256 {
                return Err(format!(
                    "ExactInputMismatch: the prune's input {} is not the exact source {source:?} of the model, whose prune scope is {scope} (refused)",
                    self.invocation.input_sha256
                ));
            }
        }
        Ok(())
    }
}

/// ONE certified prune WITH the binding of its producers' fields, in one element: the one carrier type. Its
/// constructors run [`PruneEvidence::check_shape`] ONLY; they take no model and recompute nothing (every exit path
/// runs [`PruneEvidence::check_binding`]). Its evidence is COMPUTED ([`Self::evidence`]).
#[derive(Clone, Debug)]
pub struct BoundPrune {
    prune: crate::brst::CertifiedPrune,
    binding: PruneBinding,
}

impl BoundPrune {
    fn new(prune: crate::brst::CertifiedPrune, binding: PruneBinding) -> Result<Self, String> {
        let out = Self { prune, binding };
        out.evidence().check_shape()?;
        Ok(out)
    }

    /// A prune whose input derives from the model alone by the exact source `source` (on [`EXACT_SOURCES`]).
    ///
    /// # Errors
    ///
    /// `ReceiptRefused: …`: a source off the list; a prune with producers' fields.
    pub fn exact(prune: crate::brst::CertifiedPrune, source: &str) -> Result<Self, String> {
        let source = EXACT_SOURCES
            .iter()
            .copied()
            .find(|e| *e == source)
            .ok_or_else(|| {
                refused(format!(
                    "the exact_source {source:?} is not on certificate::EXACT_SOURCES {EXACT_SOURCES:?}"
                ))
            })?;
        Self::new(prune, PruneBinding::ExactFromModel { source })
    }

    /// A prune whose producers' fields are those bound to its input (non-empty, sorted).
    ///
    /// # Errors
    ///
    /// `ReceiptRefused: …`: a prune with no producers' fields.
    pub fn fields(prune: crate::brst::CertifiedPrune) -> Result<Self, String> {
        Self::new(prune, PruneBinding::Fields)
    }

    /// The prune.
    pub fn prune(&self) -> &crate::brst::CertifiedPrune {
        &self.prune
    }

    /// Its binding.
    pub fn binding(&self) -> &PruneBinding {
        &self.binding
    }

    /// Its evidence, computed (the invocation and the report cloned).
    pub fn evidence(&self) -> PruneEvidence {
        PruneEvidence {
            invocation: self.prune.invocation.clone(),
            report: self.prune.report.clone(),
            binding: self.binding,
        }
    }

    /// The prune, the binding dropped.
    pub fn into_prune(self) -> crate::brst::CertifiedPrune {
        self.prune
    }
}
