//! The RECEIPT of a publication of a verified writing.
//!
//! The writer's gate verifies its decisions and binds its invocation record to the GATED text
//! ([`crate::certificate::Invocation::result_sha256`]). A publication then makes the bytes that are published: it may
//! add the provenance block and the physical file's texts after the gate, and the index layout's row forms and their
//! rank tables are made from the gated document ([`super::index_rules::finish`]). A [`Publication`] binds the
//! verified invocation to EACH FINAL byte stream: every file is checked to change no member the gate verified
//! ([`unchanged_by_publication`]: only `extensions.hepkit_renorm.{provenance, conventions, lagrangian}` may differ
//! from the text it was made from), written, read back and hashed on the bytes on disk; the receipt, written LAST,
//! names for each file its form, its final sha256 and length, the text it was made from and the steps after the gate,
//! next to the invocation record. [`check_receipt`] is the admission's check of a supplied file against its receipt
//! (the pattern of `order_loop::write_order_model`: the bytes on disk against the writer's digest).
//!
//! The COMPOSED publication of the one named step [`COMPOSED_STEP`] ([`ComposedPublication`],
//! [`check_composed_receipt`], [`check_composed_inputs`]), the prune evidence it binds ([`check_prune_evidence`], the
//! one coverage function [`prune_coverage`]) and the closed list of this module's refusal names ([`RECEIPT_REFUSALS`],
//! [`refusal_name`]). Every refusal of this module is `"<Name>: … (refused)"`.

use std::path::Path;

use serde_json::{Value, json};

use crate::certificate::{INVOCATION_SCHEMA, Invocation, sha256_hex};

mod composed;
pub use composed::{
    COMPOSED_OPTIONS, COMPOSED_SCHEMA, COMPOSED_STEP, CheckedComposition, ComposedInput,
    ComposedPublication, Covered, CoveredStore, OptionType, PruneEvidenceMember, RECEIPT_REFUSALS,
    STORE_FORM, STORE_SHA256_FIELD, Supplied, check_composed_inputs, check_composed_receipt,
    check_prune_evidence, composition_sha256, prune_coverage, refusal_name,
};

/// The receipt's schema.
pub const RECEIPT_SCHEMA: &str = "gamma5-writer-receipt/1";

/// The members of `extensions.hepkit_renorm` a publication may set after the gate: the provenance block and the
/// physical file's texts (the conventions and the Lagrangian's texts, `model2::physical_texts`). Every other member
/// of a published file equals the text it was made from.
pub const PUBLICATION_MEMBERS: [&str; 3] = ["provenance", "conventions", "lagrangian"];

/// One final byte stream of a publication, as the receipt names it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Published {
    /// The form: `component` or `physical` (the one file of a layout without index data), a row form's name, or a
    /// row form's rank table (`<form>_rank_table`).
    pub form: String,
    /// The file's name (no directory: a receipt holds no host path).
    pub file: String,
    /// sha256 of the FINAL bytes, read back from the disk.
    pub sha256: String,
    /// Their length.
    pub bytes: usize,
    /// How the base text was made from the gated text: `None` when it IS the gated text, else the library step
    /// (`finish(<form>)`, `rank_table(<form>)`).
    pub made_by: Option<String>,
    /// sha256 of the base text (the gated text when `made_by` is `None`).
    pub base_sha256: String,
    /// The steps after the base, in order, each with the sha256 of the text after it (`provenance`,
    /// `physical_texts`); the last one's is [`Self::sha256`].
    pub steps: Vec<(String, String)>,
}

impl Published {
    fn to_json(&self) -> Value {
        json!({
            "form": self.form,
            "file": self.file,
            "sha256": self.sha256,
            "bytes": self.bytes,
            "made_by": self.made_by,
            "base_sha256": self.base_sha256,
            "steps": self.steps.iter().map(|(s, h)| json!({"step": s, "sha256": h})).collect::<Vec<_>>(),
        })
    }
}

/// A publication of one verified writing: its invocation record and the files published so far.
#[derive(Debug)]
pub struct Publication {
    invocation: Invocation,
    files: Vec<Published>,
}

/// The text a publication starts a file from: the gated text itself, or a text a library step made from it.
#[derive(Clone, Copy, Debug)]
pub enum Base<'a> {
    /// The gated text (its sha256 must be the invocation's `result_sha256`).
    Gated(&'a str),
    /// A text made from the gated document by the named library step (`finish(<form>)`, `rank_table(<form>)`).
    MadeBy(&'a str, &'a str),
}

impl Publication {
    /// A publication of the writing whose gate produced `invocation`.
    pub fn new(invocation: &Invocation) -> Self {
        Self {
            invocation: invocation.clone(),
            files: Vec::new(),
        }
    }

    /// Publishes `text` at `path` as `form`: made from `base` by `steps` (each step's name and the text after it, in
    /// order; the last text is `text`, none when `text` is the base). Refused: a form published twice; a gated base
    /// that is not the gated text; a step text that changes a member the gate verified ([`unchanged_by_publication`]
    /// against the base); a file whose bytes read back differ from `text`. Returns the final sha256.
    ///
    /// # Errors
    ///
    /// `PublicationRefused: … (refused)` naming the defect (an I/O error with the path).
    pub fn publish(
        &mut self,
        form: &str,
        path: &Path,
        base: Base<'_>,
        steps: &[(&str, &str)],
    ) -> Result<String, String> {
        if self.files.iter().any(|f| f.form == form) {
            return Err(format!(
                "PublicationRefused: the form {form} is published twice (refused)"
            ));
        }
        let (base_text, made_by) = match base {
            Base::Gated(t) => {
                if sha256_hex(t.as_bytes()) != self.invocation.result_sha256 {
                    return Err(format!(
                        "PublicationRefused: {form}: the base text (sha256 {}) is not the gated text the invocation binds ({}) (refused)",
                        sha256_hex(t.as_bytes()),
                        self.invocation.result_sha256
                    ));
                }
                (t, None)
            }
            Base::MadeBy(t, step) => (t, Some(step.to_owned())),
        };
        let mut done = Vec::new();
        for (name, after) in steps {
            unchanged_by_publication(base_text, after)
                .map_err(|e| format!("PublicationRefused: {form}: the step {name}: {e}"))?;
            done.push(((*name).to_owned(), sha256_hex(after.as_bytes())));
        }
        let text = steps.last().map_or(base_text, |(_, t)| *t);
        let io =
            |e: std::io::Error| format!("PublicationRefused: {}: {e} (refused)", path.display());
        std::fs::write(path, text.as_bytes()).map_err(io)?;
        let back = std::fs::read(path).map_err(io)?;
        let sha256 = sha256_hex(text.as_bytes());
        let on_disk = sha256_hex(&back);
        if on_disk != sha256 {
            return Err(format!(
                "PublicationRefused: {}: the bytes on disk (sha256 {on_disk}) differ from the published text ({sha256}) (refused)",
                path.display()
            ));
        }
        let file = path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .ok_or_else(|| {
                format!(
                    "PublicationRefused: {}: no file name (refused)",
                    path.display()
                )
            })?;
        self.files.push(Published {
            form: form.to_owned(),
            file,
            sha256: sha256.clone(),
            bytes: back.len(),
            made_by,
            base_sha256: sha256_hex(base_text.as_bytes()),
            steps: done,
        });
        Ok(sha256)
    }

    /// The files published so far.
    pub fn files(&self) -> &[Published] {
        &self.files
    }

    /// The receipt's text (one line of canonical JSON): the invocation record and every file published.
    ///
    /// # Errors
    ///
    /// `PublicationRefused` when nothing was published.
    pub fn receipt_text(&self) -> Result<String, String> {
        if self.files.is_empty() {
            return Err("PublicationRefused: a receipt of no file (refused)".into());
        }
        Ok(json!({
            "schema": RECEIPT_SCHEMA,
            "invocation": self.invocation.to_json(),
            "files": self.files.iter().map(Published::to_json).collect::<Vec<_>>(),
        })
        .to_string())
    }

    /// Writes the receipt at `path` (LAST: after every file), read back and hashed; returns its sha256.
    ///
    /// # Errors
    ///
    /// [`Self::receipt_text`]'s; an I/O error; bytes on disk that differ (each `PublicationRefused`).
    pub fn write_receipt(&self, path: &Path) -> Result<String, String> {
        let text = self.receipt_text()?;
        let io =
            |e: std::io::Error| format!("PublicationRefused: {}: {e} (refused)", path.display());
        std::fs::write(path, text.as_bytes()).map_err(io)?;
        let back = std::fs::read(path).map_err(io)?;
        let sha = sha256_hex(text.as_bytes());
        if sha256_hex(&back) != sha {
            return Err(format!(
                "PublicationRefused: {}: the receipt's bytes on disk differ from its text (refused)",
                path.display()
            ));
        }
        Ok(sha)
    }
}

/// `published` changes no member the gate verified: as JSON it equals `base` once the members
/// [`PUBLICATION_MEMBERS`] of `extensions.hepkit_renorm` are removed from both.
///
/// # Errors
///
/// A text that is not JSON; the first member that differs.
pub fn unchanged_by_publication(base: &str, published: &str) -> Result<(), String> {
    let strip = |t: &str, what: &str| -> Result<Value, String> {
        let mut v: Value =
            serde_json::from_str(t).map_err(|e| format!("the {what} text is not JSON: {e}"))?;
        if let Some(hr) = v
            .get_mut("extensions")
            .and_then(|e| e.get_mut("hepkit_renorm"))
            .and_then(Value::as_object_mut)
        {
            for m in PUBLICATION_MEMBERS {
                hr.remove(m);
            }
        }
        Ok(v)
    };
    let (b, p) = (strip(base, "base")?, strip(published, "published")?);
    if b == p {
        return Ok(());
    }
    let first = first_difference(&b, &p, String::new());
    Err(format!(
        "the published text changes {first}, a member the gate verified (only extensions.hepkit_renorm.{{{}}} may change after the gate) (refused)",
        PUBLICATION_MEMBERS.join(", ")
    ))
}

fn first_difference(a: &Value, b: &Value, at: String) -> String {
    match (a, b) {
        (Value::Object(x), Value::Object(y)) => {
            for (k, v) in x {
                match y.get(k) {
                    None => return format!("{at}/{k} (removed)"),
                    Some(w) if w != v => return first_difference(v, w, format!("{at}/{k}")),
                    Some(_) => {}
                }
            }
            y.keys()
                .find(|k| !x.contains_key(*k))
                .map_or_else(|| format!("{at} (order)"), |k| format!("{at}/{k} (added)"))
        }
        (Value::Array(x), Value::Array(y)) if x.len() == y.len() => {
            x.iter().zip(y).position(|(v, w)| v != w).map_or_else(
                || at.clone(),
                |i| first_difference(&x[i], &y[i], format!("{at}/{i}")),
            )
        }
        _ => {
            if at.is_empty() {
                "/".into()
            } else {
                at
            }
        }
    }
}

/// What [`check_receipt`] admitted.
#[derive(Clone, Debug)]
pub struct CheckedReceipt {
    /// sha256 of the receipt's text.
    pub receipt_sha256: String,
    /// The file's entry (its final sha256 is the supplied bytes').
    pub file: Value,
    /// The final sha256 (the supplied bytes').
    pub file_sha256: String,
    /// The invocation record (JSON) the receipt binds.
    pub invocation: Value,
    /// Its producers' fields.
    pub producer_fields: Vec<u64>,
}

/// The ADMISSION'S CHECK of a supplied file against its publication receipt: the receipt's schema; an invocation
/// record of the writer's gate (its schema, its digests, its producers' fields, none missing); exactly one file of
/// `form`, whose final sha256 and length are the supplied bytes', made from the gated text the invocation binds
/// (directly, or by the named library step), with its steps' last text the final one.
///
/// # Errors
///
/// `ReceiptRefused: …` naming the defect; `ReceiptMismatch: …` when the supplied bytes are not the receipt's;
/// `StepNotAdmitted: …` for a file made by [`COMPOSED_STEP`] (that step is admitted only inside a composed
/// receipt, [`check_composed_receipt`]).
pub fn check_receipt(receipt: &str, form: &str, bytes: &[u8]) -> Result<CheckedReceipt, String> {
    let bad = |what: String| format!("ReceiptRefused: {what} (refused)");
    let v: Value =
        serde_json::from_str(receipt).map_err(|e| bad(format!("the receipt is not JSON: {e}")))?;
    if v["schema"] != RECEIPT_SCHEMA {
        return Err(bad(format!("schema {}, not {RECEIPT_SCHEMA}", v["schema"])));
    }
    let inv = &v["invocation"];
    if inv["schema"] != INVOCATION_SCHEMA {
        return Err(bad(format!(
            "the invocation's schema {}, not {INVOCATION_SCHEMA}",
            inv["schema"]
        )));
    }
    let hex = |k: &str| -> Result<String, String> {
        inv[k]
            .as_str()
            .filter(|s| s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit()))
            .map(str::to_owned)
            .ok_or_else(|| bad(format!("the invocation's {k} is missing or not a sha256")))
    };
    let result = hex("result_sha256")?;
    hex("input_sha256")?;
    hex("records_sha256")?;
    if inv["records"].as_u64().is_none() {
        return Err(bad("the invocation's records is missing".into()));
    }
    let producer_fields: Vec<u64> = inv["producer_fields"]
        .as_array()
        .and_then(|a| a.iter().map(Value::as_u64).collect::<Option<Vec<_>>>())
        .filter(|f| !f.is_empty())
        .ok_or_else(|| bad("the invocation names no producers' fields".into()))?;
    let files = v["files"]
        .as_array()
        .ok_or_else(|| bad("no files".into()))?;
    let of_form: Vec<&Value> = files.iter().filter(|f| f["form"] == form).collect();
    let [file] = of_form.as_slice() else {
        return Err(bad(format!("{} files of the form {form}", of_form.len())));
    };
    let file_sha = file["sha256"]
        .as_str()
        .ok_or_else(|| bad(format!("the {form} file's sha256 is missing")))?;
    let given = sha256_hex(bytes);
    if given != file_sha || file["bytes"].as_u64() != Some(bytes.len() as u64) {
        return Err(format!(
            "ReceiptMismatch: the supplied {form} file (sha256 {given}, {} bytes) is not the final bytes the receipt names (sha256 {file_sha}, {} bytes) (refused)",
            bytes.len(),
            file["bytes"]
        ));
    }
    if file["made_by"] == COMPOSED_STEP {
        return Err(format!(
            "StepNotAdmitted: the {form} file is made by {COMPOSED_STEP}, a step admitted only inside a composed receipt ({COMPOSED_SCHEMA}) (refused)"
        ));
    }
    let base = file["base_sha256"].as_str().unwrap_or_default();
    match file["made_by"].as_str() {
        None if file["made_by"].is_null() && base == result => {}
        Some(step) if !step.is_empty() => {}
        _ => {
            return Err(bad(format!(
                "the {form} file is made from {base}, neither the gated text {result} nor a named step"
            )));
        }
    }
    let steps = file["steps"]
        .as_array()
        .ok_or_else(|| bad(format!("the {form} file's steps are missing")))?;
    let last = steps.last().map_or(Some(base), |s| s["sha256"].as_str());
    if last != Some(file_sha) {
        return Err(bad(format!(
            "the {form} file's last text is not its final bytes"
        )));
    }
    Ok(CheckedReceipt {
        receipt_sha256: sha256_hex(receipt.as_bytes()),
        file: (*file).clone(),
        file_sha256: given,
        invocation: inv.clone(),
        producer_fields,
    })
}
