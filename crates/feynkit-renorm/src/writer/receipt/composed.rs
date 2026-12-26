//! The publication receipt of ONE named composition step, [`COMPOSED_STEP`]: the function
//! [`crate::writer::flavour_rows::write_loops`] (the constant, which stands in receipts, holds an older name of it). No
//! program of this repository calls the composed publication; the tests do.
//!
//! The merge happens INSIDE one gated invocation, whose scope (its `input_sha256`) is [`composition_sha256`] of the
//! inputs and options; the merged text is a GATED text, published from itself with no `made_by`. Each input is ONE
//! writing published under a `/1` receipt from its gated text ([`ComposedInput::admit`]), or the unsplit store with its
//! pinned producer report ([`ComposedInput::admit_store`]). The receipt (schema [`COMPOSED_SCHEMA`], distinct from
//! `/1`'s, so that `check_receipt` refuses it by schema) names the step, the inputs, the options, the output, the
//! invocation, the published file and the REQUIRED `prune_evidence` member (C11). The consumer checks it with
//! [`check_composed_receipt`] (steps 1 to 8), then the pieces with [`check_composed_inputs`], then the prune evidence
//! with [`check_prune_evidence`], whose coverage is [`prune_coverage`], the ONE coverage function.
//!
//! Refusals are text prefixes `"<Name>: … (refused)"`, the names of [`RECEIPT_REFUSALS`] ([`refusal_name`]).
//!
//! THE LIMIT, unchanged: a receipt binds bytes and names its provenance; that provenance is self-attested, and the
//! VALUES of the merged model are checked by M13-ng. `ComposedPublication` writes what its caller gives it: the step's
//! own checks of its evidence before the receipt are the step's, made with
//! [`crate::certificate::PruneEvidence::check_binding`] and [`prune_coverage`].

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write as _;
use std::path::Path;

use serde_json::{Map, Value, json};

use super::{Published, check_receipt, unchanged_by_publication};
use crate::certificate::{
    BoundPrune, Boundary, INVOCATION_SCHEMA, Invocation, PruneEvidence, sha256_hex,
};

/// The ONE composition step a composed receipt admits. No API takes a step name as an argument.
pub const COMPOSED_STEP: &str = "ng_rules::write_loops";

/// The composed receipt's schema (distinct from [`super::RECEIPT_SCHEMA`]).
pub const COMPOSED_SCHEMA: &str = "gamma5-composed-receipt/1";

/// The form of the unsplit store's input entry (C10 (a)): fixed, never an argument.
pub const STORE_FORM: &str = "store";

/// The ONE fixed field of a store producer's report that names the store's sha256 (C10 (b)): `store.sha256`, written
/// by each admitted producer kind as the sha256 of the store's `to_native_json` text (the c10 composition and the
/// direct step through `publish_direct`, the tagged order step `order_step_cmd`; the consumer `lower_provenance`
/// reads the same field). It is read by this path, never by searching the text.
pub const STORE_SHA256_FIELD: [&str; 2] = ["store", "sha256"];

/// The closed list of refusal names of `writer::receipt`, in this order. NOT in it, on purpose: the result writer's
/// `RecordNotFinal`, the gate's `UnaccountedDecision` and the certificate's own closed list.
pub const RECEIPT_REFUSALS: [&str; 10] = [
    "StepNotAdmitted",
    "InputUnreceipted",
    "InputMismatch",
    "OutputMismatch",
    "ReceiptRefused",
    "ReceiptMismatch",
    "PublicationRefused",
    "InputNotFinal",
    "PruneEvidenceUncovered",
    "ExactInputMismatch",
];

/// The [`RECEIPT_REFUSALS`] entry a refusal's text starts with, followed by `": "`; `None` otherwise. For
/// `PublicationRefused`, the inner name is `refusal_name` of the text after `"PublicationRefused: "`.
pub fn refusal_name(text: &str) -> Option<&'static str> {
    RECEIPT_REFUSALS
        .iter()
        .copied()
        .find(|n| text.strip_prefix(*n).is_some_and(|r| r.starts_with(": ")))
}

/// The JSON type of one option of [`COMPOSED_OPTIONS`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OptionType {
    /// A non-empty list of integers, strictly increasing, each `>= 1`.
    LoopOrders,
    /// A boolean.
    Boolean,
    /// A finite number.
    Number,
    /// A string.
    Text,
    /// A string or null.
    TextOrNull,
    /// A list of `[string, string]` pairs.
    TextPairs,
    /// A list of integers.
    Integers,
    /// An integer.
    Integer,
    /// A list of strings (never null).
    Texts,
    /// A sha256 (64 hex) or null.
    Sha256OrNull,
}

/// THE CLOSED LIST of `write_loops`'s options a composed receipt's `options` object holds, EXACTLY these keys, each
/// of this JSON type, 19 names and types. The step and the check read this one const. A key outside the list, a
/// missing key or a value of another type is `ReceiptRefused`, naming the key. The values are compared through
/// [`composition_sha256`], not field by field.
pub const COMPOSED_OPTIONS: [(&str, OptionType); 19] = [
    ("loop_orders", OptionType::LoopOrders),
    ("physical", OptionType::Boolean),
    ("card", OptionType::Number),
    ("name", OptionType::TextOrNull),
    ("native_colour", OptionType::Text),
    ("substitutions", OptionType::TextPairs),
    ("orders", OptionType::Text),
    ("regulator", OptionType::Text),
    ("tag", OptionType::Text),
    ("dimensions", OptionType::Integers),
    ("samples", OptionType::Integer),
    ("dimension", OptionType::Text),
    ("hat_dimension", OptionType::Text),
    ("scale", OptionType::TextOrNull),
    ("operators", OptionType::TextPairs),
    ("hatted_form", OptionType::Boolean),
    ("split_full_objects", OptionType::Boolean),
    ("index_layout", OptionType::Texts),
    ("antighost_sha256", OptionType::Sha256OrNull),
];

fn sha_form(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit())
}

fn lower_sha_form(s: &str) -> bool {
    s.len() == 64
        && s.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

fn refused(name: &str, what: String) -> String {
    format!("{name}: {what} (refused)")
}

/// The CANONICAL text of a JSON value: object keys sorted (recursively), no whitespace; independent of `serde_json`'s
/// map order in the built crate.
fn canonical(v: &Value) -> String {
    match v {
        Value::Object(m) => {
            let mut keys: Vec<&String> = m.keys().collect();
            keys.sort();
            let parts: Vec<String> = keys
                .into_iter()
                .map(|k| format!("{}:{}", Value::String(k.clone()), canonical(&m[k])))
                .collect();
            format!("{{{}}}", parts.join(","))
        }
        Value::Array(a) => format!(
            "[{}]",
            a.iter().map(canonical).collect::<Vec<_>>().join(",")
        ),
        x => x.to_string(),
    }
}

/// The options' check against [`COMPOSED_OPTIONS`].
fn check_options(options: &Map<String, Value>) -> Result<(), String> {
    let bad = |k: &str, what: &str| refused("ReceiptRefused", format!("the option {k:?} {what}"));
    if let Some(k) = options
        .keys()
        .find(|k| !COMPOSED_OPTIONS.iter().any(|(n, _)| n == k))
    {
        return Err(bad(
            k.as_str(),
            "is not on the closed list of write_loops's options",
        ));
    }
    for (k, t) in COMPOSED_OPTIONS {
        let Some(v) = options.get(k) else {
            return Err(bad(k, "is missing"));
        };
        let integer = |x: &Value| x.is_i64() || x.is_u64();
        let text_pair = |x: &Value| {
            x.as_array()
                .is_some_and(|p| p.len() == 2 && p.iter().all(Value::is_string))
        };
        let ok = match t {
            OptionType::LoopOrders => v.as_array().is_some_and(|a| {
                let o: Option<Vec<u64>> = a.iter().map(Value::as_u64).collect();
                o.is_some_and(|o| !o.is_empty() && o[0] >= 1 && o.windows(2).all(|w| w[0] < w[1]))
            }),
            OptionType::Boolean => v.is_boolean(),
            OptionType::Number => v.as_f64().is_some_and(f64::is_finite),
            OptionType::Text => v.is_string(),
            OptionType::TextOrNull => v.is_string() || v.is_null(),
            OptionType::TextPairs => v.as_array().is_some_and(|a| a.iter().all(text_pair)),
            OptionType::Integers => v.as_array().is_some_and(|a| a.iter().all(integer)),
            OptionType::Integer => integer(v),
            OptionType::Texts => v.as_array().is_some_and(|a| a.iter().all(Value::is_string)),
            OptionType::Sha256OrNull => v.is_null() || v.as_str().is_some_and(sha_form),
        };
        if !ok {
            return Err(bad(k, &format!("is {v}, not of the type {t:?}")));
        }
    }
    Ok(())
}

/// ONE input of a composition, as the composed receipt names it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ComposedInput {
    /// The writing's form (`"store"` for the unsplit store, [`STORE_FORM`]).
    pub form: String,
    /// sha256 of the input's `/1` receipt text; for the store, of its producer report (its pin).
    pub receipt_sha256: String,
    /// sha256 of the input's bytes.
    pub file_sha256: String,
    /// Their length.
    pub bytes: u64,
}

impl ComposedInput {
    fn to_json(&self) -> Value {
        json!({"form": self.form, "receipt_sha256": self.receipt_sha256, "file_sha256": self.file_sha256,
               "bytes": self.bytes})
    }

    /// One entry of a receipt's `inputs`: an object of exactly the four members, a non-empty form, two 64-hex digests
    /// and a byte count (else `InputUnreceipted`).
    fn from_json(v: &Value) -> Result<Self, String> {
        let bad = |what: String| refused("InputUnreceipted", format!("an input entry {what}"));
        let o = v
            .as_object()
            .ok_or_else(|| bad("is not an object".into()))?;
        let form = o
            .get("form")
            .and_then(Value::as_str)
            .filter(|f| !f.is_empty())
            .ok_or_else(|| bad("has no form".into()))?;
        let digest = |k: &str| -> Result<String, String> {
            o.get(k)
                .and_then(Value::as_str)
                .filter(|s| sha_form(s))
                .map(str::to_owned)
                .ok_or_else(|| bad(format!("({form}) has no {k} of 64 hex digits")))
        };
        let out = Self {
            form: form.to_owned(),
            receipt_sha256: digest("receipt_sha256")?,
            file_sha256: digest("file_sha256")?,
            bytes: o
                .get("bytes")
                .and_then(Value::as_u64)
                .ok_or_else(|| bad(format!("({form}) has no byte count")))?,
        };
        if let Some(k) = o
            .keys()
            .find(|k| !["form", "receipt_sha256", "file_sha256", "bytes"].contains(&k.as_str()))
        {
            return Err(refused(
                "ReceiptRefused",
                format!("the input entry {form} holds the member {k:?}"),
            ));
        }
        Ok(out)
    }

    /// [`Self::admit`] with the producers' fields of the piece's invocation.
    fn admit_with_producers(
        form: &str,
        receipt_text: &str,
        bytes: &[u8],
    ) -> Result<(Self, Vec<u64>), String> {
        if form == STORE_FORM {
            return Err(refused(
                "ReceiptRefused",
                format!(
                    "the form {STORE_FORM:?} is the unsplit store's, admitted by admit_store only"
                ),
            ));
        }
        if form.is_empty() {
            return Err(refused(
                "InputUnreceipted",
                "an input without a form".into(),
            ));
        }
        if receipt_text.is_empty() {
            return Err(refused(
                "InputUnreceipted",
                format!("the input {form} is given without its receipt"),
            ));
        }
        let checked = check_receipt(receipt_text, form, bytes)?;
        if !checked.file["made_by"].is_null() {
            return Err(refused(
                "InputMismatch",
                format!(
                    "the input {form} is made by {}, not published from its gated text",
                    checked.file["made_by"]
                ),
            ));
        }
        Ok((
            Self {
                form: form.to_owned(),
                receipt_sha256: checked.receipt_sha256,
                file_sha256: checked.file_sha256,
                bytes: bytes.len() as u64,
            },
            checked.producer_fields,
        ))
    }

    /// ONE writing input: it passes `check_receipt` against its `/1` receipt, and its file was published from its
    /// gated text (`made_by` null).
    ///
    /// # Errors
    ///
    /// `ReceiptRefused` (the form `"store"`, or `check_receipt`'s), `ReceiptMismatch` (`check_receipt`'s),
    /// `InputUnreceipted` (no receipt text), `InputMismatch` (a file made by a step).
    pub fn admit(form: &str, receipt_text: &str, bytes: &[u8]) -> Result<Self, String> {
        Self::admit_with_producers(form, receipt_text, bytes).map(|(i, _)| i)
    }

    /// THE UNSPLIT STORE's input (C10), its conditions in the order (a), (c), (e), (b): (a) the form is
    /// [`STORE_FORM`], and the bytes are a store of the native format (a writing given here is `ReceiptRefused`); (c)
    /// sha256 of the producer report equals `producer_pin`, recorded as the entry's `receipt_sha256` (else
    /// `InputUnreceipted`); (e) the PINNED report's `pass` and `provenance.final` are each the JSON literal `true`
    /// (else `InputNotFinal`, naming the field; nothing is defaulted); (b) the report's ONE fixed field
    /// [`STORE_SHA256_FIELD`] equals sha256 of the store's bytes (else `InputMismatch`).
    ///
    /// # Errors
    ///
    /// As above.
    pub fn admit_store(
        store_bytes: &[u8],
        producer_report: &[u8],
        producer_pin: &str,
    ) -> Result<Self, String> {
        // (a)
        let native = serde_json::from_slice::<Value>(store_bytes)
            .ok()
            .and_then(|d| crate::store::StoreDialect::of_document(&d).ok())
            == Some(crate::store::StoreDialect::Native);
        if !native {
            return Err(refused(
                "ReceiptRefused",
                format!(
                    "the {STORE_FORM} input is not a store of the native format ({}): a writing is admitted by admit, never as the store",
                    crate::store::NATIVE_STORE_FORMAT
                ),
            ));
        }
        // (c)
        let got = sha256_hex(producer_report);
        if !sha_form(producer_pin) || got != producer_pin {
            return Err(refused(
                "InputUnreceipted",
                format!(
                    "the store's producer report has sha256 {got}, the run pins {producer_pin}"
                ),
            ));
        }
        // (e)
        let report: Value = serde_json::from_slice(producer_report).unwrap_or(Value::Null);
        for (field, v) in [
            ("pass", &report["pass"]),
            ("provenance.final", &report["provenance"]["final"]),
        ] {
            if *v != Value::Bool(true) {
                return Err(refused(
                    "InputNotFinal",
                    format!(
                        "field {field:?}: the pinned producer report states {v}, not the JSON literal true"
                    ),
                ));
            }
        }
        // (b)
        let named = &report[STORE_SHA256_FIELD[0]][STORE_SHA256_FIELD[1]];
        let store_sha = sha256_hex(store_bytes);
        if named.as_str() != Some(store_sha.as_str()) {
            return Err(refused(
                "InputMismatch",
                format!(
                    "the producer report names the store {named} at {}, the store's bytes have sha256 {store_sha}",
                    STORE_SHA256_FIELD.join(".")
                ),
            ));
        }
        Ok(Self {
            form: STORE_FORM.to_owned(),
            receipt_sha256: got,
            file_sha256: store_sha,
            bytes: store_bytes.len() as u64,
        })
    }
}

/// The scope of the composition step's invocation (its `input_sha256`): the sha256 of the CANONICAL text of
/// `{"step": COMPOSED_STEP, "inputs": …, "options": …}` (object keys sorted). ONE function, used by the step and by the
/// check.
pub fn composition_sha256(inputs: &[ComposedInput], options: &Map<String, Value>) -> String {
    let v = json!({
        "step": COMPOSED_STEP,
        "inputs": inputs.iter().map(ComposedInput::to_json).collect::<Vec<_>>(),
        "options": Value::Object(options.clone()),
    });
    sha256_hex(canonical(&v).as_bytes())
}

/// The digest and length of the covered store (C11).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CoveredStore {
    /// sha256 of the covered store's bytes.
    pub file_sha256: String,
    /// Their length.
    pub bytes: u64,
}

/// The receipt's REQUIRED `prune_evidence` member (C11).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PruneEvidenceMember {
    /// sha256 of the evidence file's bytes.
    pub file_sha256: String,
    /// Their length.
    pub bytes: u64,
    /// Each entry's `invocation.input_sha256`, in strictly ascending order of the lowercase hex (`[]` for none).
    pub input_sha256: Vec<String>,
    /// The store that carries the pruned `Delta1`.
    pub covered_store: CoveredStore,
}

impl PruneEvidenceMember {
    fn to_json(&self) -> Value {
        json!({"file_sha256": self.file_sha256, "bytes": self.bytes, "input_sha256": self.input_sha256,
               "covered_store": {"file_sha256": self.covered_store.file_sha256, "bytes": self.covered_store.bytes}})
    }

    /// Step 8 of [`check_composed_receipt`]: the member's SHAPE (C11 (c)).
    fn from_json(v: &Value) -> Result<Self, String> {
        let bad = |what: String| {
            refused(
                "ReceiptRefused",
                format!("the prune_evidence member {what}"),
            )
        };
        let o = v
            .as_object()
            .ok_or_else(|| bad("is missing or not an object".into()))?;
        let keys: BTreeSet<&str> = o.keys().map(String::as_str).collect();
        if keys != BTreeSet::from(["bytes", "covered_store", "file_sha256", "input_sha256"]) {
            return Err(bad(format!("has the members {keys:?}")));
        }
        let digest = |x: &Value, k: &str| -> Result<String, String> {
            x[k].as_str()
                .filter(|s| sha_form(s))
                .map(str::to_owned)
                .ok_or_else(|| bad(format!("has no {k} of 64 hex digits")))
        };
        let list: Vec<String> = o["input_sha256"]
            .as_array()
            .ok_or_else(|| bad("has no input_sha256 list".into()))?
            .iter()
            .map(|x| {
                x.as_str()
                    .filter(|s| lower_sha_form(s))
                    .map(str::to_owned)
                    .ok_or_else(|| bad("lists a digest that is not 64 lowercase hex digits".into()))
            })
            .collect::<Result<_, _>>()?;
        if let Some(w) = list.windows(2).find(|w| w[0] >= w[1]) {
            return Err(bad(format!(
                "lists the inputs out of strictly ascending order ({} then {})",
                w[0], w[1]
            )));
        }
        let c = &o["covered_store"];
        let ck: BTreeSet<&str> = c
            .as_object()
            .map(|m| m.keys().map(String::as_str).collect())
            .unwrap_or_default();
        if ck != BTreeSet::from(["bytes", "file_sha256"]) {
            return Err(bad(format!("has a covered_store with the members {ck:?}")));
        }
        Ok(Self {
            file_sha256: digest(v, "file_sha256")?,
            bytes: o["bytes"]
                .as_u64()
                .ok_or_else(|| bad("has no byte count".into()))?,
            input_sha256: list,
            covered_store: CoveredStore {
                file_sha256: digest(c, "file_sha256")?,
                bytes: c["bytes"]
                    .as_u64()
                    .ok_or_else(|| bad("has a covered_store without a byte count".into()))?,
            },
        })
    }
}

/// Where the covered store's bytes of [`ComposedPublication::bind_prune_evidence`] come from (C11).
#[derive(Clone, Copy, Debug)]
pub enum Covered<'a> {
    /// B: the store `full_store` returns, as the store writer writes it, written at a NEW path (`out/covered_store.json`)
    /// before the receipt.
    Written {
        /// The new path.
        path: &'a Path,
        /// The store's bytes.
        bytes: &'a [u8],
    },
    /// A: the `"store"` input's bytes, the ones C10 pinned; their sha256 and length must be the `"store"` entry's.
    /// Nothing is written.
    StoreInput(&'a [u8]),
    /// DC: a file this composition published (before this call); its sha256 and length must be that file's. Nothing
    /// is written.
    Published {
        /// The published file's form.
        form: &'a str,
        /// Its bytes.
        bytes: &'a [u8],
    },
}

/// Writes `bytes` at a NEW path (`create_new`: an existing path is refused, nothing written or truncated), reads them
/// back and returns their sha256.
fn write_new(path: &Path, bytes: &[u8]) -> Result<String, String> {
    let io = |e: std::io::Error| refused("PublicationRefused", format!("{}: {e}", path.display()));
    let mut f = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(io)?;
    f.write_all(bytes).map_err(io)?;
    f.sync_all().map_err(io)?;
    drop(f);
    let back = std::fs::read(path).map_err(io)?;
    let (want, got) = (sha256_hex(bytes), sha256_hex(&back));
    if want != got {
        return Err(refused(
            "PublicationRefused",
            format!(
                "{}: the bytes on disk (sha256 {got}) differ from the text written ({want})",
                path.display()
            ),
        ));
    }
    Ok(got)
}

/// THE COMPOSED PUBLICATION of the step [`COMPOSED_STEP`]: its invocation (input = [`composition_sha256`] of the
/// inputs and options), the inputs, the options, the files published from the merged GATED text, the prune evidence
/// member, and the receipt written LAST.
#[derive(Debug)]
pub struct ComposedPublication {
    invocation: Invocation,
    inputs: Vec<ComposedInput>,
    options: Map<String, Value>,
    files: Vec<Published>,
    prune_evidence: Option<PruneEvidenceMember>,
    written: bool,
}

impl ComposedPublication {
    /// The publication of the composition whose gate produced `invocation`.
    ///
    /// # Errors
    ///
    /// `InputUnreceipted`: no input, or an entry without its form or digests; `ReceiptRefused`: an entry listed twice,
    /// two `"store"` entries, an option off the closed list ([`COMPOSED_OPTIONS`]), an invocation with no producers'
    /// fields; `InputMismatch`: an `input_sha256` other than [`composition_sha256`].
    pub fn new(
        invocation: &Invocation,
        inputs: Vec<ComposedInput>,
        options: Map<String, Value>,
    ) -> Result<Self, String> {
        if inputs.is_empty() {
            return Err(refused(
                "InputUnreceipted",
                "a composition of no input".into(),
            ));
        }
        for i in &inputs {
            ComposedInput::from_json(&i.to_json())?;
        }
        check_inputs_listed_once(&inputs)?;
        check_options(&options)?;
        if invocation.producer_fields.is_empty() {
            return Err(refused(
                "ReceiptRefused",
                "the composition's invocation names no producers' fields".into(),
            ));
        }
        let scope = composition_sha256(&inputs, &options);
        if invocation.input_sha256 != scope {
            return Err(refused(
                "InputMismatch",
                format!(
                    "the invocation's input {} is not the composition {scope} of the inputs and options",
                    invocation.input_sha256
                ),
            ));
        }
        Ok(Self {
            invocation: invocation.clone(),
            inputs,
            options,
            files: Vec::new(),
            prune_evidence: None,
            written: false,
        })
    }

    /// Publishes the merged GATED text at a NEW path `path` as `form` (no `made_by`; `steps` as in `/1`, each checked
    /// by [`unchanged_by_publication`] against the gated text). Returns the final sha256.
    ///
    /// # Errors
    ///
    /// `OutputMismatch`: a text that is not the gated output (its sha256 is not the invocation's `result_sha256`);
    /// `PublicationRefused`: a form published twice, a step that changes a verified member, an existing path, bytes
    /// on disk that differ, a publication after the receipt.
    pub fn publish(
        &mut self,
        form: &str,
        path: &Path,
        gated_text: &str,
        steps: &[(&str, &str)],
    ) -> Result<String, String> {
        if self.written {
            return Err(refused(
                "PublicationRefused",
                format!("{form}: published after the receipt"),
            ));
        }
        if self.files.iter().any(|f| f.form == form) {
            return Err(refused(
                "PublicationRefused",
                format!("the form {form} is published twice"),
            ));
        }
        let base = sha256_hex(gated_text.as_bytes());
        if base != self.invocation.result_sha256 {
            return Err(refused(
                "OutputMismatch",
                format!(
                    "{form}: the text (sha256 {base}) is not the gated output the invocation binds ({})",
                    self.invocation.result_sha256
                ),
            ));
        }
        let mut done = Vec::new();
        for (name, after) in steps {
            unchanged_by_publication(gated_text, after)
                .map_err(|e| format!("PublicationRefused: {form}: the step {name}: {e}"))?;
            done.push(((*name).to_owned(), sha256_hex(after.as_bytes())));
        }
        let text = steps.last().map_or(gated_text, |(_, t)| *t);
        let sha256 = write_new(path, text.as_bytes())?;
        let file = path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .ok_or_else(|| {
                refused(
                    "PublicationRefused",
                    format!("{}: no file name", path.display()),
                )
            })?;
        self.files.push(Published {
            form: form.to_owned(),
            file,
            sha256: sha256.clone(),
            bytes: text.len(),
            made_by: None,
            base_sha256: base,
            steps: done,
        });
        Ok(sha256)
    }

    /// THE STEP'S PRUNE EVIDENCE, before the receipt (C11 (a) (b)), in this order: (1) the carriers' evidence MERGED
    /// (identical entries merge; two different decisions on one `invocation.input_sha256` are refused) and sorted by
    /// that digest, strictly ascending lowercase hex; (2) each entry's [`PruneEvidence::check_binding`] with `model`,
    /// the model the composition binds; (3) the COVERED store's bytes ([`Covered`]: written here, the `"store"`
    /// input's, or a file this composition published, by digest and length), read by `OrderStore`'s production reader,
    /// then [`prune_coverage`] on them; (4) the evidence file written at the NEW path `evidence_path` by the ONE
    /// canonical text ([`PruneEvidence::list_text`]), read back; then, for [`Covered::Written`], the covered store at
    /// its NEW path. Nothing is written on a refusal. The member's `input_sha256` list is the file's list. A
    /// composition with no prune passes `&[]` and still names its covered store. Returns the evidence file's sha256.
    ///
    /// # Errors
    ///
    /// `PublicationRefused`: bound twice or after the receipt; two different decisions on one input; an input that is
    /// not 64 lowercase hex; a covered store that is not the named input or file, or does not read; an existing path;
    /// and, WRAPPED with the inner name readable right after `"PublicationRefused: "` (C11): the entry checks'
    /// `ReceiptRefused` and `ExactInputMismatch`, the coverage's `PruneEvidenceUncovered`.
    pub fn bind_prune_evidence(
        &mut self,
        prunes: &[BoundPrune],
        model: &crate::spec::Model,
        evidence_path: &Path,
        covered: Covered<'_>,
    ) -> Result<String, String> {
        if self.written || self.prune_evidence.is_some() {
            return Err(refused(
                "PublicationRefused",
                "the prune_evidence member is bound once, before the receipt".into(),
            ));
        }
        // (1)
        let mut merged: BTreeMap<String, PruneEvidence> = BTreeMap::new();
        for p in prunes {
            let e = p.evidence();
            let key = e.invocation.input_sha256.clone();
            if !lower_sha_form(&key) {
                return Err(refused(
                    "PublicationRefused",
                    format!("a prune's input {key:?} is not 64 lowercase hex digits"),
                ));
            }
            match merged.get(&key) {
                Some(seen) if *seen != e => {
                    return Err(refused(
                        "PublicationRefused",
                        format!(
                            "two different prune decisions on the input {key} (one input is one decision)"
                        ),
                    ));
                }
                Some(_) => {}
                None => {
                    merged.insert(key, e);
                }
            }
        }
        let entries: Vec<PruneEvidence> = merged.into_values().collect();
        // (2)
        for e in &entries {
            e.check_binding(model)
                .map_err(|inner| format!("PublicationRefused: {inner}"))?;
        }
        // (3)
        let (bytes, named) = match covered {
            Covered::Written { bytes, .. } => (bytes, None),
            Covered::StoreInput(bytes) => (
                bytes,
                Some((
                    "the \"store\" input".to_owned(),
                    self.inputs
                        .iter()
                        .find(|i| i.form == STORE_FORM)
                        .map(|i| (i.file_sha256.clone(), i.bytes)),
                )),
            ),
            Covered::Published { form, bytes } => (
                bytes,
                Some((
                    format!("the published {form} file"),
                    self.files
                        .iter()
                        .find(|f| f.form == form)
                        .map(|f| (f.sha256.clone(), f.bytes as u64)),
                )),
            ),
        };
        if let Some((what, digest)) = named {
            let got = (sha256_hex(bytes), bytes.len() as u64);
            if digest.as_ref() != Some(&got) {
                return Err(refused(
                    "PublicationRefused",
                    format!(
                        "the covered store (sha256 {}, {} bytes) is not {what} ({digest:?})",
                        got.0, got.1
                    ),
                ));
            }
        }
        let store = std::str::from_utf8(bytes)
            .map_err(|e| e.to_string())
            .and_then(|t| {
                crate::store::OrderStore::from_native_json(model, t).map_err(|e| e.to_string())
            })
            .map_err(|e| {
                refused(
                    "PublicationRefused",
                    format!("the covered store does not read: {e}"),
                )
            })?;
        prune_coverage(&store, &entries).map_err(|inner| format!("PublicationRefused: {inner}"))?;
        // (4)
        let text = PruneEvidence::list_text(&entries);
        let file_sha256 = write_new(evidence_path, text.as_bytes())?;
        if let Covered::Written { path, bytes } = covered {
            write_new(path, bytes)?;
        }
        self.prune_evidence = Some(PruneEvidenceMember {
            file_sha256: file_sha256.clone(),
            bytes: text.len() as u64,
            input_sha256: entries
                .iter()
                .map(|e| e.invocation.input_sha256.clone())
                .collect(),
            covered_store: CoveredStore {
                file_sha256: sha256_hex(bytes),
                bytes: bytes.len() as u64,
            },
        });
        Ok(file_sha256)
    }

    /// The files published so far.
    pub fn files(&self) -> &[Published] {
        &self.files
    }

    /// The receipt's text (one line of canonical JSON).
    ///
    /// # Errors
    ///
    /// `PublicationRefused`: no file published; the `prune_evidence` member not bound (it is never omitted).
    pub fn receipt_text(&self) -> Result<String, String> {
        if self.files.is_empty() {
            return Err(refused("PublicationRefused", "a receipt of no file".into()));
        }
        let pe = self.prune_evidence.as_ref().ok_or_else(|| {
            refused(
                "PublicationRefused",
                "the prune_evidence member is not bound (a composition with no prune binds [] and its covered store)"
                    .into(),
            )
        })?;
        let v = json!({
            "schema": COMPOSED_SCHEMA,
            "step": COMPOSED_STEP,
            "inputs": self.inputs.iter().map(ComposedInput::to_json).collect::<Vec<_>>(),
            "options": Value::Object(self.options.clone()),
            "output_sha256": self.invocation.result_sha256,
            "invocation": self.invocation.to_json(),
            "files": self.files.iter().map(Published::to_json).collect::<Vec<_>>(),
            "prune_evidence": pe.to_json(),
        });
        Ok(canonical(&v))
    }

    /// Writes the receipt at a NEW path, LAST (after it nothing is published or bound), read back and hashed; returns
    /// its sha256.
    ///
    /// # Errors
    ///
    /// [`Self::receipt_text`]'s; an existing path; bytes on disk that differ.
    pub fn write_receipt(&mut self, path: &Path) -> Result<String, String> {
        let text = self.receipt_text()?;
        let sha = write_new(path, text.as_bytes())?;
        self.written = true;
        Ok(sha)
    }
}

fn check_inputs_listed_once(inputs: &[ComposedInput]) -> Result<(), String> {
    let mut seen = BTreeSet::new();
    for i in inputs {
        if !seen.insert(i.to_json().to_string()) {
            return Err(refused(
                "ReceiptRefused",
                format!("the input {} is listed twice", i.form),
            ));
        }
    }
    let stores = inputs.iter().filter(|i| i.form == STORE_FORM).count();
    if stores > 1 {
        return Err(refused(
            "ReceiptRefused",
            format!("{stores} {STORE_FORM:?} entries: a composition holds at most one"),
        ));
    }
    Ok(())
}

/// What [`check_composed_receipt`] admitted.
#[derive(Clone, Debug)]
pub struct CheckedComposition {
    /// sha256 of the receipt's text.
    pub receipt_sha256: String,
    /// The file's entry.
    pub file: Value,
    /// The final sha256 (the supplied bytes').
    pub file_sha256: String,
    /// The invocation record (JSON).
    pub invocation: Value,
    /// Its producers' fields.
    pub producer_fields: Vec<u64>,
    /// The inputs, in the order the step merged them.
    pub inputs: Vec<ComposedInput>,
    /// The options.
    pub options: Map<String, Value>,
    /// The prune evidence member (its shape checked; the evidence itself is [`check_prune_evidence`]'s).
    pub prune_evidence: PruneEvidenceMember,
}

/// The `/1` checks of an invocation record (schema, the three digests, records, non-empty producers' fields).
fn invocation_checks(inv: &Value) -> Result<Vec<u64>, String> {
    let bad = |what: String| refused("ReceiptRefused", what);
    if inv["schema"] != INVOCATION_SCHEMA {
        return Err(bad(format!(
            "the invocation's schema {}, not {INVOCATION_SCHEMA}",
            inv["schema"]
        )));
    }
    for k in ["result_sha256", "input_sha256", "records_sha256"] {
        if !inv[k].as_str().is_some_and(sha_form) {
            return Err(bad(format!(
                "the invocation's {k} is missing or not a sha256"
            )));
        }
    }
    if inv["records"].as_u64().is_none() {
        return Err(bad("the invocation's records is missing".into()));
    }
    inv["producer_fields"]
        .as_array()
        .and_then(|a| a.iter().map(Value::as_u64).collect::<Option<Vec<_>>>())
        .filter(|f| !f.is_empty())
        .ok_or_else(|| bad("the invocation names no producers' fields".into()))
}

/// THE CONSUMER'S CHECK of a composed receipt and the merged file `bytes` of `form` (C3, C11 (c)), in this order: (1)
/// the schema [`COMPOSED_SCHEMA`] (`ReceiptRefused`); (2) the step [`COMPOSED_STEP`] (`StepNotAdmitted`); (3) a
/// non-empty list of well-formed inputs (`InputUnreceipted`; an entry listed twice, or two `"store"` entries,
/// `ReceiptRefused`); (4) the options' closed list and types, and the invocation's `/1` checks (`ReceiptRefused`); (5)
/// the invocation's input is [`composition_sha256`] of the inputs and options (`InputMismatch`); (6) `output_sha256`
/// is the invocation's `result_sha256` (`OutputMismatch`); (7) exactly one file of `form` (`ReceiptRefused`), whose
/// sha256 and length are the supplied bytes' (`ReceiptMismatch`), with no `made_by` (`StepNotAdmitted`), made from the
/// output (`OutputMismatch`), its last step text its final bytes (`ReceiptRefused`); (8) the `prune_evidence` member's
/// shape (`ReceiptRefused`). An unknown top-level member is `ReceiptRefused`.
///
/// # Errors
///
/// As above, each `"<Name>: … (refused)"`.
pub fn check_composed_receipt(
    receipt: &str,
    form: &str,
    bytes: &[u8],
) -> Result<CheckedComposition, String> {
    let bad = |what: String| refused("ReceiptRefused", what);
    let v: Value =
        serde_json::from_str(receipt).map_err(|e| bad(format!("the receipt is not JSON: {e}")))?;
    // 1
    if v["schema"] != COMPOSED_SCHEMA {
        return Err(bad(format!(
            "schema {}, not {COMPOSED_SCHEMA}",
            v["schema"]
        )));
    }
    // 2
    if v["step"] != COMPOSED_STEP {
        return Err(refused(
            "StepNotAdmitted",
            format!(
                "the composed receipt names the step {}, not the one admitted step {COMPOSED_STEP}",
                v["step"]
            ),
        ));
    }
    let members = [
        "schema",
        "step",
        "inputs",
        "options",
        "output_sha256",
        "invocation",
        "files",
        "prune_evidence",
    ];
    if let Some(k) = v
        .as_object()
        .and_then(|o| o.keys().find(|k| !members.contains(&k.as_str())))
    {
        return Err(bad(format!("the receipt holds the member {k:?}")));
    }
    // 3
    let entries = v["inputs"]
        .as_array()
        .filter(|a| !a.is_empty())
        .ok_or_else(|| refused("InputUnreceipted", "the receipt names no input".into()))?;
    let inputs: Vec<ComposedInput> = entries
        .iter()
        .map(ComposedInput::from_json)
        .collect::<Result<_, _>>()?;
    check_inputs_listed_once(&inputs)?;
    // 4
    let options = v["options"]
        .as_object()
        .ok_or_else(|| bad("the options are not a JSON object".into()))?
        .clone();
    check_options(&options)?;
    let inv = &v["invocation"];
    let producer_fields = invocation_checks(inv)?;
    // 5
    let scope = composition_sha256(&inputs, &options);
    if inv["input_sha256"] != scope.as_str() {
        return Err(refused(
            "InputMismatch",
            format!(
                "the invocation's input {} is not the composition {scope} of the inputs and options the receipt names",
                inv["input_sha256"]
            ),
        ));
    }
    // 6
    let result = inv["result_sha256"].as_str().unwrap_or_default();
    if v["output_sha256"] != result {
        return Err(refused(
            "OutputMismatch",
            format!(
                "the receipt's output {} is not the invocation's result {result}",
                v["output_sha256"]
            ),
        ));
    }
    // 7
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
        return Err(refused(
            "ReceiptMismatch",
            format!(
                "the supplied {form} file (sha256 {given}, {} bytes) is not the final bytes the receipt names (sha256 {file_sha}, {} bytes)",
                bytes.len(),
                file["bytes"]
            ),
        ));
    }
    if !file["made_by"].is_null() {
        return Err(refused(
            "StepNotAdmitted",
            format!(
                "the {form} file is made by {}: no step but {COMPOSED_STEP} is admitted in a composed publication",
                file["made_by"]
            ),
        ));
    }
    let base = file["base_sha256"].as_str().unwrap_or_default();
    if base != result {
        return Err(refused(
            "OutputMismatch",
            format!("the {form} file is made from {base}, not the output {result}"),
        ));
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
    // 8
    let prune_evidence = PruneEvidenceMember::from_json(&v["prune_evidence"])?;
    Ok(CheckedComposition {
        receipt_sha256: sha256_hex(receipt.as_bytes()),
        file: (*file).clone(),
        file_sha256: given,
        invocation: inv.clone(),
        producer_fields,
        inputs,
        options,
        prune_evidence,
    })
}

/// One supplied input of [`check_composed_inputs`].
#[derive(Clone, Copy, Debug)]
pub enum Supplied<'a> {
    /// A writing: its form, its `/1` receipt's text (`None`: not supplied) and its bytes.
    Writing {
        /// The form.
        form: &'a str,
        /// The receipt's text.
        receipt: Option<&'a str>,
        /// The bytes.
        bytes: &'a [u8],
    },
    /// The unsplit store: its bytes, its producer report's bytes (`None`: not supplied) and the run's pin of it.
    Store {
        /// The store's bytes.
        bytes: &'a [u8],
        /// The producer report's bytes.
        report: Option<&'a [u8]>,
        /// The run's pin of the report.
        pin: &'a str,
    },
}

/// For a holder of the pieces (the step, the publication check): each named input supplied, in order and with the same
/// count, passes its admission ([`ComposedInput::admit`]; the store [`ComposedInput::admit_store`] ONLY with its
/// report and pin, C10 (d)), and its admitted entry equals the named one; the union of the writings' producers' fields
/// equals the invocation's.
///
/// # Errors
///
/// `InputUnreceipted`: a named input not supplied, at its place, or one without its receipt (report); `InputMismatch`:
/// an extra input, an admission that fails, an admitted entry that differs from the named one, a union that differs;
/// the store's own names (`InputUnreceipted`, `InputNotFinal`, `InputMismatch`, `ReceiptRefused`).
pub fn check_composed_inputs(
    checked: &CheckedComposition,
    supplied: &[Supplied<'_>],
) -> Result<(), String> {
    let mut union: BTreeSet<u64> = BTreeSet::new();
    for (i, named) in checked.inputs.iter().enumerate() {
        let Some(s) = supplied.get(i) else {
            return Err(refused(
                "InputUnreceipted",
                format!("the named input {} (place {i}) is not supplied", named.form),
            ));
        };
        let admitted = match *s {
            Supplied::Writing {
                form,
                receipt,
                bytes,
            } => {
                if form != named.form {
                    return Err(refused(
                        "InputUnreceipted",
                        format!(
                            "the named input {} (place {i}) is not supplied there ({form} is)",
                            named.form
                        ),
                    ));
                }
                let Some(r) = receipt else {
                    return Err(refused(
                        "InputUnreceipted",
                        format!("the input {form} is supplied without its receipt"),
                    ));
                };
                match ComposedInput::admit_with_producers(form, r, bytes) {
                    Ok((entry, producers)) => {
                        union.extend(producers);
                        entry
                    }
                    Err(e) if refusal_name(&e) == Some("InputUnreceipted") => return Err(e),
                    Err(e) => {
                        return Err(format!(
                            "InputMismatch: the input {form} does not pass its admission: {e}"
                        ));
                    }
                }
            }
            Supplied::Store { bytes, report, pin } => {
                if named.form != STORE_FORM {
                    return Err(refused(
                        "InputUnreceipted",
                        format!(
                            "the named input {} (place {i}) is not supplied there (the store is)",
                            named.form
                        ),
                    ));
                }
                let Some(r) = report else {
                    return Err(refused(
                        "InputUnreceipted",
                        "the store is supplied without its producer report".into(),
                    ));
                };
                ComposedInput::admit_store(bytes, r, pin)?
            }
        };
        if admitted != *named {
            return Err(refused(
                "InputMismatch",
                format!(
                    "the input {} admitted as {} differs from the entry the receipt names, {}",
                    named.form,
                    admitted.to_json(),
                    named.to_json()
                ),
            ));
        }
    }
    if supplied.len() > checked.inputs.len() {
        return Err(refused(
            "InputMismatch",
            format!(
                "{} inputs supplied, the receipt names {}",
                supplied.len(),
                checked.inputs.len()
            ),
        ));
    }
    let bound: BTreeSet<u64> = checked.producer_fields.iter().copied().collect();
    if union != bound {
        return Err(refused(
            "InputMismatch",
            format!(
                "the union of the pieces' producers' fields {union:?} is not the invocation's {bound:?}"
            ),
        ));
    }
    Ok(())
}

/// THE ONE COVERAGE FUNCTION (C11b (d''), C11c): every functional of the store's `Delta1` entry (every slot) has its
/// prune scope ([`crate::brst::prune_scope`], the sha256 of its canonical text, which `prune_certified` writes as the
/// invocation's `result_sha256`) equal to the `invocation.result_sha256` of at least one entry of `evidence`. An entry
/// that covers nothing is not refused (lower-order prunes may be carried); a store without `Delta1` has nothing to
/// cover. Shared by the release of the direct composition, the step before its receipt and [`check_prune_evidence`],
/// with no copy.
///
/// # Errors
///
/// `PruneEvidenceUncovered: <the uncovered prune_scope> … (refused)`.
pub fn prune_coverage(
    store: &crate::store::OrderStore,
    evidence: &[PruneEvidence],
) -> Result<(), String> {
    let Some(delta1) = store.entry("Delta1") else {
        return Ok(());
    };
    let covered: BTreeSet<&str> = evidence
        .iter()
        .map(|e| e.invocation.result_sha256.as_str())
        .collect();
    for (key, f) in &delta1.laurent {
        let scope = crate::brst::prune_scope(f);
        if !covered.contains(scope.as_str()) {
            return Err(refused(
                "PruneEvidenceUncovered",
                format!(
                    "{scope}: the prune_scope of the composed store's Delta1 functional at {key:?} is covered by no prune evidence"
                ),
            ));
        }
    }
    Ok(())
}

/// THE CHECK OF THE PRUNE EVIDENCE (with C11, C11a (d'), C11c (d)), in this order, so that each plant fires by its
/// name: (1) the evidence bytes' sha256 and length against the member (`ReceiptMismatch`); (2) the COVERED store's
/// sha256 and length against `covered_store` (`ReceiptMismatch`); (3) the entries read
/// ([`PruneEvidence::list_from_bytes`], `ReceiptRefused`), and their `invocation.input_sha256` list, in file order,
/// equal to the receipt's (`ReceiptMismatch`); (4) per entry: the invocation's `/1` digests, its boundary `prune`, and
/// its report's agreement with it (`obligations == candidates`, `kept == survivors`, `records == obligations - kept`;
/// `ReceiptRefused`), then [`PruneEvidence::check_binding`] with `model` (`ReceiptRefused`, `ExactInputMismatch`); (5)
/// the covered store read by `OrderStore`'s production reader (`ReceiptRefused`), then [`prune_coverage`]
/// (`PruneEvidenceUncovered`). `model` is the model the composition binds; this function does not compare it with the
/// receipt's model digest (the caller binds it first, C11f (2) (ii)). Returns the entries in file order.
///
/// # Errors
///
/// As above.
pub fn check_prune_evidence(
    checked: &CheckedComposition,
    evidence_bytes: &[u8],
    covered_store_bytes: &[u8],
    model: &crate::spec::Model,
) -> Result<Vec<PruneEvidence>, String> {
    let m = &checked.prune_evidence;
    // 1
    let got = sha256_hex(evidence_bytes);
    if got != m.file_sha256 || evidence_bytes.len() as u64 != m.bytes {
        return Err(refused(
            "ReceiptMismatch",
            format!(
                "the prune evidence file (sha256 {got}, {} bytes) is not the one the receipt names (sha256 {}, {} bytes)",
                evidence_bytes.len(),
                m.file_sha256,
                m.bytes
            ),
        ));
    }
    // 2
    let got = sha256_hex(covered_store_bytes);
    if got != m.covered_store.file_sha256
        || covered_store_bytes.len() as u64 != m.covered_store.bytes
    {
        return Err(refused(
            "ReceiptMismatch",
            format!(
                "the covered store (sha256 {got}, {} bytes) is not the one the receipt names (sha256 {}, {} bytes)",
                covered_store_bytes.len(),
                m.covered_store.file_sha256,
                m.covered_store.bytes
            ),
        ));
    }
    // 3
    let entries = PruneEvidence::list_from_bytes(evidence_bytes)?;
    let list: Vec<&str> = entries
        .iter()
        .map(|e| e.invocation.input_sha256.as_str())
        .collect();
    let named: Vec<&str> = m.input_sha256.iter().map(String::as_str).collect();
    if list != named {
        return Err(refused(
            "ReceiptMismatch",
            format!("the prune evidence file lists the inputs {list:?}, the receipt {named:?}"),
        ));
    }
    // 4
    for (i, e) in entries.iter().enumerate() {
        let inv = &e.invocation;
        let bad = |what: String| {
            refused(
                "ReceiptRefused",
                format!("prune evidence entry {i}: {what}"),
            )
        };
        for (k, d) in [
            ("input_sha256", &inv.input_sha256),
            ("result_sha256", &inv.result_sha256),
            ("records_sha256", &inv.records_sha256),
        ] {
            if !sha_form(d) {
                return Err(bad(format!("the invocation's {k} {d:?} is not a sha256")));
            }
        }
        if inv.boundary != Boundary::Prune {
            return Err(bad(format!(
                "the invocation's boundary is {}, not prune",
                inv.boundary.name()
            )));
        }
        let r = &e.report;
        if r.obligations != inv.candidates.len()
            || r.kept != inv.survivors.len()
            || r.obligations.checked_sub(r.kept) != Some(inv.records)
        {
            return Err(bad(format!(
                "the report (obligations {}, kept {}) does not agree with the invocation ({} candidates, {} survivors, {} records)",
                r.obligations,
                r.kept,
                inv.candidates.len(),
                inv.survivors.len(),
                inv.records
            )));
        }
        e.check_binding(model)
            .map_err(|t| t.replacen(": ", &format!(": prune evidence entry {i}: "), 1))?;
    }
    // 5
    let text = std::str::from_utf8(covered_store_bytes).map_err(|e| {
        refused(
            "ReceiptRefused",
            format!("the covered store is not UTF-8: {e}"),
        )
    })?;
    let store = crate::store::OrderStore::from_native_json(model, text).map_err(|e| {
        refused(
            "ReceiptRefused",
            format!("the covered store does not read: {e}"),
        )
    })?;
    prune_coverage(&store, &entries)?;
    Ok(entries)
}
