//! THE RESULT FILE of an order step ((A), the acceptance row and the pin): `feynkit-renorm-d18-result/3`, the three
//! items parsed: the identity of the result, its entries (the AGREED list of `l`, `T` and the scheme), and per agreed
//! entry and key the sha256 of the slot's STORED string, the zero slots by name. [`write_result`] is its one writer.
//!
//! **Limit** ([`LIMIT`], in every file): a result admitted this way is pinned by acceptance, not re-decided in
//! independent fields. The writer decides no value, power or covariance: it digests what the store bound to the step
//! record holds. The library's `is_zero()` decides only whether a stored slot is listed as a slot or a zero slot.
//!
//! Written against the DECLARED model: the entries come from [`crate::order_loop::order_entries`] and the scheme stamp,
//! the store is read on the model its step record names (the header's, by the binding) as [`bind_model`] admits it on
//! the run's model file, and no model name, multiplicity or field name occurs here.
//!
//! The binding of a step record (its pin, the project's ledger, the store, the model file, the target and the model
//! name) is ONE function, [`bind_step`], called here and by every tool that decides on a store.
//!
//! Refused by name (the first word of the text; the first that applies fires, in this order):
//! [`WRITER_UNIDENTIFIED`], [`INPUT`], [`DIGEST_MISMATCH`] (the pin), [`RECORD_NOT_FINAL`] (the project's ledger of
//! step records, [`crate::ng_compare::Ledger::from_step_record`]), [`DIGEST_MISMATCH`] (store, model file, target,
//! model name), [`RECORD_COPIES_DISAGREE`], [`PRODUCER_UNBOUND`], [`UNVERIFIED_FITS`], [`SCHEME_UNKNOWN`],
//! [`ENTRY_ORDER_DISAGREES`] and [`OUTSIDE_AGREED_LIST`] (per store entry), [`AGREED_ENTRY_MISSING`],
//! [`AGREED_KEY_MISSING`], [`MODEL_UNBOUND`] (the record's port model at its order, admitted by [`bind_model`] on the
//! run's model file; an unknown built-in name is refused here), [`INPUT`] (the library's store reader).
//!
//! The tools that decide on a store are bound by [`bind_tool`]: [`bind_step`] (its ledger reading the record without
//! its fits, as for the writer), the record's copies (the writer's step 4, ONE function), the fits (the writer's
//! [`UNVERIFIED_FITS`], the only check of them), the model file's name, [`bind_model`] and the
//! record's sampling; their verdicts state [`MODEL_BINDING_LIMIT`] and [`RECORD_ADMISSION_LIMIT`].

use std::collections::BTreeMap;
use std::fmt;

use serde_json::{Value, json};

use crate::group_graphs::sha256_hex;
use crate::order_loop::{OrderEntryKind, order_entries};
use crate::store::{LaurentKey, OrderStore, parse_key};

/// The format of the result file.
pub const FORMAT: &str = "feynkit-renorm-d18-result/3";

/// The limit every file states ([`crate::d18_result::LIMIT`] is compared with it word for word).
pub const LIMIT: &str = "pinned by acceptance, not re-decided in independent fields (D-18 (A), coordinator 2026-12-09T22:10Z point 3)";

/// The value form the direct method stamps on its stores (`provenance.value_form`): a copy of
/// `direct::DIRECT_KEY_FORM`.
pub const DIRECT_VALUE_FORM: &str = "bmhv_direct/1";

/// The producer build commits whose step records may lack `fit_verification` (written before the producer stated
/// it; their step refused every unverified fit before the store, `order_l::refuse_unverified_fits`). A CLOSED list:
/// any other record without the field is refused [`UNVERIFIED_FITS`]. RUN-specific: the producer adopted for it.
pub const FITS_UNSTATED_PRODUCERS: &[&str] = &["19a90584279f403f2e2c32b08c1d402a84312fcf"];

/// The three bases files of a step record (`inputs.bases`, `header.bases_sha256`), the file's `x_l.bases_sha256`.
pub const BASES_KEYS: [&str; 3] = ["breaking", "counterterm", "singular"];

/// The writer's own build is not identified by a full commit (`build_identity::is_full_commit`).
pub const WRITER_UNIDENTIFIED: &str = "WriterUnidentified";
/// A file that is not JSON, a missing or mistyped field, a digest that is not 64 hexadecimal digits, a store the
/// library's reader refuses.
pub const INPUT: &str = "Input";
/// The step record's sha256 is not the caller's pin; the store's or the model file's sha256 is not the one the record
/// states; the store's header target or model is not the record's.
pub const DIGEST_MISMATCH: &str = "DigestMismatch";
/// The project's ledger of step records ([`crate::ng_compare::Ledger::from_step_record`]) refuses the record: not
/// passed, not final, bases not admitted, incomplete. Its text is kept after this name.
pub const RECORD_NOT_FINAL: &str = "RecordNotFinal";
/// Two copies inside the step record differ: `inputs.binding.pin` and `provenance.records_binding_pin` (and
/// `header.binding.pin`, `header.binding.sha256` where stated); `inputs.plan.sha256` and `header.plan_sha256` (where
/// stated); `inputs.bases` and `header.bases_sha256` (each exactly [`BASES_KEYS`]); `inputs.model.sha256` and
/// `header.model_file_sha256`; at order 1 a record that states `inputs.lower_store`; at order 2 or more
/// `inputs.lower_store.sha256` and every other copy of the lower store's sha256 that the record states
/// (`header.lower_store_sha256`, and the ledger's `lower_store.sha256`, `lower_store.provenance.lower_store_sha256`).
pub const RECORD_COPIES_DISAGREE: &str = "RecordCopiesDisagree";
/// The producer binary is not bound: its file name is not the first word of the record's `header.tool`; the
/// producer's `SHA256SUMS` does not list exactly one sha256 under that name, equal to the binary's; or the record's
/// `header.build_commit` is not a full commit starting with the short commit that names the sums' directory.
pub const PRODUCER_UNBOUND: &str = "ProducerUnbound";
/// `fit_verification` absent for a producer outside [`FITS_UNSTATED_PRODUCERS`]; or stated with `unverified` not 0,
/// `verified` not `fits`, or `unverified` not `fits - verified`; or not three counts.
pub const UNVERIFIED_FITS: &str = "UnverifiedFits";
/// No scheme stamp, two that differ, or one that is neither value form.
pub const SCHEME_UNKNOWN: &str = "SchemeUnknown";
/// A store entry whose NAME states a loop order (`order_loop::order_of_entry`) other than its `loop_order`.
pub const ENTRY_ORDER_DISAGREES: &str = "EntryOrderDisagrees";
/// An order-`l` entry (or one above `l`) outside the agreed list, an agreed entry of another loop order, or a key of
/// an agreed entry outside its agreed keys.
pub const OUTSIDE_AGREED_LIST: &str = "OutsideAgreedList";
/// An agreed entry the store does not hold.
pub const AGREED_ENTRY_MISSING: &str = "AgreedEntryMissing";
/// An agreed key that an agreed entry of the store does not hold (a zero is never decided by absence).
pub const AGREED_KEY_MISSING: &str = "AgreedKeyMissing";

/// A refusal of [`write_result`]: its stable name and what was found.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ResultRefusal {
    /// The stable name (one of the constants of this module).
    pub name: &'static str,
    /// What was found.
    pub detail: String,
}

impl fmt::Display for ResultRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name, self.detail)
    }
}

impl std::error::Error for ResultRefusal {}

/// What [`write_result`] reads: the bytes of the four files, the two digests the caller holds, and two names.
#[derive(Clone, Copy, Debug)]
pub struct ResultInputs<'a> {
    /// The order step's record (`feynkit-mu-ladder order-step`'s report), as written.
    pub step_record: &'a [u8],
    /// The sha256 the step record is pinned by (from where the record was adopted, e.g. its `SHA256SUMS`).
    pub step_record_sha256: &'a str,
    /// The store the step wrote, as written (decompressed).
    pub store: &'a [u8],
    /// The model file of the run (the record's `inputs.model`).
    pub model_file: &'a [u8],
    /// The sha256 of the binary that ran the step, computed by the caller from the binary's bytes.
    pub producer_binary_sha256: &'a str,
    /// The binary's file name, under which the producer's `SHA256SUMS` lists it.
    pub producer_binary_name: &'a str,
    /// The bytes of the producer's `SHA256SUMS` (the adopted `bin/<short commit>/SHA256SUMS`).
    pub producer_sums: &'a [u8],
    /// The name of the directory that holds that `SHA256SUMS`: the producer's short commit.
    pub producer_sums_dir: &'a str,
}

fn refusal(name: &'static str, detail: impl Into<String>) -> ResultRefusal {
    ResultRefusal { name, detail: detail.into() }
}

fn hex64(text: &str) -> bool {
    text.len() == 64 && text.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

/// A field that must be a digest.
fn digest_at(v: &Value, at: &str) -> Result<String, ResultRefusal> {
    v.as_str()
        .filter(|s| hex64(s))
        .map(str::to_owned)
        .ok_or_else(|| refusal(INPUT, format!("the step record's {at} is not a sha256 (64 lower-case hexadecimal digits): {v}")))
}

/// A field that is a digest or `null`.
fn optional_digest_at(v: &Value, at: &str) -> Result<Option<String>, ResultRefusal> {
    if v.is_null() { Ok(None) } else { digest_at(v, at).map(Some) }
}

fn text_at<'v>(v: &'v Value, at: &str) -> Result<&'v str, ResultRefusal> {
    v.as_str().ok_or_else(|| refusal(INPUT, format!("the step record states no {at} (a string)")))
}

fn order_at(v: &Value, at: &str) -> Result<u32, ResultRefusal> {
    v.as_u64()
        .and_then(|x| u32::try_from(x).ok())
        .ok_or_else(|| refusal(INPUT, format!("{at} is not a non-negative integer: {v}")))
}

/// An object of exactly the three [`BASES_KEYS`], each a digest.
fn bases_at(v: &Value, at: &str) -> Result<BTreeMap<String, String>, ResultRefusal> {
    let obj = v.as_object().ok_or_else(|| refusal(INPUT, format!("the step record states no {at} (an object)")))?;
    let mut out = BTreeMap::new();
    for (k, x) in obj {
        out.insert(k.clone(), digest_at(x, &format!("{at}.{k}"))?);
    }
    Ok(out)
}

/// The scheme of a result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Scheme {
    Tagged,
    Direct,
}

impl Scheme {
    fn as_str(self) -> &'static str {
        match self {
            Scheme::Tagged => "tagged",
            Scheme::Direct => "direct",
        }
    }
}

/// The stamp: the store header's `provenance.value_form` (or `provenance.direct.value_form`) when the store states
/// one, the record's `solve_admission.value_form` otherwise; both stated and different is no stamp.
fn scheme_of(store: &Value, record: &Value) -> Result<(Scheme, String), ResultRefusal> {
    let prov = &store["header"]["provenance"];
    let from_store = prov["value_form"].as_str().or_else(|| prov["direct"]["value_form"].as_str());
    let from_record = record["solve_admission"]["value_form"].as_str();
    let stamp = match (from_store, from_record) {
        (Some(s), Some(r)) if s != r => {
            return Err(refusal(SCHEME_UNKNOWN, format!(
                "the store's stamp {s:?} (header.provenance) and the record's {r:?} (solve_admission.value_form) differ"
            )));
        }
        (Some(s), _) => s,
        (None, Some(r)) => r,
        (None, None) => {
            return Err(refusal(SCHEME_UNKNOWN, "neither the store (header.provenance.value_form) nor the record (solve_admission.value_form) states a value form"));
        }
    };
    let scheme = if stamp == crate::networks::formats::VALUE_FORM {
        Scheme::Tagged
    } else if stamp == DIRECT_VALUE_FORM {
        Scheme::Direct
    } else {
        return Err(refusal(SCHEME_UNKNOWN, format!(
            "the value form {stamp:?} is neither the tagged {:?} nor the direct {DIRECT_VALUE_FORM:?}",
            crate::networks::formats::VALUE_FORM
        )));
    };
    Ok((scheme, stamp.to_owned()))
}

/// The AGREED entries of order `l` of a store of target `t` in `scheme`, with their keys sorted ascending by `(r, e)`
/// (the key order of `store_shape`): TAGGED, [`order_entries`]; DIRECT, its singular and restoring entries, then
/// `a<l>` on `(0, n)`, `0 <= n <= t - l`, if and only if `l <= t - 1` (`direct_closing::store_shape`).
fn agreed_entries(l: u32, t: u32, scheme: Scheme) -> Result<Vec<(String, Vec<LaurentKey>)>, ResultRefusal> {
    let all = order_entries(l, t).map_err(|e| refusal(INPUT, format!("the order and target of the record: {e}")))?;
    let mut out: Vec<(String, Vec<LaurentKey>)> = match scheme {
        Scheme::Tagged => all.into_iter().map(|e| (e.name, e.keys)).collect(),
        Scheme::Direct => {
            let mut out: Vec<(String, Vec<LaurentKey>)> = all
                .into_iter()
                .filter(|e| matches!(e.kind, OrderEntryKind::Singular | OrderEntryKind::Restoring))
                .map(|e| (e.name, e.keys))
                .collect();
            if l < t {
                let depth = i32::try_from(t - l).map_err(|e| refusal(INPUT, e.to_string()))?;
                out.push((format!("a{l}"), (0..=depth).map(|n| (0u32, n)).collect()));
            }
            out
        }
    };
    for (_, keys) in &mut out {
        keys.sort_unstable();
        keys.dedup();
    }
    Ok(out)
}

/// The producer's `SHA256SUMS` lines (`<64 hex>  <name>` or `<64 hex> *<name>`) that name `name`.
fn sums_listing<'s>(sums: &'s str, name: &str) -> Vec<&'s str> {
    sums.lines()
        .filter_map(|line| {
            let (hex, rest) = line.split_at_checked(64)?;
            let file = rest.strip_prefix("  ").or_else(|| rest.strip_prefix(" *"))?;
            (file == name).then_some(hex)
        })
        .collect()
}

/// Every field of the step record the writer reads, read before any check (`Input` fires first).
struct RecordFields<'r> {
    order: u32,
    target: u32,
    store_sha256: String,
    model_sha256: String,
    model_file_sha256: String,
    port_model: &'r str,
    tool: &'r str,
    build_commit: &'r str,
    binding_pin: String,
    binding_kind: &'r str,
    records_binding_pin: String,
    header_binding_pin: Option<String>,
    header_binding_sha256: Option<String>,
    plan_sha256: String,
    header_plan_sha256: Option<String>,
    inputs_lower_stated: bool,
    header_lower_store: Option<String>,
    ledger_lower_store: Option<String>,
    ledger_lower_provenance: Option<String>,
    bases: BTreeMap<String, String>,
    header_bases: BTreeMap<String, String>,
    component_model: Option<String>,
    lower_store: Option<String>,
}

fn record_fields(record: &Value) -> Result<RecordFields<'_>, ResultRefusal> {
    let inputs = &record["inputs"];
    let header = &record["header"];
    let order = order_at(&record["order"], "the record's order")?;
    let lower_store = optional_digest_at(&inputs["lower_store"]["sha256"], "inputs.lower_store.sha256")?;
    if order >= 2 && lower_store.is_none() {
        return Err(refusal(INPUT, format!("order {order} without the sha256 of its lower store (inputs.lower_store.sha256)")));
    }
    Ok(RecordFields {
        order,
        target: order_at(&record["target"], "the record's target")?,
        store_sha256: digest_at(&record["store"]["sha256"], "store.sha256")?,
        model_sha256: digest_at(&inputs["model"]["sha256"], "inputs.model.sha256")?,
        model_file_sha256: digest_at(&header["model_file_sha256"], "header.model_file_sha256")?,
        port_model: text_at(&header["port_model"], "header.port_model")?,
        tool: text_at(&header["tool"], "header.tool")?,
        build_commit: text_at(&header["build_commit"], "header.build_commit")?,
        binding_pin: digest_at(&inputs["binding"]["pin"], "inputs.binding.pin")?,
        binding_kind: text_at(&inputs["binding"]["kind"], "inputs.binding.kind")?,
        records_binding_pin: digest_at(&record["provenance"]["records_binding_pin"], "provenance.records_binding_pin")?,
        header_binding_pin: optional_digest_at(&header["binding"]["pin"], "header.binding.pin")?,
        header_binding_sha256: optional_digest_at(&header["binding"]["sha256"], "header.binding.sha256")?,
        plan_sha256: digest_at(&inputs["plan"]["sha256"], "inputs.plan.sha256")?,
        header_plan_sha256: optional_digest_at(&header["plan_sha256"], "header.plan_sha256")?,
        inputs_lower_stated: !inputs["lower_store"].is_null(),
        header_lower_store: optional_digest_at(&header["lower_store_sha256"], "header.lower_store_sha256")?,
        ledger_lower_store: optional_digest_at(&record["lower_store"]["sha256"], "lower_store.sha256")?,
        ledger_lower_provenance: optional_digest_at(
            &record["lower_store"]["provenance"]["lower_store_sha256"],
            "lower_store.provenance.lower_store_sha256",
        )?,
        bases: bases_at(&inputs["bases"], "inputs.bases")?,
        header_bases: bases_at(&header["bases_sha256"], "header.bases_sha256")?,
        component_model: optional_digest_at(&inputs["component_model"], "inputs.component_model")?,
        lower_store,
    })
}

/// The file's `identity.fit_verification` (decided page), or the refusal [`UNVERIFIED_FITS`].
fn fit_verification(record: &Value, producer_commit: &str) -> Result<Value, ResultRefusal> {
    let Some(fv) = record.get("fit_verification") else {
        if FITS_UNSTATED_PRODUCERS.contains(&producer_commit) {
            return Ok(json!({"stated": false, "fits": null, "verified": null, "unverified": null}));
        }
        return Err(refusal(UNVERIFIED_FITS, format!(
            "the step record states no fit_verification and its producer {producer_commit:?} is not on the closed list {FITS_UNSTATED_PRODUCERS:?}"
        )));
    };
    let count = |k: &str| fv[k].as_u64();
    let (Some(fits), Some(verified), Some(unverified)) = (count("fits"), count("verified"), count("unverified")) else {
        return Err(refusal(UNVERIFIED_FITS, format!("fit_verification is not three counts (fits, verified, unverified): {fv}")));
    };
    if verified != fits {
        return Err(refusal(UNVERIFIED_FITS, format!("fit_verification.verified = {verified}, not fits = {fits}")));
    }
    // with verified = fits, this is unverified = 0: every unverified fit is refused here
    if fits.checked_sub(verified) != Some(unverified) {
        return Err(refusal(UNVERIFIED_FITS, format!(
            "the step record states unverified fits: fit_verification.unverified = {unverified}, not fits - verified = {fits} - {verified}"
        )));
    }
    Ok(json!({"stated": true, "fits": fits, "verified": verified, "unverified": unverified}))
}

/// What [`bind_step`] reads: the bytes it hashes, and the values its caller has already parsed from them (the
/// binding parses nothing).
#[derive(Clone, Copy, Debug)]
pub struct StepBinding<'a> {
    /// The step record's bytes, as written.
    pub step_record: &'a [u8],
    /// The pin the caller holds for them.
    pub step_record_sha256: &'a str,
    /// The step record, parsed by the caller from [`Self::step_record`].
    pub record: &'a Value,
    /// The record's `target`.
    pub record_target: u32,
    /// The record's `store.sha256`.
    pub record_store_sha256: &'a str,
    /// The record's `inputs.model.sha256`.
    pub record_model_sha256: &'a str,
    /// The record's `header.port_model`.
    pub record_port_model: &'a str,
    /// The store's bytes, as written (decompressed).
    pub store: &'a [u8],
    /// The store header's `target`, parsed by the caller.
    pub store_target: u32,
    /// The store header's `model`, parsed by the caller.
    pub store_model: &'a str,
    /// The model file's bytes.
    pub model_file: &'a [u8],
}

/// The digests [`bind_step`] computed and checked.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Bound {
    /// The step record's sha256 (equal to its pin).
    pub step_record_sha256: String,
    /// The store's sha256 (equal to the record's `store.sha256`).
    pub store_sha256: String,
    /// The model file's sha256 (equal to the record's `inputs.model.sha256`).
    pub model_file_sha256: String,
}

/// THE BINDING OF A STEP RECORD (one function, called by `d18-result` and by every tool that decides on a store), in
/// this order, the first that applies refused by name:
/// 1. the record's bytes have the pin's sha256, else [`DIGEST_MISMATCH`];
/// 2. the record is final: the project's ledger of step records ([`crate::ng_compare::Ledger::from_step_record`])
///    admits it, read without its `fit_verification` (every caller checks that member itself, more strictly: the
///    writer's row on it, [`UNVERIFIED_FITS`]), else [`RECORD_NOT_FINAL`] with the ledger's text;
/// 3. the store's bytes have the record's `store.sha256`, the model file's bytes the record's `inputs.model.sha256`,
///    and the store header's `target` and `model` are the record's `target` and `header.port_model`, else
///    [`DIGEST_MISMATCH`].
///
/// It parses nothing: the caller reads every value first (its own [`INPUT`] refusals fire before this function).
///
/// # Errors
///
/// A [`ResultRefusal`] named [`DIGEST_MISMATCH`] or [`RECORD_NOT_FINAL`].
pub fn bind_step(b: &StepBinding<'_>) -> Result<Bound, ResultRefusal> {
    // 1. the record against its pin
    let step_sha256 = sha256_hex(b.step_record);
    if step_sha256 != b.step_record_sha256 {
        return Err(refusal(DIGEST_MISMATCH, format!(
            "the step record's bytes have sha256 {step_sha256}; it is pinned by {}", b.step_record_sha256
        )));
    }
    // 2. the project's ledger of step records (pass, final, bases admission, completeness), reading the record without
    // fit_verification: every caller checks that member itself, more strictly (UNVERIFIED_FITS, in write_result and in
    // bind_tool)
    let mut read = b.record.clone();
    if let Some(o) = read.as_object_mut() {
        o.remove("fit_verification");
    }
    let read = &read;
    crate::ng_compare::Ledger::from_step_record("the step record", read, Some(step_sha256.clone()))
        .map_err(|e| refusal(RECORD_NOT_FINAL, e.to_string()))?;
    // 3. the store, the model file, the target and the model name against the record
    let store_sha256 = sha256_hex(b.store);
    if store_sha256 != b.record_store_sha256 {
        return Err(refusal(DIGEST_MISMATCH, format!(
            "the store's bytes have sha256 {store_sha256}; its record states {} (store.sha256)", b.record_store_sha256
        )));
    }
    let model_sha256 = sha256_hex(b.model_file);
    if model_sha256 != b.record_model_sha256 {
        return Err(refusal(DIGEST_MISMATCH, format!(
            "the model file's bytes have sha256 {model_sha256}; the record states {} (inputs.model.sha256)", b.record_model_sha256
        )));
    }
    if b.store_target != b.record_target || b.store_model != b.record_port_model {
        return Err(refusal(DIGEST_MISMATCH, format!(
            "the store states target {} and model {:?}; its record target {} and model {:?}",
            b.store_target, b.store_model, b.record_target, b.record_port_model
        )));
    }
    Ok(Bound { step_record_sha256: step_sha256, store_sha256, model_file_sha256: model_sha256 })
}

// ------------------------------------------------------------------------------- the tools that decide on a store

/// The step record's port model cannot be shown to be the model file's model ([`bind_model`]): no built-in of that
/// name, or the library's reader of the model file refuses it for that port model.
pub const MODEL_UNBOUND: &str = "ModelUnbound";

/// THE LIMIT OF ROUTE (C) ([`bind_model`]): every verdict of the four tools that decide on a store (`covariance`,
/// `bcheck`, `ng-decode-check`, `reality`) carries this text, in a JSON verdict as the string member `model_binding`,
/// in a text verdict as a line of its own (it begins `model: `). The reader checks the file's reverse map with the
/// record's built-in ([`bind_model`]); identity is still not shown.
pub const MODEL_BINDING_LIMIT: &str = "model: the record's built-in, accepted structurally by the reader on the file, its reverse map checked against that built-in by reverse_map::check_rows; identity not shown";

/// THE LIMIT OF THE RECORD'S ADMISSION: the pin is the caller's and "final" is the record's own field, so a binding
/// shows a record consistent with its store and model file, not accepted. Every verdict of the four tools carries this
/// text beside [`MODEL_BINDING_LIMIT`], in a JSON verdict as the string member `record_admission`, in a text verdict as
/// a line of its own. The result file does not carry it.
pub const RECORD_ADMISSION_LIMIT: &str =
    "record: admitted by its own fields under the caller's pin; acceptance is shown only by an accepted row naming binding.step_record.sha256";

/// How `reality`'s parameters file is bound: the member `bound_by` of the verdict's `parameters_file`, exactly
/// this text.
pub const PARAMETERS_BOUND_BY: &str = "the caller's pin (--parameters-sha256); no step record names this file";

/// The options by which a tool that decides on a store is bound: `--step <record>`, `--step-sha256 <pin>` and
/// `--model-file <the run's model file>`, as the tool read them. A `declared:` statement does not bind, and `--model`
/// does not bind (given alone or beside a record: the model is the one the step record names). Returns the three
/// values.
///
/// # Errors
///
/// [`INPUT`], naming the option.
pub fn tool_options<'a>(
    step: Option<&'a str>,
    step_sha256: Option<&'a str>,
    model_file: Option<&'a str>,
    model: Option<&str>,
) -> Result<(&'a str, &'a str, &'a str), ResultRefusal> {
    if let Some(m) = model {
        let with = if step.is_some() { "beside a step record" } else { "with no step record" };
        return Err(refusal(INPUT, format!(
            "--model {m:?} {with}: --model does not bind; the model is the one the store's step record names (--step, --step-sha256, --model-file)"
        )));
    }
    let step = step.ok_or_else(|| refusal(INPUT, "no step record: a tool that decides on a store is bound by --step <record> --step-sha256 <pin> --model-file <the run's model file>"))?;
    if step.starts_with("declared:") {
        return Err(refusal(INPUT, format!("--step {step:?}: a declared: statement does not bind; the store is bound by its step record")));
    }
    let pin = step_sha256.ok_or_else(|| refusal(INPUT, "--step without --step-sha256 (the record's pin)"))?;
    let file = model_file.ok_or_else(|| refusal(INPUT, "--step without --model-file (the run's model file)"))?;
    Ok((step, pin, file))
}

/// What a tool that decides on a store gives [`bind_tool`]: the bytes of the step record, the store and the model file,
/// and the values the TOOL parsed from them (the binding parses nothing).
#[derive(Clone, Copy, Debug)]
pub struct ToolBinding<'a> {
    /// The step record's bytes.
    pub step_record: &'a [u8],
    /// Their pin (the caller's `--step-sha256`).
    pub step_record_sha256: &'a str,
    /// The step record, parsed by the tool.
    pub record: &'a Value,
    /// The store's bytes (decompressed).
    pub store: &'a [u8],
    /// The store, parsed by the tool.
    pub store_doc: &'a Value,
    /// The model file's bytes.
    pub model_file: &'a [u8],
    /// The model file, parsed by the tool.
    pub model_doc: &'a Value,
}

/// The model a tool decides on, bound by the store's step record ([`bind_tool`]), with the record's copies that the
/// binding admitted (`record_copies`) for the checks of the tools' other inputs ([`bind_run_records`],
/// [`bind_basis`]).
#[derive(Debug)]
pub struct BoundModel {
    /// The digests the binding checked.
    pub bound: Bound,
    /// The record's loop order.
    pub order: u32,
    /// The record's target.
    pub target: u32,
    /// The record's `header.port_model`.
    pub port_model: String,
    /// The port model, as the step that wrote the store built it ([`crate::classes::step_model`] at the record's
    /// order: a symbolic multiplicity at the step's sampling size), admitted by [`bind_model`].
    pub model: crate::spec::Model,
    /// The record's `inputs.binding.pin` (the pin of the run's gate verdict), its copies admitted.
    pub binding_pin: String,
    /// The record's `inputs.plan.sha256`, its copy admitted.
    pub plan_sha256: String,
    /// The record's `inputs.bases` (exactly [`BASES_KEYS`]), its copy admitted.
    pub bases: BTreeMap<String, String>,
}

/// The record's `header.port_sampling` as [`bind_tool`] compares it: `null`, or the four counts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct StatedSampling {
    loop_order: u64,
    minimum: u64,
    margin: u64,
    size: u64,
}

fn stated_sampling(v: &Value) -> Result<Option<StatedSampling>, ResultRefusal> {
    if v.is_null() {
        return Ok(None);
    }
    let count = |k: &str| {
        v[k].as_u64()
            .ok_or_else(|| refusal(INPUT, format!("the step record's header.port_sampling.{k} is not a non-negative integer: {}", v[k])))
    };
    Ok(Some(StatedSampling { loop_order: count("loop_order")?, minimum: count("minimum")?, margin: count("margin")?, size: count("size")? }))
}

/// The record's sampling against the model [`bind_model`] built: built at margin 0 only, so a stated margin other than
/// 0 is refused; a symbolic model's sampling (loop order, minimum, margin, size) equal to the record's; `null` only
/// for a model with a numeric multiplicity.
fn check_sampling(stated: Option<StatedSampling>, order: u32, model: &crate::spec::Model) -> Result<(), ResultRefusal> {
    let built = model.sampling();
    match (stated, built) {
        (None, None) => Ok(()),
        (Some(s), _) if s.margin != 0 => Err(refusal(DIGEST_MISMATCH, format!(
            "the step record states the sampling margin {} (header.port_sampling.margin); the tools build the port model at margin 0 only",
            s.margin
        ))),
        (Some(s), Some(b)) => {
            let want = StatedSampling { loop_order: u64::from(order), minimum: b.minimum as u64, margin: b.margin as u64, size: b.size() as u64 };
            if s == want {
                Ok(())
            } else {
                Err(refusal(DIGEST_MISMATCH, format!(
                    "the step record states the sampling {s:?} (header.port_sampling); the port model {} is built at {want:?}",
                    model.name()
                )))
            }
        }
        (None, Some(b)) => Err(refusal(DIGEST_MISMATCH, format!(
            "the step record states no sampling (header.port_sampling null); the port model {} has a symbolic multiplicity, built at size {}",
            model.name(),
            b.size()
        ))),
        (Some(s), None) => Err(refusal(DIGEST_MISMATCH, format!(
            "the step record states the sampling {s:?} (header.port_sampling); the port model {} has a numeric multiplicity",
            model.name()
        ))),
    }
}

/// THE MODEL OF A TOOL THAT DECIDES ON A STORE, bound by the store's step record, the first that applies refused by
/// name:
/// - [`INPUT`]: the pin is not 64 hexadecimal digits; a field the writer reads of the record missing or mistyped, or
///   its `header.port_sampling` neither `null` nor four counts; the store's header states no `model` or `target`; the
///   model file states no `name`, or is not UTF-8;
/// - [`bind_step`], with the project's ledger reading the record without its `fit_verification`, as for the writer:
///   [`DIGEST_MISMATCH`] (the pin), [`RECORD_NOT_FINAL`], [`DIGEST_MISMATCH`] (the store, the model file, the store
///   header's target and model against the record);
/// - [`RECORD_COPIES_DISAGREE`]: the same function (`record_copies`);
/// - [`UNVERIFIED_FITS`]: the same function, the only check of the fits here (a stated `unverified` other than 0
///   included). The writer's check `ProducerUnbound` does not apply: the tools take no producer sums;
/// - [`DIGEST_MISMATCH`]: the model file's `name` is not the record's `header.port_model`;
/// - [`MODEL_UNBOUND`], by [`bind_model`];
/// - [`DIGEST_MISMATCH`]: the record's sampling is not the model built (`check_sampling`).
///
/// # Errors
///
/// A [`ResultRefusal`] named as above.
pub fn bind_tool(t: &ToolBinding<'_>) -> Result<BoundModel, ResultRefusal> {
    // Input: every value read before any check
    if !hex64(t.step_record_sha256) {
        return Err(refusal(INPUT, format!(
            "the step record's pin {:?} is not a sha256 (64 lower-case hexadecimal digits)", t.step_record_sha256
        )));
    }
    let rec = record_fields(t.record)?;
    let sampling = stated_sampling(&t.record["header"]["port_sampling"])?;
    let header = &t.store_doc["header"];
    let store_model = header["model"].as_str().ok_or_else(|| refusal(INPUT, "the store's header declares no model"))?;
    let store_target = order_at(&header["target"], "the store's header target")?;
    let file_name = t.model_doc["name"].as_str().ok_or_else(|| refusal(INPUT, "the model file states no name"))?;
    let model_text =
        std::str::from_utf8(t.model_file).map_err(|e| refusal(INPUT, format!("the model file is not UTF-8: {e}")))?;
    // the pin, the ledger, the store, the model file, the target and the store's model against the record
    let bound = bind_step(&StepBinding {
        step_record: t.step_record,
        step_record_sha256: t.step_record_sha256,
        record: t.record,
        record_target: rec.target,
        record_store_sha256: &rec.store_sha256,
        record_model_sha256: &rec.model_sha256,
        record_port_model: rec.port_model,
        store: t.store,
        store_target,
        store_model,
        model_file: t.model_file,
    })?;
    // the record's copies and its fits, as the writer reads them
    record_copies(&rec, t.record)?;
    fit_verification(t.record, rec.build_commit)?;
    // the model file's name
    if file_name != rec.port_model {
        return Err(refusal(DIGEST_MISMATCH, format!(
            "the model file names the model {file_name:?}; the step record's port model is {:?} (header.port_model)", rec.port_model
        )));
    }
    let model = bind_model(rec.port_model, rec.order, model_text)?;
    check_sampling(sampling, rec.order, &model)?;
    Ok(BoundModel {
        bound,
        order: rec.order,
        target: rec.target,
        port_model: rec.port_model.to_owned(),
        model,
        binding_pin: rec.binding_pin,
        plan_sha256: rec.plan_sha256,
        bases: rec.bases,
    })
}

/// The run's gate verdict and plan of a tool that reads class records (`bcheck`, `ng-decode-check`), tied to the
/// store's step record, after [`bind_tool`] and before the tool reads anything else: the caller's `--verdict-sha256` is
/// the record's `inputs.binding.pin`, and the plan's bytes have the record's `inputs.plan.sha256` (the copies
/// [`bind_tool`] admitted), else [`DIGEST_MISMATCH`] naming both values and the member. The verdict's bytes are checked
/// against that pin by the library's binding of the records (`mu_ladder::binding::VerifiedBinding::admit`), the records
/// against the verdict's digests by its `read_records`.
///
/// # Errors
///
/// [`DIGEST_MISMATCH`].
pub fn bind_run_records(b: &BoundModel, verdict_sha256: &str, plan: &[u8]) -> Result<(), ResultRefusal> {
    if verdict_sha256 != b.binding_pin {
        return Err(refusal(DIGEST_MISMATCH, format!(
            "--verdict-sha256 {verdict_sha256} is not the step record's inputs.binding.pin {}", b.binding_pin
        )));
    }
    let plan_sha256 = sha256_hex(plan);
    if plan_sha256 != b.plan_sha256 {
        return Err(refusal(DIGEST_MISMATCH, format!(
            "the plan's bytes have sha256 {plan_sha256}; the step record states {} (inputs.plan.sha256)", b.plan_sha256
        )));
    }
    Ok(())
}

/// A bases file of a tool (`reality`'s basis Q: `key` `counterterm`) tied to the store's step record: its bytes
/// (as written, compressed) have the record's `inputs.bases.<key>`, else [`DIGEST_MISMATCH`]; checked for every
/// bound record, before the basis reader runs.
///
/// # Errors
///
/// [`DIGEST_MISMATCH`]; [`INPUT`] for a key outside [`BASES_KEYS`].
pub fn bind_basis(b: &BoundModel, key: &str, bytes: &[u8]) -> Result<String, ResultRefusal> {
    let want = b.bases.get(key).ok_or_else(|| refusal(INPUT, format!("{key:?} is not one of the bases {BASES_KEYS:?}")))?;
    let sha256 = sha256_hex(bytes);
    if sha256 != *want {
        return Err(refusal(DIGEST_MISMATCH, format!(
            "the basis file's bytes have sha256 {sha256}; the step record {} states {want} (inputs.bases.{key})",
            b.bound.step_record_sha256
        )));
    }
    Ok(sha256)
}

/// A file bound only by the caller's pin (`reality`'s `--parameters-file` and `--parameters-sha256`): the pin is 64
/// hexadecimal digits, else [`INPUT`]; the bytes have it, else [`DIGEST_MISMATCH`]. Returns the sha256. Such a file
/// is stated in a verdict with [`PARAMETERS_BOUND_BY`].
///
/// # Errors
///
/// [`INPUT`], [`DIGEST_MISMATCH`].
pub fn pinned_bytes(what: &str, bytes: &[u8], pin: &str) -> Result<String, ResultRefusal> {
    if !hex64(pin) {
        return Err(refusal(INPUT, format!("the pin {pin:?} of {what} is not a sha256 (64 lower-case hexadecimal digits)")));
    }
    let sha256 = sha256_hex(bytes);
    if sha256 != pin {
        return Err(refusal(DIGEST_MISMATCH, format!("{what}'s bytes have sha256 {sha256}; it is pinned by {pin}")));
    }
    Ok(sha256)
}

/// The port model `port_model` at loop order `order`, as the step that wrote the store built it
/// ([`crate::classes::step_model`], no margin), admitted only when the library's reader of the run's model file
/// ([`crate::forest_keys::class_records::ClassRecordSource::new`], the reader through which the step bound its records
/// to that file) accepts the file for it: the index-model block present, a flavour group exactly when the multiplicity
/// is symbolic and then with that one dimension symbol, the native group factor, the couplings, and FeynKit's loader.
/// A built-in is never taken by its name alone.
///
/// LIMIT (every verdict prints [`MODEL_BINDING_LIMIT`]):
/// - this does not show the model file BYTE-EQUAL to a file written from the built-in (the run's model file is
///   written from a store, not from the specification alone), and no specification is loaded from the file itself:
///   identity is not shown;
/// - the reader's acceptance checks the file's reverse-map rows: `ClassRecordSource::new` builds
///   `ForestCouplings::from_model_json`, which runs `reverse_map::check_rows` with the record's built-in (the checks of
///   the file alone and of that port) before it maps any row, and refuses on any finding (`ReverseMapRow`). The port is
///   the built-in the step record names, so a row is checked against that port, not against a model loaded from the
///   file (the bullet above);
/// - NO verdict bound by this route is an acceptance row for a target-3 step;
/// - EXPIRY: this route ends when the admission record exists (one record bound to the model file's sha256, identity
///   shown by regeneration, `cmp` 0); it has to exist before any target-3 step. From then on this function takes a
///   built-in ONLY through an admission record, and the structural acceptance below stops being a binding.
///
/// # Errors
///
/// [`MODEL_UNBOUND`].
pub fn bind_model(port_model: &str, order: u32, model_text: &str) -> Result<crate::spec::Model, ResultRefusal> {
    let (model, _) = crate::classes::step_model(port_model, order, None)
        .map_err(|e| refusal(MODEL_UNBOUND, format!("the step record's port model {port_model:?}: {e}")))?;
    crate::forest_keys::class_records::ClassRecordSource::new(&model, model_text).map_err(|e| {
        refusal(MODEL_UNBOUND, format!("the run's model file is not read as the port model {port_model:?} at order {order}: {e}"))
    })?;
    Ok(model)
}

/// Writes the result file of an order step: reads the step record, the store, the model file and the producer's
/// sums, refuses by name (module documentation; the checks in that order), and returns the file's bytes: the
/// canonical JSON ([`crate::index_model::canonical_json_bytes`]) of the document, then one newline. The same
/// inputs and the same writer commit give the same bytes.
///
/// # Errors
///
/// A [`ResultRefusal`] named by one of the constants of this module.
pub fn write_result(inp: &ResultInputs<'_>) -> Result<Vec<u8>, ResultRefusal> {
    write_result_by(inp, crate::build_identity::build_commit())
}

/// Step 4 of [`write_result`]: the copies inside the step record agree, else [`RECORD_COPIES_DISAGREE`]. ONE
/// function, called by [`write_result`] and by [`bind_tool`], on the fields [`record_fields`] read.
fn record_copies(rec: &RecordFields<'_>, record: &Value) -> Result<(), ResultRefusal> {
    let l = rec.order;
    if rec.binding_pin != rec.records_binding_pin {
        return Err(refusal(RECORD_COPIES_DISAGREE, format!(
            "inputs.binding.pin {} is not provenance.records_binding_pin {}", rec.binding_pin, rec.records_binding_pin
        )));
    }
    let names: Vec<&str> = rec.bases.keys().map(String::as_str).collect();
    if names != BASES_KEYS {
        return Err(refusal(RECORD_COPIES_DISAGREE, format!("inputs.bases has the keys {names:?}, not {BASES_KEYS:?}")));
    }
    if rec.bases != rec.header_bases {
        return Err(refusal(RECORD_COPIES_DISAGREE, format!(
            "inputs.bases {:?} is not header.bases_sha256 {:?}", rec.bases, rec.header_bases
        )));
    }
    for (at, copy) in [("header.binding.pin", &rec.header_binding_pin), ("header.binding.sha256", &rec.header_binding_sha256)] {
        if let Some(c) = copy
            && *c != rec.binding_pin
        {
            return Err(refusal(RECORD_COPIES_DISAGREE, format!("inputs.binding.pin {} is not {at} {c}", rec.binding_pin)));
        }
    }
    if let Some(c) = &rec.header_plan_sha256
        && *c != rec.plan_sha256
    {
        return Err(refusal(RECORD_COPIES_DISAGREE, format!("inputs.plan.sha256 {} is not header.plan_sha256 {c}", rec.plan_sha256)));
    }
    // At order 1 no lower store; at order 2 or more every copy of its sha256 agrees
    if l < 2 && rec.inputs_lower_stated {
        return Err(refusal(RECORD_COPIES_DISAGREE, format!(
            "the record is of order {l} and states a lower store (inputs.lower_store {})", record["inputs"]["lower_store"]
        )));
    }
    if let Some(lower) = &rec.lower_store {
        for (at, copy) in [
            ("header.lower_store_sha256", &rec.header_lower_store),
            ("lower_store.sha256", &rec.ledger_lower_store),
            ("lower_store.provenance.lower_store_sha256", &rec.ledger_lower_provenance),
        ] {
            if let Some(c) = copy
                && c != lower
            {
                return Err(refusal(RECORD_COPIES_DISAGREE, format!("inputs.lower_store.sha256 {lower} is not {at} {c}")));
            }
        }
    }
    if rec.model_sha256 != rec.model_file_sha256 {
        return Err(refusal(RECORD_COPIES_DISAGREE, format!(
            "inputs.model.sha256 {} is not header.model_file_sha256 {}", rec.model_sha256, rec.model_file_sha256
        )));
    }
    Ok(())
}

/// [`write_result`] for a writer whose build states `writer_commit` (the test seam of [`WRITER_UNIDENTIFIED`]).
pub(crate) fn write_result_by(inp: &ResultInputs<'_>, writer_commit: &str) -> Result<Vec<u8>, ResultRefusal> {
    // 0. the writer's own identity: the file's sha256 is per writer commit
    if !crate::build_identity::is_full_commit(writer_commit) {
        return Err(refusal(WRITER_UNIDENTIFIED, format!(
            "the writer's build states {writer_commit:?}, not a full commit ({} at build time)",
            crate::build_identity::BUILD_ID_VARIABLE
        )));
    }
    // Input: every field read before any check
    let record: Value = json_strict::parse_bytes(inp.step_record)
        .map_err(|e| refusal(INPUT, format!("the step record is not JSON: {e}")))?;
    let store_doc: Value =
        json_strict::parse_bytes(inp.store).map_err(|e| refusal(INPUT, format!("the store is not JSON: {e}")))?;
    for (what, d) in [("the step record's pin", inp.step_record_sha256), ("the producer binary's sha256", inp.producer_binary_sha256)] {
        if !hex64(d) {
            return Err(refusal(INPUT, format!("{what} {d:?} is not a sha256 (64 lower-case hexadecimal digits)")));
        }
    }
    let sums = std::str::from_utf8(inp.producer_sums)
        .map_err(|e| refusal(INPUT, format!("the producer's SHA256SUMS is not UTF-8: {e}")))?;
    let rec = record_fields(&record)?;
    let (l, t) = (rec.order, rec.target);
    let header = &store_doc["header"];
    let model_name = header["model"]
        .as_str()
        .ok_or_else(|| refusal(INPUT, "the store's header declares no model"))?;
    let store_target = order_at(&header["target"], "the store's header target")?;
    // 1. to 3.: the record against its pin, the project's ledger, the store, the model file, the target and the model
    // name against the record: THE binding of a step record ([`bind_step`]); its fit_verification arm is replaced by
    // the stricter check 6 (decided page)
    let Bound { step_record_sha256: step_sha256, store_sha256, model_file_sha256: model_sha256 } = bind_step(&StepBinding {
        step_record: inp.step_record,
        step_record_sha256: inp.step_record_sha256,
        record: &record,
        record_target: t,
        record_store_sha256: &rec.store_sha256,
        record_model_sha256: &rec.model_sha256,
        record_port_model: rec.port_model,
        store: inp.store,
        store_target,
        store_model: model_name,
        model_file: inp.model_file,
    })?;
    // 4. the copies inside the record: ONE function, shared with the tools' binding ([`bind_tool`])
    record_copies(&rec, &record)?;
    // 5. the producer binary, bound by its sums
    let dir = inp.producer_sums_dir;
    if !(dir.len() >= 7 && dir.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))) {
        return Err(refusal(PRODUCER_UNBOUND, format!("the sums' directory {dir:?} is not a short commit (7 or more lower-case hexadecimal digits)")));
    }
    if !crate::build_identity::is_full_commit(rec.build_commit) || !rec.build_commit.starts_with(dir) {
        return Err(refusal(PRODUCER_UNBOUND, format!(
            "the record's header.build_commit {:?} is not a full commit starting with the sums' directory {dir:?}", rec.build_commit
        )));
    }
    // The binary is the one the record's tool names
    let tool_binary = rec.tool.split_whitespace().next().unwrap_or_default();
    if inp.producer_binary_name != tool_binary {
        return Err(refusal(PRODUCER_UNBOUND, format!(
            "the producer binary's file name {:?} is not the first word {tool_binary:?} of the record's header.tool {:?}",
            inp.producer_binary_name, rec.tool
        )));
    }
    let listed = sums_listing(sums, inp.producer_binary_name);
    if listed != [inp.producer_binary_sha256] {
        return Err(refusal(PRODUCER_UNBOUND, format!(
            "the producer's SHA256SUMS lists {:?} under {:?}, not exactly the binary's sha256 {}",
            listed, inp.producer_binary_name, inp.producer_binary_sha256
        )));
    }
    let sums_sha256 = sha256_hex(inp.producer_sums);
    // 6. the fits
    let fits = fit_verification(&record, rec.build_commit)?;
    // 7. the scheme, 8. and 9. the agreed entries and keys, by name, before any value is read
    let (scheme, stamp) = scheme_of(&store_doc, &record)?;
    let agreed = agreed_entries(l, t, scheme)?;
    let entries = store_doc["entries"]
        .as_array()
        .ok_or_else(|| refusal(INPUT, "the store has no list of entries"))?;
    // the stored strings of the agreed entries, by key
    let mut stored: BTreeMap<String, BTreeMap<LaurentKey, String>> = BTreeMap::new();
    for e in entries {
        let name = e["name"].as_str().ok_or_else(|| refusal(INPUT, format!("a store entry without a name: {}", e["name"])))?;
        let lo = order_at(&e["loop_order"], &format!("the loop order of entry {name:?}"))?;
        if let Some(n) = crate::order_loop::order_of_entry(name)
            && n != lo
        {
            return Err(refusal(ENTRY_ORDER_DISAGREES, format!("entry {name:?} is of order {n} by its name and states loop order {lo}")));
        }
        let Some((_, keys)) = agreed.iter().find(|(n, _)| n == name) else {
            if lo >= l {
                return Err(refusal(OUTSIDE_AGREED_LIST, format!(
                    "entry {name:?} of loop order {lo} is not agreed for order {l}, target {t}, method {}", scheme.as_str()
                )));
            }
            continue;
        };
        if lo != l {
            return Err(refusal(OUTSIDE_AGREED_LIST, format!("the agreed entry {name:?} has loop order {lo}, not {l}")));
        }
        let laurent = e["laurent"]
            .as_object()
            .ok_or_else(|| refusal(INPUT, format!("entry {name:?} has no laurent map")))?;
        let mut by_key = BTreeMap::new();
        for (k, v) in laurent {
            let key = parse_key(k).map_err(|x| refusal(INPUT, format!("entry {name:?}: {x}")))?;
            if !keys.contains(&key) {
                return Err(refusal(OUTSIDE_AGREED_LIST, format!(
                    "entry {name:?} holds key ({}, {}), outside its agreed keys {keys:?}", key.0, key.1
                )));
            }
            let text = v.as_str().ok_or_else(|| refusal(INPUT, format!("entry {name:?} key {k:?}: the slot is not a string: {v}")))?;
            if by_key.insert(key, text.to_owned()).is_some() {
                return Err(refusal(INPUT, format!("entry {name:?} holds the key ({}, {}) twice", key.0, key.1)));
            }
        }
        if stored.insert(name.to_owned(), by_key).is_some() {
            return Err(refusal(INPUT, format!("the store holds the entry {name:?} twice")));
        }
    }
    if let Some((missing, _)) = agreed.iter().find(|(n, _)| !stored.contains_key(n)) {
        return Err(refusal(AGREED_ENTRY_MISSING, format!(
            "the agreed entry {missing:?} (order {l}, target {t}, method {}) is not in the store", scheme.as_str()
        )));
    }
    for (name, keys) in &agreed {
        if let Some(key) = keys.iter().find(|k| !stored[name].contains_key(k)) {
            return Err(refusal(AGREED_KEY_MISSING, format!(
                "the agreed entry {name:?} holds no slot at the agreed key ({}, {}) (a zero is never decided by absence)", key.0, key.1
            )));
        }
    }
    // 10. the store read with the library's reader on the record's port model (the store header's model, by check
    // 4) at order l, admitted by [`bind_model`] on the run's model file (its ModelUnbound passes through):
    // is_zero() splits slot / zero slot
    let model_text = std::str::from_utf8(inp.model_file)
        .map_err(|e| refusal(MODEL_UNBOUND, format!("the run's model file is not UTF-8, so the reader cannot read it: {e}")))?;
    let model = bind_model(rec.port_model, l, model_text)?;
    let store = OrderStore::from_value(&model, &store_doc).map_err(|e| refusal(INPUT, format!("the store: {e}")))?;
    let (mut slots, mut zero_slots) = (Vec::new(), Vec::new());
    for (name, keys) in &agreed {
        let entry = store
            .entry(name)
            .ok_or_else(|| refusal(INPUT, format!("the library's reader holds no entry {name:?} that the store's bytes hold")))?;
        for key in keys {
            let f = entry.laurent.get(key).ok_or_else(|| {
                refusal(INPUT, format!("the library's reader holds no slot ({}, {}) of {name:?} that the store's bytes hold", key.0, key.1))
            })?;
            if f.is_zero() {
                zero_slots.push(json!({"entry": name, "key": [key.0, key.1]}));
            } else {
                let text = &stored[name][key];
                slots.push(json!({"entry": name, "key": [key.0, key.1], "sha256": sha256_hex(text.as_bytes())}));
            }
        }
    }
    // the identity: typed fields, none folded into another
    let identity = json!({
        "order": l, "target": t, "scheme": scheme.as_str(), "scheme_stamp": stamp,
        "model": {"name": model_name, "file_sha256": model_sha256},
        "x_l": {
            "sha256": rec.binding_pin,
            "binding_kind": rec.binding_kind,
            "plan_sha256": rec.plan_sha256,
            "bases_sha256": rec.bases,
            "component_model_sha256": rec.component_model,
            "lower_store_sha256": rec.lower_store,
        },
        "store_sha256": store_sha256,
        "step_record_sha256": step_sha256,
        "producer": {
            "tool": rec.tool,
            "build_commit": rec.build_commit,
            "sums_sha256": sums_sha256,
        },
        "fit_verification": fits,
    });
    let doc = json!({
        "format": FORMAT,
        "limit": LIMIT,
        "identity": identity,
        "entries": agreed.iter().map(|(n, _)| n.clone()).collect::<Vec<_>>(),
        "slots": slots,
        "zero_slots": zero_slots,
        "writer": {"tool": "feynkit_renorm::ng_result::write_result", "build_commit": writer_commit},
    });
    let mut bytes = crate::index_model::canonical_json_bytes(&doc);
    bytes.push(b'\n');
    Ok(bytes)
}

/// Writes `bytes` to `out` atomically: `<out>.tmp` created new, written and synced, then hard-linked to `out` (which
/// fails if `out` exists), then the tmp removed. A failure leaves no `out` and no tmp of this call (a tmp that existed
/// before is left as it was, and refused).
///
/// # Errors
///
/// The step that failed, with its path.
pub fn write_atomically(out: &std::path::Path, bytes: &[u8]) -> Result<(), String> {
    use std::io::Write;
    let mut tmp = out.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = std::path::PathBuf::from(tmp);
    let mut f = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&tmp)
        .map_err(|e| format!("{}: {e} (the temporary file is created new)", tmp.display()))?;
    let written = f.write_all(bytes).and_then(|()| f.sync_all());
    drop(f);
    let linked = written
        .map_err(|e| format!("{}: {e}", tmp.display()))
        .and_then(|()| std::fs::hard_link(&tmp, out).map_err(|e| format!("{}: {e} (a result file is never overwritten)", out.display())));
    std::fs::remove_file(&tmp).map_err(|e| format!("{}: {e}", tmp.display()))?;
    linked
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An unidentified writer is refused by name, before any input is read; a full commit passes the same
    /// inputs on to the next check. The seam is crate-private (no CLI flag).
    #[test]
    fn writer_unidentified_refused_before_any_input() {
        let inp = ResultInputs {
            step_record: b"not JSON",
            step_record_sha256: "0",
            store: b"",
            model_file: b"",
            producer_binary_sha256: "0",
            producer_binary_name: "",
            producer_sums: b"",
            producer_sums_dir: "",
        };
        for w in [crate::build_identity::UNIDENTIFIED, "0123456789", "0123456789ABCDEF0123456789ABCDEF01234567", ""] {
            assert_eq!(write_result_by(&inp, w).unwrap_err().name, WRITER_UNIDENTIFIED, "{w:?}");
        }
        assert_eq!(write_result_by(&inp, "0123456789abcdef0123456789abcdef01234567").unwrap_err().name, INPUT);
    }

    /// Within an entry the agreed keys are sorted ascending by (r, e), as `store_shape`; `order_entries` gives
    /// `deltaS2`'s keys as (0, -1), (0, -2).
    #[test]
    fn agreed_keys_sorted_by_r_then_e() {
        for scheme in [Scheme::Tagged, Scheme::Direct] {
            let agreed = agreed_entries(2, 3, scheme).unwrap();
            assert_eq!(agreed[0], ("deltaS2".to_owned(), vec![(0, -2), (0, -1)]), "{scheme:?}");
            for (name, keys) in &agreed {
                assert!(keys.windows(2).all(|w| w[0] < w[1]), "{name}: {keys:?}");
            }
        }
        let tagged = agreed_entries(2, 3, Scheme::Tagged).unwrap();
        let eta = &tagged.iter().find(|(n, _)| n == "deltaS2_eta").unwrap().1;
        assert_eq!(eta, &[(0, -2), (0, -1), (1, -2), (1, -1), (2, -2), (2, -1), (3, -2)]);
    }

    /// The two texts every verdict states, exactly (the tools' tests assert the printed verdicts against
    /// the same literals).
    #[test]
    fn the_record_admission_and_parameters_texts_are_the_ordered_ones() {
        assert_eq!(
            RECORD_ADMISSION_LIMIT,
            "record: admitted by its own fields under the caller's pin; acceptance is shown only by an accepted row naming binding.step_record.sha256"
        );
        assert_eq!(PARAMETERS_BOUND_BY, "the caller's pin (--parameters-sha256); no step record names this file");
    }
}
