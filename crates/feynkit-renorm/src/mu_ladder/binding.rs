//! The binding of a run's class records to an ACCEPTED PIN (the hash-chain rule).
//!
//! **The stated limit.** The pin is the acceptance. This entry does not establish that the run finished, that the
//! verdict is the run's latest, or that the run's working files agree with each other; that is established when the pin
//! is written. Every report of the entry carries this sentence ([`STATED_LIMIT`]).
//!
//! # The chain: the only bytes of a run the entry reads
//!
//! A file is read only if its sha256 is a PIN (given by the caller) or is STATED in bytes already verified, and it is
//! used only after that digest is verified. The entry is given files and pins, never a run directory: no directory of a
//! run is listed.
//!
//! | step | the bytes | verified against |
//! |---|---|---|
//! | 1 | the gate verdict (`--verdict`) | its pin (`--verdict-sha256`); it must say `pass`, `refusals_total` 0, no refusal listed, `refusals_by_name` an empty object; each of its rows once |
//! | 2 | the plan (`--plan`) | the verdict's `plan_sha256` ([`VerifiedBinding::check_plan`]); then the verdict's rows one to one with the plan's, each status the plan's ([`VerifiedBinding::check_plan_rows`]) |
//! | 3 | the record of each `generated` row, at `<--classes>/<id>/class_record.json` (the row names the file; nothing is listed) | that row's `class_record_sha256` ([`VerifiedBinding::read_records`]). THE CHAIN IS ABOUT CONTENT: a link at that path whose target has the stated digest is admitted; the digest is the contract |
//! | 4 | the model file (`--model`) | the digest the verified plan states (`model_sha256`) and every verified record's `model_file_sha256` |
//!
//! At ORDER 1, the rehearsal: the run's merged outputs index (`--verdict`) against its pin; the record of each
//! `done` row against the row's `sha256`; the model file against every record's `model_file_sha256`. The kind is
//! REHEARSAL and every output says NOT FINAL. The index states no plan digest: the order-1 plan is NOT reached by the
//! chain.
//!
//! The verdict's `frozen_sha256` names the run's frozen identifiers; that file is not read (the model's digest, the
//! only identifier the entry uses, is stated by the plan and by every record). Nothing else of a run is read: no
//! status, receipt, terminal or launch record, package digest, barrier, outputs index (at order 2), attempts listing,
//! or listing of the records' directory.
//!
//! Class records become fit data ONLY as [`BoundRecords`], which only [`VerifiedBinding::bind_records`] makes, from the
//! bytes [`VerifiedBinding::read_records`] verified, read into a reader the wrapper owns. A [`VerifiedBinding`] has
//! private fields and one constructor, [`VerifiedBinding::admit`], and carries its KIND and its ORDER.
//!
//! ```
//! // the admitted path (types only): the fit data of a run's records come from the binding
//! use feynkit_renorm::mu_ladder::binding::{BindingInput, BoundRecords, VerifiedBinding};
//! fn fit_data<'m>(
//!     input: &BindingInput<'_>,
//!     model: &'m feynkit_renorm::spec::Model,
//!     model_text: &str,
//!     dir: &std::path::Path,
//! ) -> Result<BoundRecords<'m>, String> {
//!     let b = VerifiedBinding::admit(input, 2)?;
//!     let records = b.read_records(dir, None)?;
//!     b.bind_records(model, model_text, &records)
//! }
//! ```
//!
//! The external caller does not compile: the reader exports no fit values,
//! ```compile_fail,E0599
//! use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
//! fn values(
//!     src: &ClassRecordSource<'_>,
//!     class: &[String],
//!     fp: &feynkit_renorm::fingerprint::Fingerprinter,
//!     names: &[String],
//!     samples: &feynkit_renorm::fingerprint::Samples,
//! ) {
//!     let _ = src.compare_values(class, fp, names, samples);
//! }
//! ```
//! the reader is no fit data,
//! ```compile_fail,E0277
//! use feynkit_renorm::{forest_keys::class_records::ClassRecordSource, laurent_data::LaurentSource};
//! fn as_data<'a>(src: &'a ClassRecordSource<'_>) -> &'a dyn LaurentSource {
//!     src
//! }
//! ```
//! the bound wrapper has no public constructor (no reader of the caller's can be wrapped),
//! ```compile_fail,E0599
//! use feynkit_renorm::{forest_keys::class_records::ClassRecordSource, mu_ladder::binding::{BoundRecords, VerifiedBinding}};
//! fn wrap<'s, 'm>(src: &'s ClassRecordSource<'m>, b: &VerifiedBinding) {
//!     let _ = BoundRecords::new(src, b);
//! }
//! ```
//! nor can one be written field by field,
//! ```compile_fail,E0451
//! use feynkit_renorm::mu_ladder::binding::BoundRecords;
//! fn made<'m>(src: feynkit_renorm::forest_keys::class_records::ClassRecordSource<'m>) -> BoundRecords<'m> {
//!     BoundRecords { src, order: 2, kind: feynkit_renorm::mu_ladder::binding::BindingKind::GateVerdict, classes: Vec::new() }
//! }
//! ```
//! and the public generic solve does not take data of an arbitrary source (only `KeyData`).
//! ```compile_fail,E0308
//! use feynkit_renorm::{laurent_data::LaurentData, matching::OrderContext, orders::ClassSelection, store::OrderStore};
//! fn solve(ctx: &OrderContext<'_>, data: &LaurentData<'_>, all: &ClassSelection, lower: &OrderStore) {
//!     let _ = feynkit_renorm::mu_ladder::order_l::solve_order(ctx, data, [all, all], lower, 2);
//! }
//! ```
//! No public function closes an order on fit maps without the same-call model admission (made exact): the loop's
//! closers are crate-private,
//! ```compile_fail,E0603
//! let _ = feynkit_renorm::order_loop::loop_order_step_solving;
//! ```
//! ```compile_fail,E0603
//! let _ = feynkit_renorm::order_loop::loop_order_step;
//! ```

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use serde_json::{Value, json};

use crate::class_verdict::{CLASS_VERDICT_SCHEMAS, ClassVerdict};
use crate::fingerprint::{Fingerprinter, Samples};
use crate::forest_keys::class_records::ClassRecordSource;
use crate::group_plan::plan3::{ClassStatus, Plan3};
use crate::group_plan::vertex_cut::{VertexCut, WRONG_CAMPAIGN};
use crate::laurent_data::{LaurentSource, ParametricLaurent};
use crate::matching::MatchingError;
use crate::spec::Model;

/// The result type of the module (refusals by name in the text).
pub type Res<T> = Result<T, String>;

/// A refusal of the binding's admission ([`VerifiedBinding::admit_typed`]), TYPED: `name` is the refusal's name (the
/// first named condition that refused, set where it is detected, never read back from the text); `text` is exactly
/// what [`VerifiedBinding::admit`] returns; [`BindingRefusal::detail`] is what happened, without the name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BindingRefusal {
    /// The refusal's name.
    pub name: &'static str,
    /// The refusal's text (as [`VerifiedBinding::admit`] returns it).
    pub text: String,
    /// The text without the refusal's name (built where the text is built).
    detail: String,
}

/// `text` without its leading `"{name}: "` (as every named text of this module starts).
fn without_name<'t>(name: &str, text: &'t str) -> &'t str {
    text.strip_prefix(name).and_then(|r| r.strip_prefix(": ")).unwrap_or(text)
}

impl BindingRefusal {
    fn new(name: &'static str, text: String) -> Self {
        let detail = without_name(name, &text).to_owned();
        Self { name, text, detail }
    }

    /// The refusal quoted by the binding (`"{head}: {its text}"`): its name; the detail quotes its detail.
    fn quoting(head: &str, inner: &BindingRefusal) -> Self {
        Self { name: inner.name, text: format!("{head}: {}", inner.text), detail: format!("{head}: {}", inner.detail) }
    }

    /// The refusal's detail: what happened, WITHOUT the refusal's name (the carrier prints its name once). The text is
    /// unchanged.
    #[must_use]
    pub fn detail(&self) -> &str {
        &self.detail
    }
}

impl std::fmt::Display for BindingRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.text)
    }
}

impl std::error::Error for BindingRefusal {}

/// Why a verified read ([`read_verified_typed`]) refused, TYPED; `detail` is the text after the refusal's name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ReadRefusal {
    /// The file cannot be read (`Verified::missing`).
    Missing {
        /// What happened (without the name).
        detail: String,
    },
    /// Its sha256 is not the stated one (`Verified::mismatch`).
    Mismatch {
        /// What happened (without the name).
        detail: String,
    },
}

impl ReadRefusal {
    /// The refusal's detail, without its name.
    #[must_use]
    pub fn detail(&self) -> &str {
        match self {
            Self::Missing { detail } | Self::Mismatch { detail } => detail,
        }
    }

    /// The text of [`read_verified`]: the name `names` gives the variant, then the detail.
    #[must_use]
    pub fn text(&self, names: &Verified<'_>) -> String {
        match self {
            Self::Missing { detail } => format!("{}: {detail}", names.missing),
            Self::Mismatch { detail } => format!("{}: {detail}", names.mismatch),
        }
    }
}

/// The format of the end gate's verdict.
pub const VERDICT_FORMAT: &str = "gamma5-groups-gate-verdict/2";

/// The limit of what the entry establishes, printed in every report the entry writes.
pub const STATED_LIMIT: &str = "The pin is the acceptance. This entry does not establish that the run finished, that the verdict is the run's latest, or that the run's working files agree with each other; that is established when the pin is written.";

/// The binding as the caller read it: the bytes and their pin, both REQUIRED.
#[derive(Clone, Copy, Debug)]
pub struct BindingInput<'a> {
    /// The binding file's bytes as read (the gate verdict; at order 1 the rehearsal index).
    pub bytes: &'a [u8],
    /// Its pin: the sha256 given for it by the caller.
    pub pin: &'a str,
}

/// The field that marked a planted copy of a gate verdict (the deleted `plant-direct-run`): a binding carrying it, with
/// any value, is refused at admission.
pub const RETIRED_SYNTHETIC_FIELD: &str = "synthetic_fixture";

/// What kind of binding was admitted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BindingKind {
    /// A run's gate verdict, accepted by its pin.
    GateVerdict,
    /// A run's DIRECT gate verdict (`gamma5-groups-gate-verdict/3`), accepted by its pin and by the
    /// `DirectVerdict::admit` with outcome PASS.
    GateVerdictDirect,
    /// The class verdict of a campaign of packs ([`crate::class_verdict`]), accepted by its pin: campaign A of a joined
    /// order, never an order alone.
    ClassVerdict,
    /// An order-1 run's merged outputs index (a rehearsal binding of order-1 data, no end gate).
    RehearsalIndex,
}

impl BindingKind {
    /// Whether records bound by this kind can carry a FINAL result (only a run's gate verdict; the one place of that
    /// rule for the records of an order step). Of a joined order this is asked of the other campaign's verdict: a class
    /// verdict binds a part of an order.
    #[must_use]
    pub fn allows_final(self) -> bool {
        matches!(self, BindingKind::GateVerdict | BindingKind::GateVerdictDirect)
    }

    /// The kind's name in reports.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            BindingKind::GateVerdict => "gate verdict",
            BindingKind::GateVerdictDirect => "direct gate verdict (gamma5-groups-gate-verdict/3)",
            BindingKind::ClassVerdict => "class verdict (gamma5.class-verdict/1 or /2)",
            BindingKind::RehearsalIndex => "rehearsal index (order 1)",
        }
    }

    /// The kind as every report writes it under `binding.kind` (the one text per kind a later step reads back,
    /// so another text needs a new format).
    #[must_use]
    pub fn report_kind(self) -> &'static str {
        match self {
            BindingKind::GateVerdict => "gate verdict",
            BindingKind::GateVerdictDirect => "direct gate verdict",
            BindingKind::ClassVerdict => "class verdict",
            BindingKind::RehearsalIndex => {
                "the run's merged outputs index (order 1; solve2 D-0b: a REHEARSAL binding, the run has no end gate)"
            }
        }
    }

    /// The kind of a report's `binding.kind` text: exactly one of the [`BindingKind::report_kind`] texts, but never the
    /// class verdict: a step's own binding is another one.
    #[must_use]
    pub fn from_report_kind(text: &str) -> Option<Self> {
        [BindingKind::GateVerdict, BindingKind::GateVerdictDirect, BindingKind::RehearsalIndex]
            .into_iter()
            .find(|k| k.report_kind() == text)
    }
}

/// A binding admitted by [`VerifiedBinding::admit`]: private fields, no other constructor.
#[derive(Debug)]
pub struct VerifiedBinding {
    kind: BindingKind,
    /// The order of the records it binds.
    order: u32,
    /// The pin the bytes were verified against.
    pin: String,
    /// Class id -> the sha256 of its record (the verdict's `generated` rows; the index's `done` rows).
    digests: BTreeMap<String, String>,
    /// Class id -> its status as the binding states it (every row, each once).
    rows: BTreeMap<String, String>,
    /// The plan digest the verdict states (`None` for the index: it states none).
    plan_sha256: Option<String>,
    report: Value,
    /// A DIRECT verdict ([`DIRECT_VERDICT_FORMAT`]): its run evidence and the attestation as it states them.
    direct: Option<DirectKeys>,
    /// The stage scope the verdict states (absent: `full`; the index: `full`).
    stage_scope: crate::group_plan::StageScope,
    /// The vertex cut the verdict states (absent: none; the index: none).
    vertex_cut: VertexCut,
    /// The class verdict, for its kind.
    class_verdict: Option<ClassVerdict>,
}

/// The direct keys of a [`DIRECT_VERDICT_FORMAT`] verdict, as stated (read by [`VerifiedBinding::run_evidence`]), and
/// its option as the admission returns it, typed.
#[derive(Clone, Debug)]
struct DirectKeys {
    option: crate::direct::DirectOptionLabel,
    evidence: Option<Value>,
    records: Option<Value>,
}

fn sha256(bytes: &[u8]) -> String {
    crate::group_graphs::sha256_hex(bytes)
}

/// The names and words of one verified read ([`read_verified`]).
pub struct Verified<'a> {
    /// The refusal's name when the file cannot be read.
    pub missing: &'a str,
    /// The refusal's name when its digest is not the stated one.
    pub mismatch: &'a str,
    /// The file, in words (`the plan`, `the record`, ...).
    pub what: &'a str,
    /// What states its digest (`the gate verdict (pin ...)`, `its producer report`, ...).
    pub stated_by: &'a str,
}

/// THE ONE RULE OF READING, in one place: a file of the chain is read into a buffer, the buffer is hashed and
/// compared with the digest `stated` that verified bytes (or a pin) state for it, and only then is it returned to be
/// decoded (UTF-8, JSON, the native store). Nothing of the file is decoded before; a child is opened only after its
/// parent passed this. Returns the buffer.
///
/// # Errors
///
/// `names.missing` (the file cannot be read), `names.mismatch` (its sha256 is not `stated`), each naming the file and
/// what states the digest.
pub fn read_verified(path: &Path, stated: &str, names: &Verified<'_>) -> Res<Vec<u8>> {
    read_verified_typed(path, stated, names).map_err(|r| r.text(names))
}

/// [`read_verified`] with its refusal TYPED ([`ReadRefusal`]): the same read, the same texts.
///
/// # Errors
///
/// [`ReadRefusal::Missing`], [`ReadRefusal::Mismatch`].
pub fn read_verified_typed(path: &Path, stated: &str, names: &Verified<'_>) -> Result<Vec<u8>, ReadRefusal> {
    let shown = path.display();
    let bytes = std::fs::read(path).map_err(|e| ReadRefusal::Missing {
        detail: format!(
            "{} {shown}, stated as sha256 {stated} by {}, cannot be read: {e} (refused)",
            names.what, names.stated_by
        ),
    })?;
    let got = sha256(&bytes);
    if got != stated {
        return Err(ReadRefusal::Mismatch {
            detail: format!("{} {shown} has sha256 {got}; {} states {stated} (refused)", names.what, names.stated_by),
        });
    }
    Ok(bytes)
}

/// The run's binding FILE read for a step (the CLI's `--verdict`), refused BY NAME when it cannot be read:
/// `BindingUnreadable` (the bytes are admitted, with their pin, by [`VerifiedBinding::admit_typed`]).
///
/// # Errors
///
/// `BindingUnreadable`.
pub fn read_binding_file(path: &Path) -> Result<Vec<u8>, BindingRefusal> {
    std::fs::read(path).map_err(|e| {
        BindingRefusal::new(
            "BindingUnreadable",
            format!("BindingUnreadable: the run's binding {} cannot be read: {e} (refused)", path.display()),
        )
    })
}

/// 64 lower-case hexadecimal digits (a sha256 as the runner writes it).
fn is_hex64(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

impl VerifiedBinding {
    /// The ONE checked constructor (module docs): the bytes against their pin, then a gate verdict (`pass`, no
    /// refusal, each row once) or, at order 1 only, the rehearsal index (each row once); `order` is the order of
    /// the records it is to bind.
    ///
    /// # Errors
    ///
    /// `BindingNotPinned`, `BindingNotThePin`, `BindingFormat`, `VerdictMalformed`, `VerdictNotPassed`,
    /// `VerdictRowTwice`, `OutputsIndexAtOrder`, `IndexMalformed`, `IndexRowTwice`. The index names no scheme; an
    /// admitted index refuses direct records where it meets them, in [`VerifiedBinding::bind_records`]
    /// (`OutputsIndexOnDirectRecords`).
    pub fn admit(input: &BindingInput<'_>, order: u32) -> Res<Self> {
        Self::admit_typed(input, order).map_err(|r| r.text)
    }

    /// [`VerifiedBinding::admit`] with its refusal TYPED ([`BindingRefusal`]: the name of the first condition that
    /// refused, the same text).
    ///
    /// # Errors
    ///
    /// As [`VerifiedBinding::admit`]; on a direct verdict also the admission's names (`DirectVerdictMalformed`,
    /// `DirectOptionMismatch`, `DirectAttestationMissing`) and the direct closing's evidence names.
    pub fn admit_typed(input: &BindingInput<'_>, order: u32) -> Result<Self, BindingRefusal> {
        Self::admit_typed_cut(input, order, VertexCut::Uncut)
    }

    /// [`VerifiedBinding::admit_typed`] for one campaign of a joined order: the verdict must state exactly the vertex
    /// cut `cut`. Without one, a verdict with a cut is refused by its cut's own name, as its class sums are not those
    /// of the order.
    ///
    /// # Errors
    ///
    /// As [`VerifiedBinding::admit_typed`]; `VertexCutAlone`, `ComplementAlone`; `WrongCampaign`; those of
    /// [`ClassVerdict::admit`].
    pub fn admit_typed_cut(input: &BindingInput<'_>, order: u32, cut: VertexCut) -> Result<Self, BindingRefusal> {
        let sha = sha256(input.bytes);
        if input.pin.is_empty() {
            return Err(BindingRefusal::new("BindingNotPinned", format!(
                "BindingNotPinned: the binding read (sha256 {sha}) is taken only with its pin, the sha256 it was accepted with (refused)"
            )));
        }
        if input.pin != sha {
            return Err(BindingRefusal::new("BindingNotThePin", format!(
                "BindingNotThePin: the binding read has sha256 {sha}; its pin is {} (refused)",
                input.pin
            )));
        }
        let doc: Value = serde_json::from_slice(input.bytes).map_err(|e| {
            BindingRefusal::new("BindingFormat", format!("BindingFormat: the pinned binding is not JSON: {e}"))
        })?;
        // the retired marker of a planted copy (the deleted `plant-direct-run`): a binding carrying the field, with
        // ANY value, is refused by name before it is read as any kind
        if doc.get(RETIRED_SYNTHETIC_FIELD).is_some() {
            return Err(BindingRefusal::new("RetiredSyntheticMarker", format!(
                "RetiredSyntheticMarker: the binding (sha256 {sha}) carries the retired field {RETIRED_SYNTHETIC_FIELD} (a planted copy of a gate verdict; no run's engine produced its records; refused)"
            )));
        }
        if doc.get("format").is_some() {
            Self::admit_verdict(&doc, &sha, order, cut)
        } else if doc["schema"].as_str().is_some_and(|s| CLASS_VERDICT_SCHEMAS.contains(&s)) {
            Self::admit_class_verdict(input.bytes, &sha, order, cut)
        } else {
            Self::admit_index(&doc, &sha, order)
        }
    }

    /// The refusal of a list of named conditions: the FIRST one's name, every one's text (`head` then the list).
    fn refused(head: String, bad: Vec<(&'static str, String)>) -> BindingRefusal {
        let name = bad.first().map_or("BindingFormat", |(n, _)| *n);
        let texts: Vec<String> = bad.into_iter().map(|(_, t)| t).collect();
        // the detail: the first condition's text without its name (the refusal's name), every other one as it is
        let details: Vec<&str> =
            texts.iter().enumerate().map(|(k, t)| if k == 0 { without_name(name, t) } else { t.as_str() }).collect();
        BindingRefusal {
            name,
            text: format!("{head}: {}", texts.join("; ")),
            detail: format!("{head}: {}", details.join("; ")),
        }
    }

    fn admit_verdict(doc: &Value, sha: &str, order: u32, cut: VertexCut) -> Result<Self, BindingRefusal> {
        let mut bad: Vec<(&'static str, String)> = Vec::new();
        // a DIRECT verdict is `/3`: the reader branches on the format
        let direct = doc["format"] == DIRECT_VERDICT_FORMAT;
        if doc["format"] != VERDICT_FORMAT && !direct {
            bad.push(("VerdictMalformed", format!("VerdictMalformed: format {} is not {VERDICT_FORMAT}", doc["format"])));
        }
        // a `/3` goes through the ONE typed admission (`DirectVerdict::admit`); only its PASS yields a usable binding
        // (`GateVerdictDirect`); a refused `/3` is refused as a refused `/2` is (VerdictNotPassed below).
        // This reader has no settings and passes no expected option (`None`); the admitted verdict carries
        // its own option, typed, and the CALLER compares it with the run's configured option (the direct step,
        // `DirectBindingOptionMismatch`): `None` is never a skip
        let mut direct_option = None;
        if direct {
            match direct_verdict_admit(doc, None)
                .map_err(|e| BindingRefusal::quoting(&format!("the binding (a direct verdict, pin {sha}) refused"), &e))?
            {
                DirectOutcome::Pass { option } => direct_option = Some(option),
                DirectOutcome::Refused(names) => bad.push(("VerdictNotPassed", format!(
                    "VerdictNotPassed: the admission of the pinned direct verdict says refused ({})",
                    names.join(", ")
                ))),
            }
        }
        if !direct && (doc.get(DIRECT_RUN_EVIDENCE_KEY).is_some() || doc.get(DIRECT_RECORDS_KEY).is_some()) {
            bad.push(("VerdictMalformed", format!(
                "VerdictMalformed: a tagged verdict ({VERDICT_FORMAT}) carries {DIRECT_RUN_EVIDENCE_KEY} or {DIRECT_RECORDS_KEY} (a direct verdict is {DIRECT_VERDICT_FORMAT})"
            )));
        }
        // a pass needs no refusal by ANY count: an empty list, a total of 0 and an EMPTY OBJECT of names; a field
        // absent or mistyped is no pass
        let refusals_empty = doc["refusals"].as_array().is_some_and(Vec::is_empty);
        let names_empty = doc["refusals_by_name"].as_object().is_some_and(serde_json::Map::is_empty);
        if doc["verdict"] != "pass" || doc["refusals_total"] != json!(0) || !refusals_empty || !names_empty {
            bad.push(("VerdictNotPassed", format!(
                "VerdictNotPassed: the pinned verdict says verdict {}, refusals_total {}, refusals {}, refusals_by_name {}",
                doc["verdict"], doc["refusals_total"], doc["refusals"], doc["refusals_by_name"]
            )));
        }
        let plan_sha256 = doc["plan_sha256"].as_str().filter(|h| is_hex64(h)).map(str::to_owned);
        // The verdict's stage scope, through the one filter's reader
        let stage_scope = crate::group_plan::StageScope::read_stamp(doc).unwrap_or_else(|e| {
            bad.push(("VerdictMalformed", format!("VerdictMalformed: {e}")));
            crate::group_plan::StageScope::Full
        });
        // The class sums of a run under a vertex cut lack graphs of the order: refused alone, and taken only as the
        // campaign they are of
        match VertexCut::read_stamp(doc) {
            Err(e) => bad.push(("VerdictMalformed", format!("VerdictMalformed: {e}"))),
            Ok(stated) if stated == cut => {}
            Ok(stated) => bad.push(match stated.require_uncut("the pinned gate verdict") {
                Err(e) if !cut.is_cut() => (stated.alone(), e),
                _ => (WRONG_CAMPAIGN, format!(
                    "{WRONG_CAMPAIGN}: the pinned gate verdict states {}; it is given for the campaign with {}",
                    stated.describe(),
                    cut.describe()
                )),
            }),
        }
        if plan_sha256.is_none() {
            bad.push(("VerdictMalformed", format!("VerdictMalformed: plan_sha256 {} is no sha256", doc["plan_sha256"])));
        }
        let mut digests = BTreeMap::new();
        let mut rows = BTreeMap::new();
        match doc["classes"].as_array() {
            None => bad.push(("VerdictMalformed", "VerdictMalformed: classes is not an array".into())),
            Some(cs) => {
                for (i, c) in cs.iter().enumerate() {
                    let (Some(id), Some(st)) = (c["id"].as_str(), c["status"].as_str()) else {
                        bad.push(("VerdictMalformed", format!("VerdictMalformed: classes[{i}] has no id and status (strings)")));
                        continue;
                    };
                    if rows.insert(id.to_owned(), st.to_owned()).is_some() {
                        bad.push(("VerdictRowTwice", format!("VerdictRowTwice: the class {id} has two rows in the pinned verdict")));
                    }
                    if st == "generated" {
                        match c["class_record_sha256"].as_str().filter(|h| is_hex64(h)) {
                            Some(h) => {
                                digests.insert(id.to_owned(), h.to_owned());
                            }
                            None => bad.push(("VerdictMalformed", format!(
                                "VerdictMalformed: classes[{i}] ({id}, generated) states no class_record_sha256"
                            ))),
                        }
                    }
                }
            }
        }
        if !bad.is_empty() {
            return Err(Self::refused(format!("the binding (a gate verdict, pin {sha}) refused"), bad));
        }
        let kind = if direct { BindingKind::GateVerdictDirect } else { BindingKind::GateVerdict };
        let count = |s: &str| rows.values().filter(|v| *v == s).count();
        let mut report = json!({
            "kind": kind.report_kind(), "order": order, "pin": sha, "sha256": sha,
            "run_id": doc["run_id"], "attempt": doc["attempt"],
            "plan_sha256": plan_sha256, "frozen_sha256 (stated, not read)": doc["frozen_sha256"],
            "rows": rows.len(), "generated": count("generated"), "proved_empty": count("proved empty"),
            "chain": "the pin -> the verdict's bytes (pass, no refusal, each row once) -> plan_sha256 -> the plan -> each generated row's class_record_sha256 -> the record at <classes>/<id>/class_record.json -> the model file's digest stated by the plan and by every record",
            "limit": STATED_LIMIT,
        });
        // a direct verdict's report names its format and its option; a tagged one's is unchanged. A direct verdict is
        // here only on the PASS, which carries its option (a refusal returned above)
        let direct = direct_option.map(|option| {
            report["format"] = json!(DIRECT_VERDICT_FORMAT);
            report["direct_option"] = json!(option.label());
            DirectKeys {
                option,
                evidence: doc.get(DIRECT_RUN_EVIDENCE_KEY).cloned(),
                records: doc.get(DIRECT_RECORDS_KEY).cloned(),
            }
        });
        stage_scope.stamp(&mut report);
        cut.stamp(&mut report);
        Ok(Self { kind, order, pin: sha.to_owned(), digests, rows, plan_sha256, report, direct, stage_scope, vertex_cut: cut, class_verdict: None })
    }

    /// The class verdict of the campaign without counterterm vertices, given for that campaign.
    fn admit_class_verdict(bytes: &[u8], sha: &str, order: u32, cut: VertexCut) -> Result<Self, BindingRefusal> {
        let refused = |name, why: String| BindingRefusal::new(name, format!("{name}: the class verdict (pin {sha}): {why}"));
        let verdict = ClassVerdict::admit(bytes).map_err(|(name, why)| refused(name, why))?;
        let (d, stage_scope) = (verdict.document(), verdict.stage_scope());
        let own = VertexCut::LoopOrderZero;
        if cut != own || d.scope.order != order || Some(d.scope.max_vertex_loop_order) != own.key().map(|(_, n)| n) {
            let name = if cut.is_cut() { WRONG_CAMPAIGN } else { own.alone() };
            return Err(refused(name, format!(
                "it is of order {} and vertices of loop order up to {}; it is given for order {order} with {} (refused)",
                d.scope.order, d.scope.max_vertex_loop_order, cut.describe()
            )));
        }
        let records = d.classes.iter().filter_map(|(id, c)| Some((id.clone(), c.class_record.as_ref()?.sha256.clone())));
        let digests: BTreeMap<String, String> = records.collect();
        let status = |id| if digests.contains_key(id) { ClassStatus::Generated } else { ClassStatus::ProvedEmpty };
        let rows: BTreeMap<String, String> = d.classes.keys().map(|id| (id.clone(), status(id).as_str().to_owned())).collect();
        let kind = BindingKind::ClassVerdict;
        let mut report = json!({
            "kind": kind.report_kind(), "schema": d.schema, "order": order, "pin": sha, "sha256": sha, "plan_sha256": d.scope.plan_sha256,
            "rows": rows.len(), "generated": digests.len(), "proved_empty": rows.len() - digests.len(),
            "chain": "the pin -> the class verdict's bytes (every class passed, no trial) -> plan_sha256 -> the plan -> each class_record's sha256 -> the record at <classes>/<id>/class_record.json -> the model file's digest stated by the plan and by every record; the class verdict -> its list -> the gate's verdict and its table of the graphs with retained groups",
            "limit": STATED_LIMIT, "taken_over": d.taken_over,
        });
        stage_scope.stamp(&mut report);
        cut.stamp(&mut report);
        let plan_sha256 = Some(d.scope.plan_sha256.clone());
        Ok(Self { kind, order, pin: sha.to_owned(), digests, rows, plan_sha256, report, direct: None, stage_scope, vertex_cut: cut, class_verdict: Some(verdict) })
    }

    fn admit_index(doc: &Value, sha: &str, order: u32) -> Result<Self, BindingRefusal> {
        let Some(groups) = doc["groups"].as_array() else {
            return Err(BindingRefusal::new("BindingFormat", "BindingFormat: the pinned binding is neither a gate verdict (gamma5-groups-gate-verdict/2) nor a run's merged outputs index (no groups)".into()));
        };
        if order != 1 {
            return Err(BindingRefusal::new("OutputsIndexAtOrder", format!(
                "OutputsIndexAtOrder: a run's outputs index binds order-1 records only (a rehearsal); order {order} needs the run's gate verdict (refused)"
            )));
        }
        let mut bad: Vec<(&'static str, String)> = Vec::new();
        let mut digests = BTreeMap::new();
        let mut rows = BTreeMap::new();
        for (i, g) in groups.iter().enumerate() {
            let (Some(id), Some(state)) = (g["id"].as_str(), g["state"].as_str()) else {
                bad.push(("IndexMalformed", format!("IndexMalformed: groups[{i}] has no id and state (strings)")));
                continue;
            };
            if rows.insert(id.to_owned(), state.to_owned()).is_some() {
                bad.push(("IndexRowTwice", format!("IndexRowTwice: the class {id} has two rows in the pinned index")));
            }
            if state == "done" {
                match g["sha256"].as_str().filter(|h| is_hex64(h)) {
                    Some(h) => {
                        digests.insert(id.to_owned(), h.to_owned());
                    }
                    None => bad.push(("IndexMalformed", format!("IndexMalformed: groups[{i}] ({id}, done) states no sha256"))),
                }
            }
        }
        if !bad.is_empty() {
            return Err(Self::refused(format!("the binding (the rehearsal index, pin {sha}) refused"), bad));
        }
        let kind = BindingKind::RehearsalIndex;
        let count = |s: &str| rows.values().filter(|v| *v == s).count();
        let report = json!({
            "kind": kind.report_kind(), "order": order, "pin": sha, "sha256": sha,
            "rows": rows.len(), "done": count("done"), "proved_empty": count("proved_empty"), "refused": count("refused"),
            "plan_bound": false,
            "chain": "the pin -> the index's bytes (each row once) -> each done row's sha256 -> the record at <classes>/<id>/class_record.json -> the model file's digest stated by every record; the index states no plan digest: the order-1 plan is read as given (outside the chain)",
            "limit": STATED_LIMIT,
        });
        Ok(Self {
            kind,
            order,
            pin: sha.to_owned(),
            digests,
            rows,
            plan_sha256: None,
            report,
            direct: None,
            stage_scope: crate::group_plan::StageScope::Full,
            vertex_cut: VertexCut::Uncut,
            class_verdict: None,
        })
    }

    /// The kind admitted.
    #[must_use]
    pub fn kind(&self) -> BindingKind {
        self.kind
    }

    /// True for a DIRECT verdict ([`DIRECT_VERDICT_FORMAT`]).
    #[must_use]
    pub fn is_direct_verdict(&self) -> bool {
        self.direct.is_some()
    }

    /// The class verdict of a campaign of packs, for that kind.
    #[must_use]
    pub fn class_verdict(&self) -> Option<&ClassVerdict> {
        self.class_verdict.as_ref()
    }

    /// The run evidence of a direct verdict, typed and strict.
    ///
    /// # Errors
    ///
    /// `RunEvidenceMissing`: not a direct verdict, or a direct verdict without [`DIRECT_RUN_EVIDENCE_KEY`];
    /// `RunEvidenceMalformed`.
    pub fn run_evidence(&self) -> Res<DirectRunEvidence> {
        let Some(d) = &self.direct else {
            return Err(format!(
                "RunEvidenceMissing: the binding (pin {}) is not a direct verdict ({DIRECT_VERDICT_FORMAT}): it carries no {DIRECT_RUN_EVIDENCE_KEY} (refused)",
                self.pin
            ));
        };
        let v = d.evidence.as_ref().ok_or_else(|| {
            format!(
                "RunEvidenceMissing: the direct verdict (pin {}) has no {DIRECT_RUN_EVIDENCE_KEY} (refused)",
                self.pin
            )
        })?;
        DirectRunEvidence::from_json(v)
    }

    /// The option of a direct verdict, typed, as the admission returned it (`None` for a tagged binding). This
    /// reader passes the admission no expected option: the caller compares it with the
    /// run's configured option and refuses a mismatch by name (the direct step: `DirectBindingOptionMismatch`).
    #[must_use]
    pub fn direct_option(&self) -> Option<crate::direct::DirectOptionLabel> {
        self.direct.as_ref().map(|d| d.option)
    }

    /// The attestation of the direct records ([`DIRECT_RECORDS_KEY`]) of a direct verdict, as it
    /// states it.
    #[must_use]
    pub fn direct_records(&self) -> Option<&Value> {
        self.direct.as_ref().and_then(|d| d.records.as_ref())
    }

    /// The order of the records it binds.
    #[must_use]
    pub fn order(&self) -> u32 {
        self.order
    }

    /// The stage scope the binding states: the gate verdict's `stage_scope` (absent: `full`).
    #[must_use]
    pub fn stage_scope(&self) -> crate::group_plan::StageScope {
        self.stage_scope
    }

    /// The vertex cut the binding states: the campaign it was admitted for.
    #[must_use]
    pub fn vertex_cut(&self) -> VertexCut {
        self.vertex_cut
    }

    /// The record of the admission (for the step's report).
    #[must_use]
    pub fn report(&self) -> &Value {
        &self.report
    }

    /// Class id -> the sha256 of the record the binding names.
    #[must_use]
    pub fn digests(&self) -> &BTreeMap<String, String> {
        &self.digests
    }

    fn what(&self) -> String {
        format!("the {} (pin {})", self.kind.as_str(), self.pin)
    }

    /// The binding in words, as a refusal names what states a digest: `the gate verdict (pin ...)`.
    #[must_use]
    pub fn stated_by(&self) -> String {
        self.what()
    }

    /// The plan digest the verdict states (`None` for the rehearsal index: it states none).
    #[must_use]
    pub fn stated_plan(&self) -> Option<&str> {
        self.plan_sha256.as_deref()
    }

    /// The plan read (its sha256) against the digest the verdict states; an index states none (`plan_bound` false in
    /// its report).
    ///
    /// # Errors
    ///
    /// `PlanNotTheVerdicts`, naming both digests.
    pub fn check_plan(&self, plan_sha256: &str) -> Res<()> {
        match &self.plan_sha256 {
            Some(w) if w != plan_sha256 => Err(format!(
                "PlanNotTheVerdicts: the plan read has sha256 {plan_sha256}; {} states plan_sha256 {w} (refused)",
                self.what()
            )),
            _ => Ok(()),
        }
    }

    /// A verdict's rows one to one with the plan's classes (by id, each once) and each row's status the plan's
    /// (`generated`, `proved empty`). An index (order 1) is not compared: its plan is outside the chain. The rows of
    /// the classes the verdict's stage scope admits; a class out of that scope has NO row in the verdict (a row
    /// there is refused). Under `full` every class (unchanged).
    ///
    /// # Errors
    ///
    /// `VerdictNotThePlans`, every difference named; the scope's refusals on a row without a stage.
    pub fn check_plan_rows(&self, plan: &Plan3) -> Res<Value> {
        if self.kind == BindingKind::RehearsalIndex {
            return Ok(json!("not compared: the rehearsal index states no plan"));
        }
        let mut bad = Vec::new();
        let mut planned: BTreeSet<&str> = BTreeSet::new();
        let mut out_of_scope = 0usize;
        for c in &plan.classes {
            if !planned.insert(c.id.as_str()) {
                bad.push(format!("the plan has two rows of {}", c.id));
            }
            match self.stage_scope.admits(c.stage.as_deref()) {
                Ok(true) => {}
                Ok(false) => {
                    out_of_scope += 1;
                    if self.rows.contains_key(&c.id) {
                        bad.push(format!(
                            "{} is of stage {}, outside the verdict's stage scope {}, and has a row in the verdict",
                            c.id,
                            c.stage.as_deref().unwrap_or("?"),
                            self.stage_scope
                        ));
                    }
                    continue;
                }
                Err(e) => {
                    bad.push(format!("{}: {e}", c.id));
                    continue;
                }
            }
            let want = c.status.map_or("pending", ClassStatus::as_str);
            match self.rows.get(&c.id) {
                None => bad.push(format!("{} ({want} in the plan) has no row in the verdict", c.id)),
                Some(s) if s != want => bad.push(format!("{}: the verdict says {s:?}, the plan {want:?}", c.id)),
                Some(_) => {}
            }
        }
        for id in self.rows.keys() {
            if !planned.contains(id.as_str()) {
                bad.push(format!("{id} has a row in the verdict and none in the plan"));
            }
        }
        if !bad.is_empty() {
            return Err(format!(
                "VerdictNotThePlans: {}'s rows against the plan's classes: {} (refused)",
                self.what(),
                bad.join("; ")
            ));
        }
        let mut out = json!({"rows": self.rows.len(), "plan_classes": plan.classes.len(), "one_to_one": true});
        if self.stage_scope.is_restricted() {
            out["stage_scope"] = json!(self.stage_scope.label());
            out["plan_classes_out_of_scope"] = json!(out_of_scope);
        }
        Ok(out)
    }

    /// The records the binding names, read and verified: for each id (`ids` `None`: every record the binding names,
    /// the full step; `Some`: the named ones, each of which the binding must name) exactly the file
    /// `dir/<id>/class_record.json`, its sha256 against the digest the binding states for that id. Nothing of `dir` is
    /// listed. Returns (path, text) in the order of the ids.
    ///
    /// # Errors
    ///
    /// `RecordNotNamed`, `MissingClass` (the named file cannot be read), `RecordNotTheBindings` (its digest is not the
    /// one stated), `RecordUnreadable` (not UTF-8), all at once.
    pub fn read_records(&self, dir: &Path, ids: Option<&[String]>) -> Res<Vec<(String, String)>> {
        let ids: Vec<String> = match ids {
            None => self.digests.keys().cloned().collect(),
            Some(named) => named.to_vec(),
        };
        let mut bad = Vec::new();
        let mut out = Vec::new();
        for id in &ids {
            let Some(want) = self.digests.get(id) else {
                bad.push(format!("RecordNotNamed: {id} is no class with a record in {}", self.what()));
                continue;
            };
            let path = dir.join(id).join("class_record.json");
            let shown = path.display().to_string();
            let stated_by = format!("{} for {id}", self.what());
            match read_verified(
                &path,
                want,
                &Verified {
                    missing: "MissingClass",
                    mismatch: "RecordNotTheBindings",
                    what: "the record",
                    stated_by: &stated_by,
                },
            ) {
                Err(e) => bad.push(e),
                Ok(b) => match String::from_utf8(b) {
                    Ok(t) => out.push((shown, t)),
                    Err(e) => bad.push(format!("RecordUnreadable: {shown}: {e}")),
                },
            }
        }
        if bad.is_empty() {
            Ok(out)
        } else {
            Err(format!("the records of the binding refused: {}", bad.join("; ")))
        }
    }

    fn check_records(&self, records: &[(String, String)]) -> Res<()> {
        let mut bad = Vec::new();
        for (path, text) in records {
            let doc: Value = serde_json::from_str(text).map_err(|e| format!("{path}: {e}"))?;
            let id = doc["header"]["class"].as_str().unwrap_or("?").to_owned();
            let s = sha256(text.as_bytes());
            match self.digests.get(&id) {
                Some(w) if *w == s => {}
                Some(w) => bad.push(format!(
                    "RecordNotTheBindings: {id} ({path}) has sha256 {s}; {} states {w} (refused)",
                    self.what()
                )),
                None => bad.push(format!(
                    "RecordNotNamed: {id} ({path}) is no class with a record in {}",
                    self.what()
                )),
            }
        }
        if bad.is_empty() {
            Ok(())
        } else {
            Err(format!("the binding of the records refused: {}", bad.join("; ")))
        }
    }

    /// The ONLY way to fit data of class records: `records` (path, TEXT; those of [`VerifiedBinding::read_records`])
    /// read by a reader the wrapper owns, each through the reader (strict reader, model, index model; a class read
    /// twice refused), each of the binding's ORDER (`RecordOrder`), each byte-equal to the binding's record of its
    /// class (`RecordNotTheBindings`). The wrapper evaluates exactly these bytes.
    ///
    /// The rehearsal index binds tagged records only: a class record of the direct method
    /// ([`crate::networks::formats::is_direct_class_record`]) under it is refused by name before any reading
    /// (`OutputsIndexOnDirectRecords`): a direct record is bound by its run's gate verdict.
    ///
    /// # Errors
    ///
    /// `OutputsIndexOnDirectRecords`; the reader's refusals (`PartialClassRecord` among them); `RecordOrder`; the
    /// binding's.
    pub fn bind_records<'m>(
        &self,
        model: &'m Model,
        model_text: &str,
        records: &[(String, String)],
    ) -> Res<BoundRecords<'m>> {
        if self.kind == BindingKind::RehearsalIndex {
            let direct: Vec<&str> = records
                .iter()
                .filter(|(_, text)| {
                    serde_json::from_str::<Value>(text)
                        .is_ok_and(|v| crate::networks::formats::is_direct_class_record(&v))
                })
                .map(|(path, _)| path.as_str())
                .collect();
            if !direct.is_empty() {
                return Err(format!(
                    "OutputsIndexOnDirectRecords: {direct:?} are class records of the direct method (value form {}); \
                     the run's outputs index (pin {}) binds tagged order-1 records only, a direct record is bound by its \
                     run's gate verdict (refused)",
                    crate::networks::formats::DIRECT_VALUE_FORM,
                    self.pin
                ));
            }
        }
        let mut src =
            ClassRecordSource::new(model, model_text).map_err(|e| format!("reader: {e}"))?;
        let mut classes = Vec::new();
        let mut bad = Vec::new();
        for (path, text) in records {
            let class = src
                .add(text)
                .map_err(|e| format!("{path}: refused by the reader: {e}"))?;
            let h = src.header(&class).ok_or("reader: no header")?;
            if h.order != self.order {
                bad.push(format!(
                    "RecordOrder: class {} ({path}) is a record of order {}, the binding ({}) binds order {} (refused)",
                    h.class,
                    h.order,
                    self.kind.as_str(),
                    self.order
                ));
            }
            classes.push(class);
        }
        if !bad.is_empty() {
            return Err(bad.join("; "));
        }
        self.check_records(records)?;
        Ok(BoundRecords {
            src,
            order: self.order,
            kind: self.kind,
            classes,
        })
    }
}

/// The class records as FIT DATA, made only by [`VerifiedBinding::bind_records`] from the bytes it checked: private
/// fields, no public constructor, no `Default`, `Clone` or deserializer.
pub struct BoundRecords<'m> {
    src: ClassRecordSource<'m>,
    order: u32,
    kind: BindingKind,
    /// The classes in the order the records were given.
    classes: Vec<Vec<String>>,
}

impl<'m> BoundRecords<'m> {
    /// The reader that holds the bound records (crate only: the decoding check of a run,
    /// `forest_keys::ng_decode::check_run`, compares its assembled coefficients with a witness).
    pub(crate) fn reader(&self) -> &ClassRecordSource<'m> {
        &self.src
    }

    /// Plants a defect in the reader of the bound records: the decoding check's controls ONLY (crate only).
    pub(crate) fn set_reader_plant(&mut self, plant: crate::forest_keys::class_records::ReaderPlant) {
        self.src.set_plant(plant);
    }

    /// The order of the records.
    #[must_use]
    pub fn order(&self) -> u32 {
        self.order
    }

    /// The kind of the binding that admitted them.
    #[must_use]
    pub fn kind(&self) -> BindingKind {
        self.kind
    }

    /// The classes in the order the records were given.
    #[must_use]
    pub fn classes_in_given_order(&self) -> &[Vec<String>] {
        &self.classes
    }

    /// The header of the record of `class`.
    #[must_use]
    pub fn header(&self, class: &[String]) -> Option<&crate::networks::formats::ClassHeader> {
        self.src.header(class)
    }

    /// The reader holding the admitted bytes (crate only: the key-text bound of the entry).
    pub(crate) fn source(&self) -> &ClassRecordSource<'m> {
        &self.src
    }
}

impl LaurentSource for BoundRecords<'_> {
    /// A class record carries the key text of its sum.
    fn has_key_text(&self) -> bool {
        true
    }

    /// The run's one form (every record admitted against the first, `ClassRecordSource::add`).
    fn form(&self) -> Result<crate::direct::DataForm, MatchingError> {
        Ok(self.src.run_form())
    }

    fn classes(&self) -> Vec<Vec<String>> {
        self.src.classes()
    }

    fn laurent(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        self.src.laurent_of(class, fp, names, samples)
    }
}

// ============================================================================================ direct run evidence

/// The verdict format of a DIRECT run: a direct verdict carries [`DIRECT_RUN_EVIDENCE_KEY`]; a TAGGED verdict stays
/// [`VERDICT_FORMAT`], byte-identical. The reader branches on the format and never accepts either for the other.
pub const DIRECT_VERDICT_FORMAT: &str = "gamma5-groups-gate-verdict/3";

/// The ONE JSON key of [`DirectRunEvidence`] in a direct verdict.
pub const DIRECT_RUN_EVIDENCE_KEY: &str = "direct_run_evidence";

/// The key of the attestation of the direct records in a direct verdict: its presence is required by the direct step
/// (step 4); its content is the gate's.
pub const DIRECT_RECORDS_KEY: &str = "direct_records";

/// The schema of [`DirectRunEvidence`].
pub const DIRECT_RUN_EVIDENCE_SCHEMA: &str = "gamma5-direct-run-evidence/1";

/// A sha256 as 64 lower-case hex digits, typed when read: the run bindings that `DirectVerdict::admit` passes to
/// [`DirectRunEvidence::admit`] and the read-side type of [`DirectRunEvidence::publication_manifest_sha256`].
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Sha256Hex(String);

impl Sha256Hex {
    /// The typed digest.
    ///
    /// # Errors
    ///
    /// The text, when it is not 64 lower-case hex digits.
    pub fn parse(s: &str) -> Res<Self> {
        if is_hex64(s) {
            Ok(Self(s.to_owned()))
        } else {
            Err(format!("{s:?} is not a sha256 (64 lower-case hex digits)"))
        }
    }

    /// The 64 hex digits.
    #[must_use]
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl std::fmt::Display for Sha256Hex {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

/// The run a direct verdict binds, and its option: `DirectVerdict:: admit` passes them to [`DirectRunEvidence::admit`]
/// once it has verified them (the non-optional bindings of `direct_records`, equal to the verdict's own; the option
/// from the verified settings). The evidence states the same run under its key `run`, and the validator requires the
/// two equal: evidence of another run, or of the other option, is refused (the anti-swap check). Its JSON: `{"option",
/// "plan_sha256", "barrier_sha256", "outputs_digest", "run_id"}`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RunBindings {
    /// The run's direct option.
    pub option: crate::direct::DirectOptionLabel,
    /// The plan's sha256.
    pub plan_sha256: Sha256Hex,
    /// The barrier's sha256.
    pub barrier_sha256: Sha256Hex,
    /// The digest of the run's outputs.
    pub outputs_digest: Sha256Hex,
    /// The run id (non-empty).
    pub run_id: String,
}

/// The keys of [`RunBindings`]' JSON.
const RUN_BINDINGS_FIELDS: [&str; 5] = ["option", "plan_sha256", "barrier_sha256", "outputs_digest", "run_id"];

impl RunBindings {
    /// The strict reader (every key present, no other key; the digests typed; `run_id` non-empty).
    ///
    /// # Errors
    ///
    /// `RunEvidenceMalformed` naming the defect.
    pub fn from_json(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(v, what, &RUN_BINDINGS_FIELDS)?;
        let option = o
            .get("option")
            .ok_or_else(|| format!("RunEvidenceMalformed: {what}.option is missing (refused)"))
            .and_then(|x| {
                crate::direct::option_from_json(x)
                    .map_err(|e| format!("RunEvidenceMalformed: {what}.option: {e} (refused)"))
            })?;
        let digest = |key: &str| -> Res<Sha256Hex> {
            let s = evidence_field(o, what, key, evidence_string)?;
            Sha256Hex::parse(&s).map_err(|e| format!("RunEvidenceMalformed: {what}.{key}: {e} (refused)"))
        };
        let run_id = evidence_field(o, what, "run_id", evidence_string)?;
        if run_id.is_empty() {
            return Err(format!("RunEvidenceMalformed: {what}.run_id is empty (refused)"));
        }
        Ok(Self {
            option,
            plan_sha256: digest("plan_sha256")?,
            barrier_sha256: digest("barrier_sha256")?,
            outputs_digest: digest("outputs_digest")?,
            run_id,
        })
    }

    /// The JSON (every key).
    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({"option": self.option.label(), "plan_sha256": self.plan_sha256.as_str(),
            "barrier_sha256": self.barrier_sha256.as_str(), "outputs_digest": self.outputs_digest.as_str(),
            "run_id": self.run_id})
    }

    /// The fields where `self` (stated) and `run` (given) differ, by name.
    pub(crate) fn differences(&self, run: &Self) -> Vec<String> {
        let mut d = Vec::new();
        if self.option != run.option {
            d.push(format!("option {} (given {})", self.option.label(), run.option.label()));
        }
        for (key, a, b) in [
            ("plan_sha256", &self.plan_sha256, &run.plan_sha256),
            ("barrier_sha256", &self.barrier_sha256, &run.barrier_sha256),
            ("outputs_digest", &self.outputs_digest, &run.outputs_digest),
        ] {
            if a != b {
                d.push(format!("{key} {a} (given {b})"));
            }
        }
        if self.run_id != run.run_id {
            d.push(format!("run_id {:?} (given {:?})", self.run_id, run.run_id));
        }
        d
    }
}

/// A coverage count: what the run planned and what the gate found hash-verified.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Coverage {
    /// Planned.
    pub planned: u64,
    /// Found, hash-verified.
    pub covered: u64,
}

/// The coloured elements' support-level checks over the run's contracted lines (`coloured_elements_clean`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ColouredElements {
    /// Lines read.
    pub lines: u64,
    /// `true`.
    pub clean: u64,
    /// `false`.
    pub unclean: u64,
    /// `null` (not measured).
    pub not_measured: u64,
}

/// The constant's flagged groups per category over the run's lines (`constant_flagged_groups`,
/// [`crate::direct_admission::FlaggedGroups`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ConstantCategories {
    /// `no_flagged_group`.
    pub no_flagged_group: u64,
    /// `flagged_all_resolved`.
    pub flagged_all_resolved: u64,
    /// `unresolved`.
    pub unresolved: u64,
}

/// The TWO named deciders of an erased `(0, 0)` group ("both deciders' outcomes"): the two-decider erasure of retained
/// constant groups: `exact_reduction`, the engine's exact reduction (the retained group's `reader_outcome`), and
/// `second_decider`, the independent exact decider of `crates/zside`, whose verdict the contraction tool reads from
/// its side file. An [`ErasedGroup`] states EXACTLY these two (the direct step refuses any other set by value).
pub const ERASED_GROUP_DECIDERS: [&str; 2] = ["exact_reduction", "second_decider"];
/// The two programs behind the zero of a group at an element which the gate let pass: the checker of the graphs,
/// whose word the gate read, and the second decider's program.
pub const GATE_ELEMENT_DECIDERS: [&str; 2] = ["graph_checker", "second_decider"];

/// The attestation as the direct closing reads it (the verdict key [`DIRECT_RECORDS_KEY`]): EXACTLY the keys
/// [`DIRECT_ATTESTATION_FIELDS`]; the nested `direct_option`, the three non-optional sha256 bindings and a
/// non-empty `run_id` (never "non-null").
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DirectAttestation {
    /// The run's bindings the attestation states.
    pub run: RunBindings,
}

/// The keys of [`DirectAttestation`]'s JSON, exactly.
pub const DIRECT_ATTESTATION_FIELDS: [&str; 5] = ["direct_option", "plan_sha256", "barrier_sha256", "outputs_digest", "run_id"];

impl DirectAttestation {
    /// Reads the attestation, strictly: an object with exactly [`DIRECT_ATTESTATION_FIELDS`], `direct_option` a
    /// direct option, each `*_sha256`/`outputs_digest` 64 lower-case hex, `run_id` a non-empty string.
    ///
    /// # Errors
    ///
    /// The defect, named in words (the direct step refuses it `RunEvidenceMissing`: no attestation of its schema).
    pub fn from_json(v: &Value) -> Res<Self> {
        let o = v.as_object().ok_or_else(|| format!("{DIRECT_RECORDS_KEY} is not an object ({v})"))?;
        let keys: BTreeSet<&str> = o.keys().map(String::as_str).collect();
        let want: BTreeSet<&str> = DIRECT_ATTESTATION_FIELDS.into_iter().collect();
        if keys != want {
            return Err(format!("{DIRECT_RECORDS_KEY} has the keys {keys:?}; exactly {want:?} are its schema"));
        }
        let option = crate::direct::option_from_json(&o["direct_option"])
            .map_err(|e| format!("{DIRECT_RECORDS_KEY}.direct_option: {e}"))?;
        let hex = |k: &str| {
            o[k].as_str()
                .ok_or_else(|| format!("{DIRECT_RECORDS_KEY}.{k} is no string"))
                .and_then(|s| Sha256Hex::parse(s).map_err(|e| format!("{DIRECT_RECORDS_KEY}.{k}: {e}")))
        };
        let run_id = o["run_id"]
            .as_str()
            .filter(|r| !r.is_empty())
            .ok_or_else(|| format!("{DIRECT_RECORDS_KEY}.run_id is not a non-empty string"))?
            .to_owned();
        Ok(Self {
            run: RunBindings {
                option,
                plan_sha256: hex("plan_sha256")?,
                barrier_sha256: hex("barrier_sha256")?,
                outputs_digest: hex("outputs_digest")?,
                run_id,
            },
        })
    }
}

/// An erased `(0, 0)` group and both deciders' outcomes (decider name -> `zero` / `nonzero` / `undecided`; the
/// deciders are [`ERASED_GROUP_DECIDERS`]). An entry WITH deciders (a two-decider erasure of a retained constant
/// group) carries the sha256 of the group's terms text and the erasure's [`ErasureIdentity`], both required by the
/// reader ([`ErasedGroup::read`]); an entry with an EMPTY decider map (the removal array's `erased_items`: pole
/// keys, exact-only, the provisional limit) carries neither and is read and written exactly as before.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ErasedGroup {
    /// The group (a two-decider erasure: `<graph>/<location>/(r,k)/<mass_state>/<first 16 hex of terms_sha256>`).
    pub group: String,
    /// The sha256 of the group's terms text (64 lower-case hex); `None` exactly when the decider map is empty.
    pub terms_sha256: Option<String>,
    /// Each decider's outcome.
    pub deciders: BTreeMap<String, String>,
    /// Who decided (the two commits and the two digests); `None` exactly when the decider map is empty.
    pub identity: Option<ErasureIdentity>,
    /// The gate whose table has the words of both programs; `None` for an erasure by the side file. The identity's
    /// `side_file_sha256` is then the digest of that table.
    pub gate: Option<GateWord>,
}

/// How a retained group is zero.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErasureWay {
    /// The terms of the group add up to zero.
    TermsAlone,
    /// They do so with the momentum conservation of the element they stand in; never for a group of the record.
    ElementConservation,
}

impl ErasureWay {
    /// Its text in an entry.
    pub fn text(self) -> &'static str {
        match self {
            Self::TermsAlone => "terms alone",
            Self::ElementConservation => "with the conservation of the element",
        }
    }
}

/// The word of a gate on an erased group.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GateWord {
    /// The sha256 of the gate's `verdict.json`.
    pub verdict_sha256: String,
    /// How the group is zero.
    pub way: ErasureWay,
}

impl GateWord {
    fn read(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(v, what, &["verdict_sha256", "way"])?;
        let ways = [ErasureWay::TermsAlone, ErasureWay::ElementConservation];
        Ok(Self {
            verdict_sha256: evidence_field(o, what, "verdict_sha256", |x| {
                x.as_str().filter(|s| is_hex64(s)).map(str::to_owned)
            })?,
            way: evidence_field(o, what, "way", |x| ways.into_iter().find(|way| *x == way.text()))?,
        })
    }

    fn json(&self) -> Value {
        json!({"verdict_sha256": self.verdict_sha256, "way": self.way.text()})
    }
}

/// The keys of [`ErasureIdentity`]'s JSON, exactly.
pub const ERASURE_IDENTITY_FIELDS: [&str; 4] =
    ["engine_commit", "contraction_tool_commit", "second_decider_sha256", "side_file_sha256"];

/// The identity of a two-decider erasure: `engine_commit`, the engine build in which the exact reduction ran (the raw
/// record's `gammaloop_id`); `contraction_tool_commit`, the contraction tool's build that joined the two deciders;
/// `second_decider_sha256`, the sha256 of the second decider's source (`crates/zside/src/second_decider.rs`, as its
/// side file states it); `side_file_sha256`, the sha256 of the side file the contraction read. The two commits are
/// full commit ids ([`crate::build_identity::is_full_commit`]), the two digests 64 lower-case hex.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ErasureIdentity {
    /// The engine build of the exact reduction.
    pub engine_commit: String,
    /// The contraction tool's build.
    pub contraction_tool_commit: String,
    /// The sha256 of the second decider's source.
    pub second_decider_sha256: String,
    /// The sha256 of the side file.
    pub side_file_sha256: String,
}

/// The writer-receipt outcome (`gammaloop-writer-receipts::report::check`): what it covered and whether it passed.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Receipts {
    /// The receipts report's sha256.
    pub report_sha256: String,
    /// The engine's receipts checked.
    pub engine: bool,
    /// The chunk sums' receipts checked.
    pub chunk_sums: bool,
    /// The class sums' receipts checked.
    pub class_sums: bool,
    /// The check passed.
    pub passed: bool,
}

/// Option C's counters over the run's lines: the additive ones summed, the orders and depths as maxima (`None` when
/// none was measured).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct OptionCCounters {
    /// `fallbacks`, summed.
    pub fallbacks: u64,
    /// `root_channels`, summed per channel.
    pub root_channels: BTreeMap<String, u64>,
    /// `scalar_order_max`, maximum.
    pub scalar_order_max: Option<i64>,
    /// `root_scalar_order_max`, maximum.
    pub root_scalar_order_max: Option<i64>,
    /// `master_order_max`, maximum.
    pub master_order_max: Option<i64>,
    /// `master_depth_max`, maximum.
    pub master_depth_max: Option<i64>,
}

/// One graph's eligibility (`ForeignSource`), from the frozen networks' bound occurrences through the pinned model's
/// vertex rules: every vertex operator in `{S0, Delta1, a<j>, DeltaS<j>: j < l}`, role counts (`Breaking` = the
/// graph's ghost number, `CtSingular` = 0), loop orders summing to `l`, `1 <= loops <= l`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GraphEligibility {
    /// The class.
    pub class: String,
    /// The graph.
    pub graph: String,
    /// The class's ghost number.
    pub ghost: u8,
    /// The graph's loops.
    pub loops: u32,
    /// Vertex operator -> occurrences.
    pub operators: BTreeMap<String, u32>,
    /// Vertices of role `Breaking`.
    pub breaking: u32,
    /// Vertices of role `CtSingular`.
    pub ct_singular: u32,
    /// The vertices' loop orders summed.
    pub vertex_loop_orders: u32,
    /// Eligible.
    pub eligible: bool,
    /// Why not, when not eligible.
    pub refusal: Option<String>,
}

/// THE run evidence of a direct verdict, under the one key [`DIRECT_RUN_EVIDENCE_KEY`] of a
/// [`DIRECT_VERDICT_FORMAT`] verdict, filled by `groups_gate` from what it hash-verifies. A section the gate could
/// not fill is `None`; the direct step refuses it by name (step 4: `RunEvidenceMissing`, `ReceiptsNotInVerdict`),
/// never takes it as zero. Every key is present in its JSON (an absent section is `null`). The gate calls
/// [`DirectRunEvidence::admit`] with the verified run; no count of the verdict is compared here (this validator
/// needs none).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DirectRunEvidence {
    /// [`DIRECT_RUN_EVIDENCE_SCHEMA`].
    pub schema: String,
    /// The run this evidence is of, as the gate states it (required by [`DirectRunEvidence::admit`]: equal to the run
    /// the gate verified, else `RunEvidenceMismatch`).
    pub run: Option<RunBindings>,
    /// Raw graph coverage.
    pub raw_graphs: Option<Coverage>,
    /// Coloured-element coverage.
    pub coloured_elements: Option<ColouredElements>,
    /// Per-category constant counts.
    pub constants: Option<ConstantCategories>,
    /// The unresolved groups by name.
    pub unresolved_groups: Option<Vec<String>>,
    /// Every erased `(0, 0)` group with both deciders' outcomes.
    pub erased_groups: Option<Vec<ErasedGroup>>,
    /// The writer-receipt outcome.
    pub receipts: Option<Receipts>,
    /// Option C's counters (`None` on option A).
    pub option_c: Option<OptionCCounters>,
    /// Per-graph eligibility.
    pub eligibility: Option<Vec<GraphEligibility>>,
    /// The run-level ghost-one external space declaration (`d_dimensional` / `four_dimensional`).
    pub ghost_one_external_space: Option<String>,
    /// The pinned publication manifest of the consumed direct model (`c >= 2`), from the run's settings file. Typed
    /// when read: 64 lower-case hex digits, or `null`.
    pub publication_manifest_sha256: Option<Sha256Hex>,
    /// The run's records were REPLAYED from an admitted seed ([`ReplayedFrom`]). The ONE optional key of the evidence
    /// ([`DIRECT_RUN_EVIDENCE_OPTIONAL`]): written only for a run frozen with a `seed_source`, absent otherwise (the
    /// evidence of every other run byte-identical).
    pub replayed_from: Option<ReplayedFrom>,
}

/// The optional keys of [`DirectRunEvidence`] (written only when stated, never `null`).
pub const DIRECT_RUN_EVIDENCE_OPTIONAL: [&str; 1] = ["replayed_from"];

/// The keys of [`ReplayedFrom`]'s JSON, exactly.
pub const REPLAYED_FROM_FIELDS: [&str; 3] = ["source_run", "engine_commit", "statement"];

/// The records of a run were replayed from an admitted seed, not evaluated by its engine: the source run (its
/// directory, as the run's frozen `seed_source.run_dir`) and the run's frozen `engine_commit`, which every replayed
/// record's `gammaloop_id` equals (the multiplet route's verdict checks it). Its JSON states
/// [`ReplayedFrom::statement`], checked on read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReplayedFrom {
    /// The source run's directory.
    pub source_run: String,
    /// The run's frozen engine commit (a full commit id).
    pub engine_commit: String,
}

impl ReplayedFrom {
    /// `records replayed from <source run> (engine <engine_commit>)`.
    #[must_use]
    pub fn statement(&self) -> String {
        format!("records replayed from {} (engine {})", self.source_run, self.engine_commit)
    }

    /// The strict reader: exactly [`REPLAYED_FROM_FIELDS`], a non-empty source run, a full engine commit
    /// ([`crate::build_identity::is_full_commit`]), the statement equal to [`ReplayedFrom::statement`].
    ///
    /// # Errors
    ///
    /// `RunEvidenceMalformed` naming the defect.
    pub fn read(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(v, what, &REPLAYED_FROM_FIELDS)?;
        let source_run = evidence_field(o, what, "source_run", evidence_string)?;
        let engine_commit = evidence_field(o, what, "engine_commit", evidence_string)?;
        let statement = evidence_field(o, what, "statement", evidence_string)?;
        if source_run.is_empty() || !crate::build_identity::is_full_commit(&engine_commit) {
            return Err(format!(
                "RunEvidenceMalformed: {what}: source run {source_run:?}, engine {engine_commit:?} (a source run and a \
                 full commit id are required; refused)"
            ));
        }
        let replayed = Self { source_run, engine_commit };
        if statement != replayed.statement() {
            return Err(format!(
                "RunEvidenceMalformed: {what}.statement {statement:?} is not {:?} (refused)",
                replayed.statement()
            ));
        }
        Ok(replayed)
    }

    /// The JSON (every key).
    #[must_use]
    pub fn json(&self) -> Value {
        json!({"source_run": self.source_run, "engine_commit": self.engine_commit, "statement": self.statement()})
    }
}

/// The strict reader of the evidence's JSON objects: the object with exactly the known keys (an unknown key refuses).
fn evidence_object<'a>(v: &'a Value, what: &str, keys: &[&str]) -> Res<&'a serde_json::Map<String, Value>> {
    let o = v
        .as_object()
        .ok_or_else(|| format!("RunEvidenceMalformed: {what} is not an object (refused)"))?;
    if let Some(k) = o.keys().find(|k| !keys.contains(&k.as_str())) {
        return Err(format!("RunEvidenceMalformed: {what} has the unknown field {k:?} (refused)"));
    }
    Ok(o)
}

/// A required field of an evidence object, read by `f`; `None` from `f` is a mistyped field.
fn evidence_field<T>(
    o: &serde_json::Map<String, Value>,
    what: &str,
    key: &str,
    f: impl Fn(&Value) -> Option<T>,
) -> Res<T> {
    o.get(key)
        .and_then(f)
        .ok_or_else(|| format!("RunEvidenceMalformed: {what}.{key} is missing or mistyped (refused)"))
}

/// An optional (absent or `null`) field of an evidence object, read by `f` when present.
fn evidence_optional<T>(
    o: &serde_json::Map<String, Value>,
    what: &str,
    key: &str,
    f: impl Fn(&Value) -> Res<T>,
) -> Res<Option<T>> {
    match o.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => f(v).map(Some).map_err(|e| {
            if e.starts_with("RunEvidenceMalformed: ") {
                e
            } else {
                format!("RunEvidenceMalformed: {what}.{key}: {e} (refused)")
            }
        }),
    }
}

/// A JSON object of numbers `name -> n` (strict: every value an unsigned integer that fits `T`).
fn evidence_counts<T: TryFrom<u64>>(v: &Value, what: &str) -> Res<BTreeMap<String, T>> {
    let o = v
        .as_object()
        .ok_or_else(|| format!("RunEvidenceMalformed: {what} is not an object (refused)"))?;
    o.iter()
        .map(|(k, x)| {
            x.as_u64()
                .and_then(|n| T::try_from(n).ok())
                .map(|n| (k.clone(), n))
                .ok_or_else(|| format!("RunEvidenceMalformed: {what}.{k} is not a count (refused)"))
        })
        .collect()
}

fn evidence_u32(v: &Value) -> Option<u32> {
    v.as_u64().and_then(|n| u32::try_from(n).ok())
}

fn evidence_string(v: &Value) -> Option<String> {
    v.as_str().map(str::to_owned)
}

impl Coverage {
    fn read(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(v, what, &["planned", "covered"])?;
        Ok(Self {
            planned: evidence_field(o, what, "planned", Value::as_u64)?,
            covered: evidence_field(o, what, "covered", Value::as_u64)?,
        })
    }

    fn json(&self) -> Value {
        json!({"planned": self.planned, "covered": self.covered})
    }
}

impl ColouredElements {
    fn read(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(v, what, &["lines", "clean", "unclean", "not_measured"])?;
        Ok(Self {
            lines: evidence_field(o, what, "lines", Value::as_u64)?,
            clean: evidence_field(o, what, "clean", Value::as_u64)?,
            unclean: evidence_field(o, what, "unclean", Value::as_u64)?,
            not_measured: evidence_field(o, what, "not_measured", Value::as_u64)?,
        })
    }

    fn json(&self) -> Value {
        json!({"lines": self.lines, "clean": self.clean, "unclean": self.unclean, "not_measured": self.not_measured})
    }
}

impl ConstantCategories {
    fn read(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(v, what, &["no_flagged_group", "flagged_all_resolved", "unresolved"])?;
        Ok(Self {
            no_flagged_group: evidence_field(o, what, "no_flagged_group", Value::as_u64)?,
            flagged_all_resolved: evidence_field(o, what, "flagged_all_resolved", Value::as_u64)?,
            unresolved: evidence_field(o, what, "unresolved", Value::as_u64)?,
        })
    }

    fn json(&self) -> Value {
        json!({"no_flagged_group": self.no_flagged_group, "flagged_all_resolved": self.flagged_all_resolved,
            "unresolved": self.unresolved})
    }
}

impl ErasedGroup {
    /// Reads one entry, strictly (the binding's reader and the ONE flagged-group rule of
    /// [`crate::direct_admission::erasure_coverage`]): an object with `group` (a text) and `deciders` (a map of texts).
    /// An entry with deciders also requires `terms_sha256` (64 lower-case hex) and `identity`
    /// ([`ErasureIdentity::read`]), and one that rests on a gate its word `gate` ([`GateWord`]); an entry with an empty
    /// decider map carries none of them. An absent or unknown key, or a mistyped one, is refused
    /// (`RunEvidenceMalformed`).
    ///
    /// # Errors
    ///
    /// `RunEvidenceMalformed` naming the defect.
    pub fn read(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(v, what, &["group", "terms_sha256", "deciders", "identity", "gate"])?;
        let deciders = evidence_field(o, what, "deciders", |d| {
            d.as_object()?
                .iter()
                .map(|(k, x)| x.as_str().map(|s| (k.clone(), s.to_owned())))
                .collect::<Option<BTreeMap<_, _>>>()
        })?;
        let group = evidence_field(o, what, "group", evidence_string)?;
        if deciders.is_empty() {
            // the removal array's entry (pole keys, exact-only, the provisional limit)
            if let Some(k) = ["terms_sha256", "identity", "gate"].into_iter().find(|k| o.contains_key(*k)) {
                return Err(format!(
                    "RunEvidenceMalformed: {what} has the field {k:?} beside an empty decider map (an entry of the \
                     removal array carries none; refused)"
                ));
            }
            return Ok(Self { group, terms_sha256: None, deciders, identity: None, gate: None });
        }
        let terms_sha256 = evidence_field(o, what, "terms_sha256", |x| {
            x.as_str().filter(|s| is_hex64(s)).map(str::to_owned)
        })?;
        let identity = match o.get("identity") {
            Some(x) => ErasureIdentity::read(x, &format!("{what}.identity"))?,
            None => {
                return Err(format!(
                    "RunEvidenceMalformed: {what}.identity is missing (an entry with deciders carries the identity of \
                     its erasure; refused)"
                ));
            }
        };
        let gate = o.get("gate").map(|x| GateWord::read(x, &format!("{what}.gate"))).transpose()?;
        Ok(Self { group, terms_sha256: Some(terms_sha256), deciders, identity: Some(identity), gate })
    }

    /// The entry's JSON: `{group, deciders}` for an entry with an empty decider map, no `terms_sha256` and no identity;
    /// else all four keys, one the entry lacks written `null`, so that the reader refuses it (the writer never drops a
    /// key silently), and `gate` where the entry rests on one.
    pub fn json(&self) -> Value {
        if self.deciders.is_empty() && self.terms_sha256.is_none() && self.identity.is_none() && self.gate.is_none() {
            return json!({"group": self.group, "deciders": self.deciders});
        }
        let mut entry = json!({"group": self.group, "terms_sha256": self.terms_sha256, "deciders": self.deciders,
            "identity": self.identity.as_ref().map(ErasureIdentity::json)});
        if let Some(gate) = &self.gate {
            entry["gate"] = gate.json();
        }
        entry
    }

    /// Whether the entry carries what a two-decider erasure states beside its deciders: its terms' sha256 (64
    /// lower-case hex) and a complete identity ([`ErasureIdentity::complete`]).
    pub fn carries_identity(&self) -> bool {
        self.terms_sha256.as_deref().is_some_and(is_hex64) && self.identity.as_ref().is_some_and(ErasureIdentity::complete)
    }

    /// Whether the entry is a COMPLETE two-decider erasure (the rule's condition on each entry): its deciders are
    /// exactly [`ERASED_GROUP_DECIDERS`], or by the word of a gate [`GATE_ELEMENT_DECIDERS`], each `zero`, and it
    /// carries its identity ([`ErasedGroup::carries_identity`]). A zero by the conservation of an element has the word
    /// of a gate and its two programs. That such a group stands at an element is seen where the name is read
    /// ([`crate::direct_admission::RetainedContent::of_erased`]).
    ///
    /// # Errors
    ///
    /// What is missing or not `zero`.
    pub fn complete_erasure(&self) -> Res<()> {
        let named: BTreeSet<&str> = self.deciders.keys().map(String::as_str).collect();
        let reduction = named == ERASED_GROUP_DECIDERS.into_iter().collect::<BTreeSet<&str>>();
        if !reduction && !(self.gate.is_some() && named == GATE_ELEMENT_DECIDERS.into_iter().collect::<BTreeSet<&str>>()) {
            return Err(format!(
                "the erased group {} states the decider(s) {:?}; exactly {ERASED_GROUP_DECIDERS:?} are required, or with \
                 the word of a gate {GATE_ELEMENT_DECIDERS:?}",
                self.group, self.deciders
            ));
        }
        if reduction && self.gate.as_ref().is_some_and(|gate| gate.way == ErasureWay::ElementConservation) {
            return Err(format!(
                "the erased group {} is zero by the conservation of its element, of which the exact reduction knows nothing",
                self.group
            ));
        }
        if let Some((decider, outcome)) = self.deciders.iter().find(|(_, outcome)| outcome.as_str() != "zero") {
            return Err(format!("the erased group {} has {decider}: {outcome} (both deciders' zero required)", self.group));
        }
        if !self.carries_identity() {
            return Err(format!(
                "the erased group {} lacks its terms_sha256 or a complete identity {ERASURE_IDENTITY_FIELDS:?}",
                self.group
            ));
        }
        Ok(())
    }

    /// Whether the entry is POSITIVELY an engine POLE REMOVAL: an empty decider map, no `terms_sha256`, no identity,
    /// and the group the gate's fill writes for one entry of an engine removal array, `<record id>|<record or element
    /// index>|<mass state>|<entry>`: a non-empty id, `record` or a decimal element index, the mass state
    /// `after_mass_identification` or `before_mass_identification`, and the entry the engine writes (`renormalize.rs`,
    /// `{"k", "r", "terms"}`, exactly these keys, unsigned integers) with `k >= 1` (the engine removes a pole only; a
    /// direct `(0, 0)` group is always retained, `exact_zero.rs`) and `terms >= 1`. Anything else with an empty decider
    /// map is no pole removal.
    ///
    /// # Errors
    ///
    /// Why the entry is not one, in words.
    pub fn pole_removal(&self) -> Res<()> {
        let no = |why: &str| format!("the erased group {} is no engine pole removal: {why}", self.group);
        if !self.deciders.is_empty() || self.terms_sha256.is_some() || self.identity.is_some() || self.gate.is_some() {
            return Err(no("it states deciders, a terms_sha256 or an identity"));
        }
        let parts: Vec<&str> = self.group.splitn(4, '|').collect();
        let [id, at, state, entry] = parts.as_slice() else {
            return Err(no("not <record id>|<record or element index>|<mass state>|<entry>"));
        };
        if id.is_empty() {
            return Err(no("no record id"));
        }
        if *at != "record" && (at.is_empty() || !at.bytes().all(|b| b.is_ascii_digit())) {
            return Err(no("neither record nor an element index"));
        }
        if !["after_mass_identification", "before_mass_identification"].contains(state) {
            return Err(no("not a removal array's mass state"));
        }
        let v: Value = serde_json::from_str(entry).map_err(|_| no("its entry is not JSON"))?;
        let o = v.as_object().filter(|o| o.len() == 3).ok_or_else(|| no("its entry is not {k, r, terms}"))?;
        let field = |k: &str| o.get(k).and_then(Value::as_u64).ok_or_else(|| no("its entry is not {k, r, terms} of unsigned integers"));
        let (k, _, terms) = (field("k")?, field("r")?, field("terms")?);
        if k == 0 {
            return Err(no("k = 0 (an engine removes poles only; a retained (0, 0) group needs both deciders)"));
        }
        if terms == 0 {
            return Err(no("terms = 0"));
        }
        Ok(())
    }
}

impl ErasureIdentity {
    /// Reads the identity, strictly: an object with exactly [`ERASURE_IDENTITY_FIELDS`], the two commits full commit
    /// ids, the two digests 64 lower-case hex.
    ///
    /// # Errors
    ///
    /// `RunEvidenceMalformed` naming the defect (an absent, unknown or malformed key).
    pub fn read(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(v, what, &ERASURE_IDENTITY_FIELDS)?;
        let commit = |k: &str| {
            evidence_field(o, what, k, |x| {
                x.as_str().filter(|s| crate::build_identity::is_full_commit(s)).map(str::to_owned)
            })
        };
        let digest = |k: &str| evidence_field(o, what, k, |x| x.as_str().filter(|s| is_hex64(s)).map(str::to_owned));
        Ok(Self {
            engine_commit: commit("engine_commit")?,
            contraction_tool_commit: commit("contraction_tool_commit")?,
            second_decider_sha256: digest("second_decider_sha256")?,
            side_file_sha256: digest("side_file_sha256")?,
        })
    }

    /// Whether every field is well formed, as [`ErasureIdentity::read`] admits it.
    pub fn complete(&self) -> bool {
        crate::build_identity::is_full_commit(&self.engine_commit)
            && crate::build_identity::is_full_commit(&self.contraction_tool_commit)
            && is_hex64(&self.second_decider_sha256)
            && is_hex64(&self.side_file_sha256)
    }

    /// The identity's JSON.
    pub fn json(&self) -> Value {
        json!({"engine_commit": self.engine_commit, "contraction_tool_commit": self.contraction_tool_commit,
            "second_decider_sha256": self.second_decider_sha256, "side_file_sha256": self.side_file_sha256})
    }
}

impl Receipts {
    fn read(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(v, what, &["report_sha256", "engine", "chunk_sums", "class_sums", "passed"])?;
        Ok(Self {
            report_sha256: evidence_field(o, what, "report_sha256", evidence_string)?,
            engine: evidence_field(o, what, "engine", Value::as_bool)?,
            chunk_sums: evidence_field(o, what, "chunk_sums", Value::as_bool)?,
            class_sums: evidence_field(o, what, "class_sums", Value::as_bool)?,
            passed: evidence_field(o, what, "passed", Value::as_bool)?,
        })
    }

    fn json(&self) -> Value {
        json!({"report_sha256": self.report_sha256, "engine": self.engine, "chunk_sums": self.chunk_sums,
            "class_sums": self.class_sums, "passed": self.passed})
    }
}

impl OptionCCounters {
    fn read(v: &Value, what: &str) -> Res<Self> {
        const MAXIMA: [&str; 4] = ["scalar_order_max", "root_scalar_order_max", "master_order_max", "master_depth_max"];
        let o = evidence_object(
            v,
            what,
            &["fallbacks", "root_channels", "scalar_order_max", "root_scalar_order_max", "master_order_max", "master_depth_max"],
        )?;
        let max = |k: &str| {
            evidence_optional(o, what, k, |x| x.as_i64().ok_or_else(|| "not an integer".to_owned()))
        };
        let [a, b, c, d] = MAXIMA.map(max);
        Ok(Self {
            fallbacks: evidence_field(o, what, "fallbacks", Value::as_u64)?,
            root_channels: evidence_counts(
                o.get("root_channels").unwrap_or(&Value::Null),
                &format!("{what}.root_channels"),
            )?,
            scalar_order_max: a?,
            root_scalar_order_max: b?,
            master_order_max: c?,
            master_depth_max: d?,
        })
    }

    fn json(&self) -> Value {
        json!({"fallbacks": self.fallbacks, "root_channels": self.root_channels,
            "scalar_order_max": self.scalar_order_max, "root_scalar_order_max": self.root_scalar_order_max,
            "master_order_max": self.master_order_max, "master_depth_max": self.master_depth_max})
    }
}

impl GraphEligibility {
    fn read(v: &Value, what: &str) -> Res<Self> {
        let o = evidence_object(
            v,
            what,
            &["class", "graph", "ghost", "loops", "operators", "breaking", "ct_singular", "vertex_loop_orders", "eligible", "refusal"],
        )?;
        Ok(Self {
            class: evidence_field(o, what, "class", evidence_string)?,
            graph: evidence_field(o, what, "graph", evidence_string)?,
            ghost: evidence_field(o, what, "ghost", |x| x.as_u64().and_then(|n| u8::try_from(n).ok()))?,
            loops: evidence_field(o, what, "loops", evidence_u32)?,
            operators: evidence_counts(o.get("operators").unwrap_or(&Value::Null), &format!("{what}.operators"))?,
            breaking: evidence_field(o, what, "breaking", evidence_u32)?,
            ct_singular: evidence_field(o, what, "ct_singular", evidence_u32)?,
            vertex_loop_orders: evidence_field(o, what, "vertex_loop_orders", evidence_u32)?,
            eligible: evidence_field(o, what, "eligible", Value::as_bool)?,
            refusal: evidence_optional(o, what, "refusal", |x| {
                x.as_str().map(str::to_owned).ok_or_else(|| "not a string".to_owned())
            })?,
        })
    }

    fn json(&self) -> Value {
        json!({"class": self.class, "graph": self.graph, "ghost": self.ghost, "loops": self.loops,
            "operators": self.operators, "breaking": self.breaking, "ct_singular": self.ct_singular,
            "vertex_loop_orders": self.vertex_loop_orders, "eligible": self.eligible, "refusal": self.refusal})
    }
}

/// The keys of [`DirectRunEvidence`] (its schema `gamma5-direct-run-evidence/1`).
const DIRECT_RUN_EVIDENCE_FIELDS: [&str; 12] = [
    "schema",
    "run",
    "raw_graphs",
    "coloured_elements",
    "constants",
    "unresolved_groups",
    "erased_groups",
    "receipts",
    "option_c",
    "eligibility",
    "ghost_one_external_space",
    "publication_manifest_sha256",
];

impl DirectRunEvidence {
    /// The direct closing's typed validator, the one the `DirectVerdict::admit` calls with the run it verified:
    /// [`DirectRunEvidence::from_json`], then the stated run (`run`) present and EQUAL to `run`, every field (the
    /// anti-swap check). No count is compared.
    ///
    /// # Errors
    ///
    /// `RunEvidenceMalformed` (as [`DirectRunEvidence::from_json`]; `run` missing or `null`); `RunEvidenceMismatch`
    /// naming each field that differs.
    pub fn admit(v: &Value, run: &RunBindings) -> Res<Self> {
        Self::admit_typed(v, run).map_err(|r| r.text)
    }

    /// [`DirectRunEvidence::admit`] with its refusal TYPED: `RunEvidenceMalformed` for every refusal of
    /// [`DirectRunEvidence::from_json`] (each of its refusals is that name) and a null `run`, `RunEvidenceMismatch` for
    /// another run; the same texts.
    ///
    /// # Errors
    ///
    /// As [`DirectRunEvidence::admit`].
    pub fn admit_typed(v: &Value, run: &RunBindings) -> Result<Self, BindingRefusal> {
        let ev = Self::from_json(v).map_err(|t| BindingRefusal::new("RunEvidenceMalformed", t))?;
        let stated = ev.run.as_ref().ok_or_else(|| {
            BindingRefusal::new(
                "RunEvidenceMalformed",
                format!("RunEvidenceMalformed: {DIRECT_RUN_EVIDENCE_KEY}.run is null: the evidence states no run (refused)"),
            )
        })?;
        let d = stated.differences(run);
        if !d.is_empty() {
            return Err(BindingRefusal::new("RunEvidenceMismatch", format!(
                "RunEvidenceMismatch: {DIRECT_RUN_EVIDENCE_KEY} is evidence of another run than the verdict's: {} (refused)",
                d.join("; ")
            )));
        }
        Ok(ev)
    }

    /// Reads the evidence from its JSON, structurally (the binding's reader, after the admission called
    /// [`DirectRunEvidence::admit`]). Strict: every key present and no other, at every level; the schema checked;
    /// each section `null` (`None`) or well formed; `publication_manifest_sha256` 64 lower-case hex or `null`.
    ///
    /// # Errors
    ///
    /// `RunEvidenceMalformed` naming the defect.
    pub fn from_json(v: &Value) -> Res<Self> {
        let what = DIRECT_RUN_EVIDENCE_KEY;
        let known: Vec<&str> = DIRECT_RUN_EVIDENCE_FIELDS.iter().chain(&DIRECT_RUN_EVIDENCE_OPTIONAL).copied().collect();
        let o = evidence_object(v, what, &known)?;
        if let Some(k) = DIRECT_RUN_EVIDENCE_FIELDS.iter().find(|k| !o.contains_key(**k)) {
            return Err(format!(
                "RunEvidenceMalformed: {what} has no key {k:?} (every key is written; an absent section is null; refused)"
            ));
        }
        let schema = evidence_field(o, what, "schema", evidence_string)?;
        if schema != DIRECT_RUN_EVIDENCE_SCHEMA {
            return Err(format!(
                "RunEvidenceMalformed: {what}: schema {schema:?} is not {DIRECT_RUN_EVIDENCE_SCHEMA} (refused)"
            ));
        }
        let strings = |x: &Value| -> Res<Vec<String>> {
            x.as_array()
                .ok_or_else(|| "not an array".to_owned())?
                .iter()
                .map(|s| s.as_str().map(str::to_owned).ok_or_else(|| "an entry is not a string".to_owned()))
                .collect()
        };
        Ok(Self {
            schema,
            run: evidence_optional(o, what, "run", |x| RunBindings::from_json(x, &format!("{what}.run")))?,
            raw_graphs: evidence_optional(o, what, "raw_graphs", |x| Coverage::read(x, &format!("{what}.raw_graphs")))?,
            coloured_elements: evidence_optional(o, what, "coloured_elements", |x| {
                ColouredElements::read(x, &format!("{what}.coloured_elements"))
            })?,
            constants: evidence_optional(o, what, "constants", |x| {
                ConstantCategories::read(x, &format!("{what}.constants"))
            })?,
            unresolved_groups: evidence_optional(o, what, "unresolved_groups", strings)?,
            erased_groups: evidence_optional(o, what, "erased_groups", |x| {
                x.as_array()
                    .ok_or_else(|| "not an array".to_owned())?
                    .iter()
                    .enumerate()
                    .map(|(i, g)| ErasedGroup::read(g, &format!("{what}.erased_groups[{i}]")))
                    .collect()
            })?,
            receipts: evidence_optional(o, what, "receipts", |x| Receipts::read(x, &format!("{what}.receipts")))?,
            option_c: evidence_optional(o, what, "option_c", |x| OptionCCounters::read(x, &format!("{what}.option_c")))?,
            eligibility: evidence_optional(o, what, "eligibility", |x| {
                x.as_array()
                    .ok_or_else(|| "not an array".to_owned())?
                    .iter()
                    .enumerate()
                    .map(|(i, g)| GraphEligibility::read(g, &format!("{what}.eligibility[{i}]")))
                    .collect()
            })?,
            ghost_one_external_space: evidence_optional(o, what, "ghost_one_external_space", |x| {
                x.as_str().map(str::to_owned).ok_or_else(|| "not a string".to_owned())
            })?,
            publication_manifest_sha256: evidence_optional(o, what, "publication_manifest_sha256", |x| {
                x.as_str().ok_or_else(|| format!("{x} is no sha256")).and_then(Sha256Hex::parse)
            })?,
            replayed_from: evidence_optional(o, what, "replayed_from", |x| {
                ReplayedFrom::read(x, &format!("{what}.replayed_from"))
            })?,
        })
    }

    /// The JSON under [`DIRECT_RUN_EVIDENCE_KEY`] (every key written; an absent section is `null`), and the optional
    /// key `replayed_from` only when stated.
    #[must_use]
    pub fn to_json(&self) -> Value {
        let mut v = json!({
            "schema": self.schema,
            "run": self.run.as_ref().map(RunBindings::to_json),
            "raw_graphs": self.raw_graphs.as_ref().map(Coverage::json),
            "coloured_elements": self.coloured_elements.as_ref().map(ColouredElements::json),
            "constants": self.constants.as_ref().map(ConstantCategories::json),
            "unresolved_groups": self.unresolved_groups,
            "erased_groups": self.erased_groups.as_ref().map(|g| g.iter().map(ErasedGroup::json).collect::<Vec<_>>()),
            "receipts": self.receipts.as_ref().map(Receipts::json),
            "option_c": self.option_c.as_ref().map(OptionCCounters::json),
            "eligibility": self.eligibility.as_ref().map(|g| g.iter().map(GraphEligibility::json).collect::<Vec<_>>()),
            "ghost_one_external_space": self.ghost_one_external_space,
            "publication_manifest_sha256": self.publication_manifest_sha256.as_ref().map(Sha256Hex::as_str),
        });
        if let Some(replayed) = &self.replayed_from {
            v["replayed_from"] = replayed.json();
        }
        v
    }
}

/// The outcome of the ONE typed admission of a `/3` verdict (`DirectVerdict::admit`): `Outcome::Pass` or
/// `Outcome::Refused { names }`.
#[derive(Clone, Debug, PartialEq, Eq)]
enum DirectOutcome {
    /// A passing direct verdict, with its option (typed).
    Pass {
        /// The verdict's own option.
        option: crate::direct::DirectOptionLabel,
    },
    /// A genuine refused direct verdict, with its refusal names.
    Refused(Vec<String>),
}

/// The `DirectVerdict::admit` (`admit_verdict`'s `/3` branch calls it), in tests and in a real run alike (no
/// stand-in): its refusal is returned by its own name (`DirectVerdictMalformed`, `DirectOptionMismatch`,
/// `DirectAttestationMissing`); `verdict: refused` returns the keys of `refusals_by_name`; a pass is a usable binding
/// only with `direct_run_evidence` accepted by the direct closing's validator [`DirectRunEvidence::admit_typed`] with
/// the run and option of the verdict's own attestation (`direct_records`, which it requires on a pass and binds to
/// the top-level values). It reads the bytes of the pinned verdict: the document parsed from them, written again (the
/// same JSON values).
fn direct_verdict_admit(
    doc: &Value,
    expected_option: Option<crate::direct::DirectOptionLabel>,
) -> Result<DirectOutcome, BindingRefusal> {
    use crate::direct_verdict::{DIRECT_ATTESTATION_MISSING, DirectOutcome as G, DirectVerdict};
    let bytes = serde_json::to_vec(doc).map_err(|e| {
        BindingRefusal::new(
            "BindingFormat",
            format!("BindingFormat: the pinned direct verdict is not written again: {e}"),
        )
    })?;
    let v = DirectVerdict::admit(&bytes, expected_option).map_err(|e| BindingRefusal::new(e.name, e.to_string()))?;
    match v.outcome {
        G::Refused { names, .. } => Ok(DirectOutcome::Refused(names.into_iter().collect())),
        G::Pass => {
            let (Some(records), Some(ev)) = (v.direct_records, v.direct_run_evidence) else {
                return Err(BindingRefusal::new(
                    DIRECT_ATTESTATION_MISSING,
                    format!("{DIRECT_ATTESTATION_MISSING}: an admitted pass without both attestations"),
                ));
            };
            let digest = |key: &str, s: &str| {
                Sha256Hex::parse(s).map_err(|e| {
                    let text = format!("VerdictMalformed: {DIRECT_RECORDS_KEY}.{key}: {e}");
                    BindingRefusal::new("VerdictMalformed", text)
                })
            };
            let run = RunBindings {
                option: records.direct_option,
                plan_sha256: digest("plan_sha256", &records.plan_sha256)?,
                barrier_sha256: digest("barrier_sha256", &records.barrier_sha256)?,
                outputs_digest: digest("outputs_digest", &records.outputs_digest)?,
                run_id: records.run_id,
            };
            DirectRunEvidence::admit_typed(&ev, &run)?;
            Ok(DirectOutcome::Pass { option: v.option })
        }
    }
}

/// The run of the `#[cfg(test)]` direct verdicts (option A).
#[cfg(test)]
pub(crate) fn test_run() -> RunBindings {
    RunBindings {
        option: crate::direct::DirectOptionLabel::A,
        plan_sha256: Sha256Hex::parse(&"a".repeat(64)).unwrap(),
        barrier_sha256: Sha256Hex::parse(&"d".repeat(64)).unwrap(),
        outputs_digest: Sha256Hex::parse(&"e".repeat(64)).unwrap(),
        run_id: "run-test".into(),
    }
}

/// A passing `gamma5-groups-gate-verdict/3` of one generated class for [`test_run`], in the shape the admission
/// reads (`DirectVerdict::admit`: the attempt, the counts without a witness, the typed C12 entry and the limits),
/// carrying `evidence` under [`DIRECT_RUN_EVIDENCE_KEY`] and the `direct_records` with the run's bindings.
#[cfg(test)]
pub(crate) fn test_direct_verdict(evidence: &DirectRunEvidence) -> Value {
    use crate::direct_admission::C12NotComputed;
    use crate::direct_verdict::{C12_CHECK, DIRECT_LIMITS};
    let run = test_run();
    let mut v = json!({
        "format": DIRECT_VERDICT_FORMAT, "verdict": "pass", "refusals_total": 0, "refusals": [], "refusals_by_name": {},
        "attempt": "1",
        "counted": {"witnesses_computed": 0, "witnesses_not_applicable": 0, "witnesses_by_outcome": {}},
        "not_computed": [{"check": C12_CHECK, "not_computed": C12NotComputed::DirectScheme.label(),
            "reason": C12NotComputed::DirectScheme.reason()}],
        "limits": DIRECT_LIMITS,
        "scheme": "bmhv_direct", "direct_option": run.option.label(),
        "plan_sha256": run.plan_sha256.as_str(), "barrier_sha256": run.barrier_sha256.as_str(),
        "outputs_digest": run.outputs_digest.as_str(), "run_id": run.run_id,
        "classes": [{"id": "B_gh_B", "status": "generated", "class_record_sha256": "b".repeat(64)}],
    });
    v[DIRECT_RECORDS_KEY] = json!({"direct_option": run.option.label(), "plan_sha256": run.plan_sha256.as_str(),
        "barrier_sha256": run.barrier_sha256.as_str(), "outputs_digest": run.outputs_digest.as_str(), "run_id": run.run_id});
    v[DIRECT_RUN_EVIDENCE_KEY] = evidence.to_json();
    v
}

/// The direct verdict through the `DirectVerdict::admit`: its typed run evidence, the anti-swap check of the direct
/// closing's validator, and the refusals by name. The refusal of a `/3` without these fields and the tagged verdict's
/// unchanged report are tested through the public API (`tests/direct_run_evidence.rs`).
#[cfg(test)]
mod direct_run_evidence_tests {
    use serde_json::{Value, json};

    use super::{
        BindingInput, Coverage, DIRECT_RECORDS_KEY, DIRECT_RUN_EVIDENCE_KEY, DIRECT_RUN_EVIDENCE_SCHEMA,
        DirectRunEvidence, GraphEligibility, Sha256Hex, VerifiedBinding, test_direct_verdict, test_run,
    };

    fn admit(v: &Value) -> Result<VerifiedBinding, String> {
        let bytes = serde_json::to_vec(v).unwrap();
        let pin = crate::certificate::sha256_hex(&bytes);
        VerifiedBinding::admit(&BindingInput { bytes: &bytes, pin: &pin }, 2)
    }

    fn evidence() -> DirectRunEvidence {
        DirectRunEvidence {
            schema: DIRECT_RUN_EVIDENCE_SCHEMA.into(),
            run: Some(test_run()),
            raw_graphs: Some(Coverage { planned: 3, covered: 3 }),
            eligibility: Some(vec![GraphEligibility {
                class: "B_gh_B".into(),
                graph: "g1".into(),
                ghost: 1,
                loops: 1,
                operators: [("S0".to_owned(), 2), ("DeltaS1".to_owned(), 1)].into(),
                breaking: 1,
                ct_singular: 0,
                vertex_loop_orders: 1,
                eligible: true,
                refusal: None,
            }]),
            ghost_one_external_space: Some("d_dimensional".into()),
            publication_manifest_sha256: Some(Sha256Hex::parse(&"c".repeat(64)).unwrap()),
            ..Default::default()
        }
    }

    #[test]
    fn a_direct_verdict_carries_its_typed_run_evidence() {
        let e = evidence();
        let v = test_direct_verdict(&e);
        let b = admit(&v).expect("a direct verdict");
        assert!(b.is_direct_verdict());
        assert_eq!(b.kind(), super::BindingKind::GateVerdictDirect);
        assert_eq!(b.run_evidence().expect("the evidence"), e);
        assert_eq!(b.direct_records(), Some(&v[DIRECT_RECORDS_KEY]));
        assert_eq!(b.report()["format"], super::DIRECT_VERDICT_FORMAT);
        // the admitted verdict carries its option, typed; the caller compares it
        assert_eq!(b.direct_option(), Some(crate::direct::DirectOptionLabel::A));
        assert_eq!(b.report()["direct_option"], "A");
        let mut c = test_direct_verdict(&DirectRunEvidence {
            run: Some(super::RunBindings { option: crate::direct::DirectOptionLabel::C, ..test_run() }),
            ..e
        });
        c["direct_option"] = json!("C");
        c[DIRECT_RECORDS_KEY]["direct_option"] = json!("C");
        assert_eq!(admit(&c).expect("an option-C verdict").direct_option(), Some(crate::direct::DirectOptionLabel::C));
    }

    /// A pass of a run under a vertex cut binds nothing alone (its class sums lack the graphs with a
    /// counterterm vertex); a stated value that is no cut is malformed, never read as uncut.
    #[test]
    fn a_verdict_with_a_vertex_cut_is_refused_alone_by_name() {
        use crate::group_plan::vertex_cut::{MAX_VERTEX_LOOP_ORDER_FIELD, VERTEX_CUT_ALONE};
        let mut v = test_direct_verdict(&evidence());
        admit(&v).expect("the same verdict without the cut");
        v[MAX_VERTEX_LOOP_ORDER_FIELD] = json!(0);
        let e = admit(&v).unwrap_err();
        assert!(e.contains(VERTEX_CUT_ALONE), "{e}");
        for bad in [Value::Null, json!(1), json!("0")] {
            v[MAX_VERTEX_LOOP_ORDER_FIELD] = bad;
            let e = admit(&v).unwrap_err();
            assert!(e.contains("VerdictMalformed: UnknownVertexCut"), "{e}");
        }
    }

    #[test]
    fn a_direct_verdict_without_its_evidence_or_passing_is_refused_by_name() {
        // the admission: a pass needs both attestations, under one name
        for key in [DIRECT_RUN_EVIDENCE_KEY, DIRECT_RECORDS_KEY] {
            let mut v = test_direct_verdict(&evidence());
            v[key] = Value::Null;
            let e = admit(&v).unwrap_err();
            assert!(e.contains(&format!("DirectAttestationMissing: a pass without {key}")), "{e}");
        }
        let mut bad = evidence().to_json();
        bad["an_unknown_field"] = json!(1);
        let mut v = test_direct_verdict(&evidence());
        v[DIRECT_RUN_EVIDENCE_KEY] = bad;
        let e = admit(&v).unwrap_err();
        assert!(e.contains("RunEvidenceMalformed: "), "{e}");
        let mut v = test_direct_verdict(&evidence());
        v[DIRECT_RUN_EVIDENCE_KEY]["publication_manifest_sha256"] = json!("not a sha256");
        let e = admit(&v).unwrap_err();
        assert!(e.contains("RunEvidenceMalformed: "), "{e}");
        // A genuine refused /3 is refused as a refused /2 is (no usable binding); its names are the keys of
        // refusals_by_name and its total refusals_total, whatever the capped refusals list holds (a name first
        // met beyond the writer's cap of 2,000 details is named)
        let mut v = test_direct_verdict(&evidence());
        v["verdict"] = json!("refused");
        v["refusals_total"] = json!(2500);
        v["refusals"] = json!([{"name": "ContractedCount"}, {"name": "ContractedCount"}]);
        v["refusals_by_name"] = json!({"ContractedCount": 2000, "LateName": 500});
        let e = admit(&v).unwrap_err();
        assert!(
            e.contains("VerdictNotPassed: the admission of the pinned direct verdict says refused (ContractedCount, LateName)"),
            "{e}"
        );
        // a pass states no refusal, by list, total or name
        for (key, x) in [("refusals_total", json!(1)), ("refusals_by_name", json!({"ContractedCount": 1}))] {
            let mut v = test_direct_verdict(&evidence());
            v[key] = x;
            let e = admit(&v).unwrap_err();
            assert!(e.contains("VerdictMalformed: a pass with"), "{e}");
        }
    }

    #[test]
    fn the_evidence_of_another_run_or_option_is_refused_the_anti_swap_check() {
        // the evidence states another run: each binding, and the option
        let other = |f: &dyn Fn(&mut super::RunBindings)| {
            let mut run = test_run();
            f(&mut run);
            let e = DirectRunEvidence { run: Some(run), ..evidence() };
            admit(&test_direct_verdict(&e)).unwrap_err()
        };
        let cases: [(&dyn Fn(&mut super::RunBindings), &str); 5] = [
            (&|r: &mut super::RunBindings| r.option = crate::direct::DirectOptionLabel::C, "option C (given A)"),
            (&|r: &mut super::RunBindings| r.plan_sha256 = Sha256Hex::parse(&"f".repeat(64)).unwrap(), "plan_sha256 "),
            (&|r: &mut super::RunBindings| r.barrier_sha256 = Sha256Hex::parse(&"f".repeat(64)).unwrap(), "barrier_sha256 "),
            (&|r: &mut super::RunBindings| r.outputs_digest = Sha256Hex::parse(&"f".repeat(64)).unwrap(), "outputs_digest "),
            (&|r: &mut super::RunBindings| r.run_id = "run-other".into(), "run_id \"run-other\" (given \"run-test\")"),
        ];
        for (f, named) in cases {
            let e = other(f);
            assert!(e.contains("RunEvidenceMismatch: direct_run_evidence is evidence of another run"), "{e}");
            assert!(e.contains(named), "{e}");
        }
        // the evidence states no run
        let e = admit(&test_direct_verdict(&DirectRunEvidence { run: None, ..evidence() })).unwrap_err();
        assert!(e.contains("RunEvidenceMalformed: direct_run_evidence.run is null"), "{e}");
        // and directly, the validator the gate calls
        let ok = DirectRunEvidence::admit(&evidence().to_json(), &test_run()).expect("the run's own evidence");
        assert_eq!(ok, evidence());
    }
}
