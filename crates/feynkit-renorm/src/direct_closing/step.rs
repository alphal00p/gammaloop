//! The order-`l` step of the direct method, its READING: steps 0 to 5.
//!
//! [`read_step`] reads and admits every input in the contract's order, each refusal by name, nothing absent taken as
//! zero, and hands the closing core (steps 6 to 16) what it read: the bound records and their run forms, the settled
//! classes, the key-text bound, the checked run evidence, the declared producer fields, the admitted lower store and
//! M13's admission. It writes no file and makes no zero decision of its own (the admission's checks 8b and 9 and M13
//! make theirs under the fields declared in step 4b). The module's lock and the certificate scope are the caller's:
//! the step takes both once, before step 0.
//!
//! The external space of a record (step 3) is read from its carrier: the class header's `external_space` (the engine
//! writes `external_space` on a `four_dimensional` record (`BmhvSchemeSettings::external_space`), the contraction tool
//! and the class records carry it). A direct record stating none refuses `ExternalSpaceUnattested` (no legacy), except
//! under `provisional` (`--provisional-direct`): a record stating none is `d_dimensional` (the engine states the space
//! only when it is `four_dimensional`) once the run's sealed `ghost_one_external_space` is read
//! ([`space_from_run_evidence`], [`LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE`]). Under a physical-only declaration a
//! GHOST-ONE record stating none keeps its refusal, `PhysicalOnlyCarrierOwed` (its carrier did not deliver the declared
//! space); a ghost-zero record is full under any declaration. The physical-only fixtures of the unit
//! tests run on the module's own carrier-free fixture reader ([`Carrier::Fixture`], tests only).
//!
//! The checks of steps 3, 4, 4b and 5 that need no file are pure functions ([`admit_forms`], [`admit_evidence`],
//! [`graph_eligibility`], [`declared_fields`], [`lower_case`]); [`read_step`] feeds them from the verified chain.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use serde_json::{Value, json};

use super::admission::{AdmittedLower, admit_lower_locked_with};
use super::compose::{RunModelAdmission, admit_run_model_locked, bind_publication};
use super::second::{self, JoinedCampaign, StepRecords};
use super::{DirectClosingError as E, Res, layer};
use crate::certificate;
use crate::direct::{self, DirectCertificate, DataForm, DirectOptionLabel, ExternalSpace};
use crate::exact::PrimeSequence;
use crate::matching::OrderContext;
use crate::mu_ladder::binding::{
    BindingInput, BindingKind, BoundRecords, DirectAttestation, DirectRunEvidence, ERASED_GROUP_DECIDERS,
    ERASURE_IDENTITY_FIELDS, ErasedGroup, GraphEligibility, ReadRefusal, Verified, VerifiedBinding,
    read_verified_typed,
};
use crate::mu_ladder::order_l::{self, LowerInput, Sampling, Settled};
use crate::order_loop::{BasesPaths, read_context_digested};
use crate::orders::{BoundSet, ClassKeyBound, KeyTextBound, MAX_DIMENSION, fit_classes};
use crate::spec::Model;

/// The inputs of the direct step: the pinned chain (the binding's bytes and pin, the plan, the model file, the
/// class records), the lower chain at `l >= 2`, and the inputs read as given and hash-recorded (the bases, the
/// component model).
pub struct DirectStepInputs<'a> {
    /// The run's model.
    pub model: &'a Model,
    /// The run's model FILE: read only after the plan, against the digest the plan states.
    pub model_file: &'a Path,
    /// The directory of the class records (`<dir>/<id>/class_record.json` of each id the binding names).
    pub classes_dir: &'a Path,
    /// The bases of the order's context.
    pub bases: BasesPaths,
    /// The directory of the bases' `manifest.json`: required for a model with a symbolic multiplicity, whose bases are
    /// admitted against it and the step's own sampling ([`order_l::admit_bases_sampling`]); not read for a numeric
    /// model.
    pub bases_dir: Option<&'a Path>,
    /// The run's `class_bases.jsonl` (step 4b: the primes its basis calls were sampled at), read against the
    /// digest the plan states (`header.class_bases_sha256`).
    pub class_bases: &'a Path,
    /// The order `l`.
    pub order: u32,
    /// The target `T`.
    pub target: u32,
    /// The run's configured direct option: the admitted verdict's must be it (`DirectBindingOptionMismatch`,
    /// checked at step 2 before the plan is read).
    pub option: DirectOptionLabel,
    /// The lower chain (`None` at `l = 1`).
    pub lower: Option<LowerInput<'a>>,
    /// The run's plan `/3` FILE: read only after the binding, against the digest the verdict states.
    pub plan_file: &'a Path,
    /// The run's row form.
    pub row_form: &'a str,
    /// The binding: the gate verdict's bytes and its pin.
    pub binding: BindingInput<'a>,
    /// The run's COMPONENT model file (M13; required at `l >= 2`): read as given, after the chain.
    pub component_model: Option<&'a Path>,
    /// The publication manifest of the consumed direct model (M13; required at `l >= 2`), bound by the verdict's
    /// `publication_manifest_sha256`.
    pub publication: Option<&'a Path>,
    /// Admit a PROVISIONAL direct run (the sets it from `--provisional-direct`): a verdict whose writer receipts
    /// the gate does not verify (`receipts` null), and erased groups the gate lists with an EMPTY deciders map,
    /// are admitted and named in the output's ONE `documented_limits` array instead of refused
    /// (`ReceiptsNotInVerdict`, `RunEvidenceMissing`). Every other check is unchanged.
    pub provisional: bool,
    /// Stop after the reading and the admissions (steps 0 to 5): no fit, no solve.
    pub admission_only: bool,
    /// The seed and the prime offset of the matching context.
    pub sampling: Sampling,
    /// The step's stage scope (`--stage-scope`; default `full`, today's step): the run's scope (its plan's, equal to
    /// its verdict's) must cover it (`StageScopeNotCovered`).
    pub stage_scope: crate::group_plan::StageScope,
    /// The retrospective path (`--model-admission`, `--model-admission-sha256`): the run model's admission record and
    /// its pin. Read only on a symbolic model at a target of at least 3 ([`crate::model_admission::rule_at`]): a
    /// RETROSPECTIVE record is required to re-close a sealed lower order (1 or 2) below the target; on the pre-use
    /// route (a symbolic order >= 3) a PRE-USE record is required, with one symbolic port (the step's, the verified
    /// plan's and the record's) and the plan's pin, the given pin and the record's sha256 one; refused wherever no
    /// record is read; checked on the model bytes the plan's digest verified, before they are decoded.
    pub model_admission: Option<super::PinnedFile<'a>>,
    /// An order computed in two campaigns ([`super::second`]): the one of the graphs whose vertices all have loop order
    /// 0, with the proof of the join. The inputs above are then the other campaign's, on the final model.
    pub joined: Option<JoinedCampaign<'a>>,
}

/// A refusal of the step, with the evidence gathered up to it (a refusal is persisted too).
#[derive(Debug)]
pub struct Refused {
    /// The refusal, by name.
    pub refusal: E,
    /// What was read and admitted before it (inputs and their sha256, counts, the solve's outcome when it ran).
    pub evidence: Value,
}

impl std::fmt::Display for Refused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.refusal)
    }
}

impl std::error::Error for Refused {}

fn at(refusal: E, evidence: &Value) -> Refused {
    Refused {
        refusal,
        evidence: evidence.clone(),
    }
}

// ------------------------------------------------------------------------------------------------- step 3: forms

/// Where a record's external space comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Carrier {
    /// The reader of the class records (every real run): the space a record states is carried end to end (the
    /// engine's `external_space`, the contracted line, the class header; lifted on `direct-ext4-carrier`). A
    /// physical-only ghost one is read through it like a full one; every guard of the forms stays
    /// (`PhysicalOnlyOnGhostZero`, `MixedExternalSpace`, `HattedInPhysicalOnly`, `ExternalSpaceUnattested`).
    Reader,
    /// The module's carrier-free fixture reader (tests only), which supplies the attestation.
    #[cfg(test)]
    Fixture,
}

impl Carrier {
    pub(super) fn as_str(self) -> &'static str {
        match self {
            Self::Reader => "the reader of the class records (the space each record states)",
            #[cfg(test)]
            Self::Fixture => "the module's carrier-free fixture reader",
        }
    }
}

/// One class record as step 3 reads it.
#[derive(Clone, Debug)]
pub(crate) struct RecordForm {
    /// The class (class leg order).
    pub(crate) class: Vec<String>,
    /// Its ghost number.
    pub(crate) ghost: i32,
    /// Its form, with the external space its carrier states ([`DataForm::space`]).
    pub(crate) form: DataForm,
    /// The hatted heads its key text holds ([`hatted_heads`]).
    pub(crate) hatted: Vec<&'static str>,
}

/// What step 3 admitted: the run's ghost-one space as its records state it (`None` when no ghost-one class has a
/// record), and the report.
#[derive(Clone, Debug)]
pub(crate) struct RunForms {
    pub(crate) ghost_one: Option<ExternalSpace>,
    pub(crate) report: Value,
}

/// The hatted heads in a class record's key text (every `keys[].by_invariant[].value`): the census rule's heads
/// ([`crate::direct_qual::HATTED_HEADS`], the ONE list), a structural check on the building-block names, no zero
/// decision (`HattedInPhysicalOnly`).
#[must_use]
pub(crate) fn hatted_heads(record: &Value) -> Vec<&'static str> {
    let mut found = BTreeSet::new();
    for k in record["keys"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
        for iv in k["by_invariant"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
            if let Some(text) = iv["value"].as_str() {
                found.extend(crate::direct_qual::HATTED_HEADS.iter().copied().filter(|h| text.contains(h)));
            }
        }
    }
    found.into_iter().collect()
}

fn named(records: &[RecordForm], pred: impl Fn(&RecordForm) -> bool) -> Vec<String> {
    records.iter().filter(|r| pred(r)).map(|r| r.class.join(" ")).collect()
}

/// Step 3's forms, in this order: every record direct (`TaggedDataInDirectStep`), of the run's option
/// (`OptionNotTheRecords`), one run across ghost numbers ([`direct::same_run`], `MixedForms`), each certificate its
/// ghost number's ([`direct::admit_certificate`]); then the external space: every record states one
/// (`ExternalSpaceUnattested`), ghost zero full (`PhysicalOnlyOnGhostZero`), ghost one one space across the RUN
/// ([`direct::same_sector`], `MixedExternalSpace`), a physical-only ghost one through either carrier, and no hatted
/// head in a physical-only record's key text (`HattedInPhysicalOnly`).
///
/// # Errors
///
/// The names above; the certificate's (`CertificateGhostMismatch`, through [`E::Layer`]).
pub(crate) fn admit_forms(records: &[RecordForm], option: DirectOptionLabel, carrier: Carrier) -> Res<RunForms> {
    let tagged = named(records, |r| !r.form.is_direct());
    if !tagged.is_empty() {
        return Err(E::TaggedDataInDirectStep(format!(
            "tagged (B*) class records in a direct step: {tagged:?} (a direct step reads {} records only; refused)",
            direct::DIRECT_KEY_FORM
        )));
    }
    let other = named(records, |r| r.form.option() != Some(option));
    if !other.is_empty() {
        return Err(E::OptionNotTheRecords(format!(
            "class records not of the run's direct option {}: {other:?} (refused)",
            option.label()
        )));
    }
    if let Some((first, rest)) = records.split_first() {
        for r in rest {
            direct::same_run(first.form, r.form)
                .map_err(|e| E::MixedForms(format!("class {}: {e}", r.class.join(" "))))?;
        }
    }
    for r in records {
        direct::admit_certificate(r.form, r.ghost).map_err(|e| layer(&format!("class {}", r.class.join(" ")), e))?;
    }
    let unattested = named(records, |r| r.form.space().is_none());
    if !unattested.is_empty() {
        return Err(E::ExternalSpaceUnattested(format!(
            "direct class records stating no {}: {unattested:?} (every direct record states its space; read through {}; refused)",
            direct::EXTERNAL_SPACE_FIELD,
            carrier.as_str()
        )));
    }
    let physical = |r: &RecordForm| r.form.space().is_some_and(ExternalSpace::is_physical_only);
    let ghost_zero = named(records, |r| r.ghost != 1 && physical(r));
    if !ghost_zero.is_empty() {
        return Err(E::PhysicalOnlyOnGhostZero(format!(
            "ghost-zero class records stating {}: {ghost_zero:?} (a ghost-zero record states the full space, else the hatted poles of deltaS^(l) are dropped; refused)",
            direct::FOUR_DIMENSIONAL
        )));
    }
    let ones: Vec<&RecordForm> = records.iter().filter(|r| r.ghost == 1).collect();
    if let Some((first, rest)) = ones.split_first() {
        for r in rest {
            direct::same_sector(first.form, r.form).map_err(|e| {
                E::MixedExternalSpace(format!(
                    "the ghost-one classes {} and {}: {e} (one space for every ghost-one record of the run; refused)",
                    first.class.join(" "),
                    r.class.join(" ")
                ))
            })?;
        }
    }
    let ghost_one = ones.first().and_then(|r| r.form.space());
    let hatted: Vec<String> = records
        .iter()
        .filter(|r| physical(r) && !r.hatted.is_empty())
        .map(|r| format!("{} ({})", r.class.join(" "), r.hatted.join(", ")))
        .collect();
    if !hatted.is_empty() {
        return Err(E::HattedInPhysicalOnly(format!(
            "physical-only class records whose key text holds a hatted head: {hatted:?} (refused)"
        )));
    }
    let report = json!({
        "records": records.len(), "option": option.label(), "carrier": carrier.as_str(),
        "ghost_zero": {"records": records.len() - ones.len(), "external_space": direct::D_DIMENSIONAL},
        "ghost_one": {"records": ones.len(), "external_space": ExternalSpace::describe(ghost_one)},
    });
    Ok(RunForms { ghost_one, report })
}

/// Option (2) of `ExternalSpaceUnattested`, under `provisional` ONLY and before [`admit_forms`]. The engine states
/// `external_space` only on a `four_dimensional` record (`BmhvSchemeSettings::external_space`; it refuses that space
/// on a ghost-zero graph of the direct method), so a direct record stating none is full space: `d_dimensional`. The
/// run's SEALED declaration (the verdict's `ghost_one_external_space`, read by `run_evidence` and
/// [`super::diagnostic::declared_space`] through the reader) is read first. Under a `d_dimensional` declaration every
/// record stating none takes it (unchanged). Under a physical-only one a ghost-zero record stating none is full (a
/// ghost-zero record is never physical-only), and a GHOST-ONE record stating none is refused: its carrier did not
/// deliver the declared space. Returns [`LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE`] when a record took `d_dimensional`.
/// Without `provisional`, or when every record states its space, nothing is read and nothing changes ([`admit_forms`]
/// refuses `ExternalSpaceUnattested` as before).
///
/// # Errors
///
/// `RunEvidenceMissing` (a missing or unreadable declaration), as at step 4; `PhysicalOnlyCarrierOwed` (a ghost-one
/// record stating no space under a physical-only declaration); `run_evidence`'s own refusal.
pub(crate) fn space_from_run_evidence(
    records: &mut [RecordForm],
    run_evidence: impl FnOnce() -> Res<DirectRunEvidence>,
    provisional: bool,
) -> Res<Option<&'static str>> {
    space_from_declaration(records, || super::diagnostic::declared_space(&run_evidence()?, None, Carrier::Reader), provisional)
}

/// [`space_from_run_evidence`] with the ghost-one space that the run declares.
///
/// # Errors
///
/// `PhysicalOnlyCarrierOwed`; those of `declared`.
pub(crate) fn space_from_declaration(
    records: &mut [RecordForm],
    declared: impl FnOnce() -> Res<ExternalSpace>,
    provisional: bool,
) -> Res<Option<&'static str>> {
    if !provisional || !records.iter().any(|r| r.form.is_direct() && r.form.space().is_none()) {
        return Ok(None);
    }
    let declared = declared()?;
    let owed = named(records, |r| r.ghost == 1 && r.form.is_direct() && r.form.space().is_none());
    if declared != ExternalSpace::DDimensional && !owed.is_empty() {
        return Err(E::PhysicalOnlyCarrierOwed(format!(
            "the run declares the ghost-one space {}; the ghost-one class records {owed:?} state no {} (a record stating \
             none is {}: the declared space was not delivered by their carrier; refused)",
            declared.as_str(),
            direct::EXTERNAL_SPACE_FIELD,
            direct::D_DIMENSIONAL
        )));
    }
    for r in records.iter_mut() {
        if let DataForm::Direct { space, .. } = &mut r.form
            && space.is_none()
        {
            *space = Some(ExternalSpace::DDimensional);
        }
    }
    Ok(Some(LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE))
}

/// The run forms of the records' headers, TYPED, before the reader binds them (no name is chosen from a text): an
/// `incomplete` constant `IncompleteConstant`, a one-chunk sum `partial` `PartialClassRecord` (through `Layer`),
/// two forms or two options in one run (`MixedKeyForms`, `DirectOptionMix` of [`direct::same_run`]) `MixedForms`.
/// A header this check cannot read (not JSON, a direct field it does not know) is left to the reader, which
/// refuses it by its own name (`Layer`).
///
/// # Errors
///
/// `IncompleteConstant`, `MixedForms`.
pub(crate) fn typed_forms(records: &[(String, String)]) -> Res<()> {
    let mut first: Option<(&str, DataForm)> = None;
    for (path, text) in records {
        let Ok(doc) = serde_json::from_str::<Value>(text) else {
            return Ok(());
        };
        let h = &doc["header"];
        let form = if h["value_form"] == direct::DIRECT_KEY_FORM {
            match direct::stamp_of(|f| h.get(f).cloned()) {
                Ok(f) => f,
                Err(e @ direct::DirectError::IncompleteConstant) => {
                    return Err(E::IncompleteConstant(format!("{path}: {e}")));
                }
                Err(e @ direct::DirectError::PartialClassRecord) => return Err(layer(path, e)),
                Err(_) => return Ok(()),
            }
        } else {
            DataForm::Tagged
        };
        match first {
            None => first = Some((path.as_str(), form)),
            Some((p0, f0)) => direct::same_run(f0, form).map_err(|e| match e {
                direct::DirectError::MixedKeyForms { .. } | direct::DirectError::DirectOptionMix { .. } => {
                    E::MixedForms(format!("{p0} and {path}: {e}"))
                }
                other => layer(path, other),
            })?,
        }
    }
    Ok(())
}

/// The run's graph list as the bound class records state it (the records the verdict binds): class id
/// (`header.class`) -> its ghost number RECOMPUTED from the model and its graph ids (`graphs[].id`). Beside it, the
/// erased groups the bound records' headers carry (`header.erased_groups`, every member's, read by
/// [`ErasedGroup::read`]), as a multiset by [`erased_key`]; the evidence's retained proofs must be exactly these
/// ([`admit_evidence_with`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct RunGraphs(pub(crate) BTreeMap<String, (u8, BTreeSet<String>)>, pub(crate) BTreeMap<String, usize>);

/// The key of an erased group in a multiset: the JSON text of [`ErasedGroup::json`].
pub(crate) fn erased_key(g: &ErasedGroup) -> String {
    g.json().to_string()
}

impl RunGraphs {
    /// Adds one bound record: its class id, its graph ids (distinct), the ghost number `ghost` the MODEL gives its
    /// class ([`crate::matching::ghost_number`]).
    ///
    /// # Errors
    ///
    /// `Layer`: a record without its class id or its `graphs` list, a graph id twice in one record, a class twice, a
    /// ghost number outside `0..=255`.
    pub(crate) fn add(&mut self, path: &str, doc: &Value, ghost: i32) -> Res<()> {
        let id = doc["header"]["class"]
            .as_str()
            .ok_or_else(|| E::Layer(format!("{path}: the record states no header.class")))?;
        let mut ids = BTreeSet::new();
        // A record without its `graphs` list is refused, never read as empty
        let graphs = doc["graphs"].as_array().ok_or_else(|| {
            E::Layer(format!("{path}: the record states no graphs list (a class of no graph states \"graphs\": []; never read as empty; refused)"))
        })?;
        for g in graphs {
            let gid = g["id"].as_str().ok_or_else(|| E::Layer(format!("{path}: a graph without its id")))?;
            if !ids.insert(gid.to_owned()) {
                return Err(E::Layer(format!("{path}: the graph {gid} twice in one record")));
            }
        }
        let ghost = u8::try_from(ghost).map_err(|e| layer(path, e))?;
        // The erased groups the record's header carries (absent: none)
        let mut erased = Vec::new();
        if let Some(list) = doc["header"].get(crate::direct_admission::ERASED_GROUPS_FIELD) {
            let list = list
                .as_array()
                .ok_or_else(|| E::Layer(format!("{path}: header.erased_groups is not a list")))?;
            for (j, entry) in list.iter().enumerate() {
                let g = ErasedGroup::read(entry, &format!("{path}: header.erased_groups[{j}]")).map_err(E::Layer)?;
                // `<graph>/<location>/...`
                if !g.group.split('/').next().is_some_and(|graph| ids.contains(graph)) {
                    return Err(E::Layer(format!("{path}: header.erased_groups[{j}]: {} is of no graph of the record", g.group)));
                }
                erased.push(erased_key(&g));
            }
        }
        if self.0.insert(id.to_owned(), (ghost, ids)).is_some() {
            return Err(E::Layer(format!("{path}: the class {id} twice among the bound records")));
        }
        for key in erased {
            *self.1.entry(key).or_default() += 1;
        }
        Ok(())
    }
}

/// The form of a class the run's plan PROVES empty: stamped by its ghost number (ghost one `complete`, every
/// other `not_requested`), its space from its ghost number and the VERIFIED run declaration (`ghost_one`,
/// step 4), never from a source's run form.
#[must_use]
pub(crate) fn proved_empty_form(option: DirectOptionLabel, ghost: i32, ghost_one: ExternalSpace) -> DataForm {
    if ghost == 1 {
        DataForm::Direct {
            option,
            constant: DirectCertificate::Complete,
            space: Some(ghost_one),
        }
    } else {
        DataForm::Direct {
            option,
            constant: DirectCertificate::NotRequested,
            space: Some(ExternalSpace::DDimensional),
        }
    }
}

// ---------------------------------------------------------------------------------------------- step 4: evidence

/// The vertex operators a graph of an order-`l` direct step may carry: `S0`, `Delta1`, and `a<j>`, `DeltaS<j>`
/// for `j < l` (`deltaS<j>` is not admitted: ordinary action poles are never loop vertices).
#[must_use]
pub fn admitted_operators(l: u32) -> BTreeSet<String> {
    let mut ops: BTreeSet<String> = ["S0", "Delta1"].into_iter().map(str::to_owned).collect();
    for j in 1..l {
        ops.insert(format!("a{j}"));
        ops.insert(format!("DeltaS{j}"));
    }
    ops
}

/// THE eligibility rule of one graph of an order-`l` direct step (`ForeignSource`): every vertex operator in
/// [`admitted_operators`]; role counts `Breaking` = the graph's ghost number and `CtSingular` = 0; the vertices'
/// loop orders plus the graph's loops = `l`; `1 <= loops <= l`.
///
/// # Errors
///
/// Why the graph is not eligible (the caller names it `ForeignSource`).
pub fn graph_eligibility(g: &GraphEligibility, l: u32) -> Result<(), String> {
    let ops = admitted_operators(l);
    let foreign: Vec<&String> = g.operators.keys().filter(|o| !ops.contains(*o)).collect();
    if !foreign.is_empty() {
        return Err(format!("operators {foreign:?} outside {ops:?}"));
    }
    if g.breaking != u32::from(g.ghost) || g.ct_singular != 0 {
        return Err(format!(
            "role counts Breaking {} (the ghost number is {}), CtSingular {} (0 required)",
            g.breaking, g.ghost, g.ct_singular
        ));
    }
    if !(1..=l).contains(&g.loops) {
        return Err(format!("{} loops outside 1..={l}", g.loops));
    }
    if g.vertex_loop_orders + g.loops != l {
        return Err(format!(
            "the vertices' loop orders {} plus the graph's loops {} are not the order {l}",
            g.vertex_loop_orders, g.loops
        ));
    }
    Ok(())
}

/// What step 4 admitted: the run's ghost-one space as the verified declaration states it, the report, and the
/// documented limits a provisional admission took (empty without `provisional`). The step output's ONE
/// `documented_limits` array starts from these; check 10 under `provisional` and a symbolic model push theirs onto
/// the same array, so the array is not empty without `provisional` on a symbolic model.
#[derive(Clone, Debug)]
pub(crate) struct Evidence {
    pub(crate) ghost_one: ExternalSpace,
    pub(crate) report: Value,
    pub(crate) limits: Vec<String>,
}

/// Check 10 under `provisional` does not ask for the writer's decision certificates.
pub const LIMIT_WRITER_CERTIFICATES_NOT_EMITTED: &str = "writer_certificates_not_emitted";
/// Check 10 under `provisional` neither requires, binds nor verifies the publication manifest.
pub const LIMIT_PUBLICATION_MANIFEST_SKIPPED: &str = "publication_manifest_skipped";
/// On a symbolic model check 9 does not run the N_g support and envelope checks.
pub const LIMIT_NG_SUPPORT_ENVELOPE: &str = "ng_support_envelope_not_checked";
/// On a symbolic model step 14 (the flavour covariance) is owed.
pub const LIMIT_FLAVOUR_COVARIANCE: &str = "flavour_covariance_owed";

/// `--provisional-direct` ([`space_from_run_evidence`]): a direct record stating no space is a full-space record and
/// takes the run's sealed `d_dimensional` declaration. The physical path is not provisional: the engine's selector
/// (`renormalize --external-space four-dimensional`, `gammalooprs` `BmhvSchemeSettings::external_space`) writes
/// `external_space` `four_dimensional` in each of its records, which is read as stated and never takes the run's
/// declaration.
pub const LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE: &str = "external_space_from_run_evidence";
/// The text of [`LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE`], in the step report beside the forms.
pub const EXTERNAL_SPACE_FROM_RUN_EVIDENCE_TEXT: &str = "a direct record stating no external_space is a full-space \
    record (the engine writes external_space four_dimensional in every record of the physical path, renormalize \
    --external-space four-dimensional, read as stated): every direct record stating none takes the run's sealed \
    ghost_one_external_space, d_dimensional only";
/// `--provisional-direct` ([`line_primes`]): a `class_bases.jsonl` line without `basis_primes` declares the
/// engine's primes of its `arithmetic` (`standard().take(8)`, a superset of the primes every basis call samples).
pub const LIMIT_BASIS_PRIMES_FROM_LINE_ARITHMETIC: &str = "basis_primes_from_line_arithmetic";
/// `--provisional-direct`: step 15 releases fitted keys without `FitVerification` records (owed) only
/// after the tagged step's guard passed at step 6 (`order_l::refuse_unverified_fits`).
pub const LIMIT_FIT_VERIFICATION_BOUNDARY_OWED: &str = "fit_verification_boundary_owed";
/// `--provisional-direct`: step 11's two obligations without a record (their emitter is owed) are set apart before
/// `certificate::verify`, listed by identity; the store is not final. Without the flag the release
/// is refused.
pub const LIMIT_RESTORING_SOLVE_RECORDS_OWED: &str = "restoring_solve_records_owed";

/// The documented limit of a provisional admission whose verdict carries no writer-receipt outcome.
pub const LIMIT_RECEIPTS_UNVERIFIED: &str = "writer receipts not verified by the gate (wiring owed)";

/// The documented limit of a provisional admission with erased groups the gate lists with an empty deciders
/// map.
pub const LIMIT_ERASED_EXACT_ONLY: &str =
    "erased on the exact reduction alone; checked by the exact comparison with the reference store";

/// The per-graph rows against the run's exact inventory (`ForeignSource`): one row per planned graph
/// (`raw_graphs.planned`), no `(class, graph)` twice, the rows' set EQUAL to the run's graph list (`bound`), each
/// row's ghost number the one the MODEL gives its class (recomputed, never the gate's), and each graph eligible by
/// [`graph_eligibility`] under that ghost number (and not refused by the gate).
///
/// # Errors
///
/// `ForeignSource`, naming every defect.
pub(crate) fn admit_inventory(graphs: &[GraphEligibility], planned: u64, bound: &RunGraphs, l: u32) -> Res<()> {
    let mut bad = Vec::new();
    if u64::try_from(graphs.len()).ok() != Some(planned) {
        bad.push(format!("{} per-graph rows for {planned} planned graphs", graphs.len()));
    }
    let mut seen: BTreeSet<(&str, &str)> = BTreeSet::new();
    let mut twice = BTreeSet::new();
    for g in graphs {
        if !seen.insert((g.class.as_str(), g.graph.as_str())) {
            twice.insert(format!("{} in class {}", g.graph, g.class));
        }
    }
    if !twice.is_empty() {
        bad.push(format!("rows stated twice: {twice:?}"));
    }
    let run: BTreeSet<(&str, &str)> = bound
        .0
        .iter()
        .flat_map(|(c, (_, gs))| gs.iter().map(move |g| (c.as_str(), g.as_str())))
        .collect();
    let omitted: Vec<String> = run.difference(&seen).map(|(c, g)| format!("{g} in class {c}")).collect();
    if !omitted.is_empty() {
        bad.push(format!("graphs of the run without a row: {omitted:?}"));
    }
    let unbound: Vec<String> = seen.difference(&run).map(|(c, g)| format!("{g} in class {c}")).collect();
    if !unbound.is_empty() {
        bad.push(format!("rows of graphs not in the run's bound records: {unbound:?}"));
    }
    for g in graphs {
        let Some((ghost, _)) = bound.0.get(&g.class) else {
            continue;
        };
        let why = if g.ghost == *ghost {
            let recomputed = GraphEligibility { ghost: *ghost, ..g.clone() };
            graph_eligibility(&recomputed, l).err().or_else(|| {
                (!g.eligible).then(|| g.refusal.clone().unwrap_or_else(|| "not eligible, by the gate".into()))
            })
        } else {
            Some(format!("the row states ghost number {}; the model gives the class {ghost}", g.ghost))
        };
        if let Some(why) = why {
            bad.push(format!("{} in class {} (ghost {ghost}): {why}", g.graph, g.class));
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(E::ForeignSource(format!(
            "the per-graph evidence is not of an order-{l} direct step over the run's exact inventory: {bad:?} (refused)"
        )))
    }
}

/// The run's flagged constants. The rule refuses a direct run with a flagged group; this ONE function admits
/// `flagged_all_resolved > 0` only if ALL hold: no constant is `unresolved`, the unresolved groups are empty, and the
/// run's erased groups hold at least one two-decider erasure and every entry with deciders names exactly
/// [`ERASED_GROUP_DECIDERS`], each `zero`, with the complete identity
/// ([`crate::mu_ladder::binding::ErasedGroup::complete_erasure`]). Everything else is refused as before
/// (`FlaggedConstant`; no erased groups at all: `RunEvidenceMissing`). The pole groups are out of its scope and keep
/// their own rule in the loop below; only an entry that is POSITIVELY an engine pole removal
/// ([`ErasedGroup::pole_removal`]) is one, every other entry (an empty decider map included) is a retained group and
/// must be a complete two-decider erasure, in both modes.
fn flagged_constants_admitted(
    flagged_all_resolved: u64,
    unresolved_constants: u64,
    unresolved_groups: &[String],
    erased: Option<&[crate::mu_ladder::binding::ErasedGroup]>,
) -> Res<()> {
    if unresolved_constants > 0 || !unresolved_groups.is_empty() {
        return Err(E::FlaggedConstant(format!(
            "the run has {unresolved_constants} constant(s) with an unresolved flagged group ({unresolved_groups:?}): \
             refused until both deciders resolve every group (refused)"
        )));
    }
    if flagged_all_resolved == 0 {
        return Ok(());
    }
    let erased = erased.ok_or_else(|| missing("erased (0, 0) groups"))?;
    let mut two_decider = 0usize;
    // EVERY entry that is not positively an engine pole removal is a retained group, whose erasure needs both
    // deciders (an unknown entry with an empty map is refused here, in both modes)
    for g in erased.iter().filter(|g| g.pole_removal().is_err()) {
        g.complete_erasure().map_err(|e| {
            E::FlaggedConstant(format!(
                "{flagged_all_resolved} constant(s) say flagged_all_resolved, but {e} (an erasure needs both named \
                 deciders' zero with the complete identity; refused)"
            ))
        })?;
        two_decider += 1;
    }
    if two_decider == 0 {
        return Err(E::FlaggedConstant(format!(
            "{flagged_all_resolved} constant(s) say flagged_all_resolved, but the run's erased groups hold no \
             two-decider erasure (refused)"
        )));
    }
    Ok(())
}

fn missing(what: &str) -> E {
    E::RunEvidenceMissing(format!(
        "the verdict's direct_run_evidence carries no {what} (missing evidence is refused even where a count would be zero; refused)"
    ))
}

/// Step 4: the run evidence of the verdict, for the run's exact inventory, in the contract's order: raw-graph
/// coverage (every planned graph covered) and coloured-element coverage, the per-category constant counts, the
/// unresolved groups (any one: `FlaggedConstant`), both deciders' outcomes of every erased `(0, 0)` group (missing:
/// `RunEvidenceMissing`; an erasure on one decider: `OneDeciderErasure`), the writer-receipt outcome over engine,
/// chunk sums and class sums (`ReceiptsNotInVerdict`), option C's counters on option C, the attestation of the direct
/// records (`attestation`, the verdict key `direct_records`, TYPED by [`DirectAttestation`] and of the evidence's run
/// and the run's option), the run-level ghost-one declaration (equal to step 3's ghost-one records, else
/// `MixedExternalSpace`; physical-only through either carrier), and the per-graph rows against the run's inventory
/// ([`admit_inventory`], `ForeignSource`). C1 (the locality flags, made by the engine) is read here: every line
/// clean, none unclean, none not measured, by value.
///
/// # Errors
///
/// The names above.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn admit_evidence(
    ev: &DirectRunEvidence,
    attestation: Option<&Value>,
    option: DirectOptionLabel,
    l: u32,
    records_ghost_one: Option<ExternalSpace>,
    carrier: Carrier,
    bound: &RunGraphs,
) -> Res<Evidence> {
    admit_evidence_with(ev, attestation, option, l, records_ghost_one, carrier, bound, false)
}

/// [`admit_evidence`] with the step-4c `provisional`: with it, a missing writer-receipt outcome becomes
/// [`LIMIT_RECEIPTS_UNVERIFIED`] and the erased groups that are POSITIVELY engine pole removals
/// ([`ErasedGroup::pole_removal`]) become [`LIMIT_ERASED_EXACT_ONLY`]; a receipt outcome that is present and not
/// all true, and any other erased group (an empty decider map included) naming deciders other than exactly the
/// two, are refused as without it. In both modes the retained proofs must be exactly the erased groups of the
/// bound class records' headers ([`RunGraphs`], `ForeignSource`).
///
/// # Errors
///
/// The names of [`admit_evidence`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn admit_evidence_with(
    ev: &DirectRunEvidence,
    attestation: Option<&Value>,
    option: DirectOptionLabel,
    l: u32,
    records_ghost_one: Option<ExternalSpace>,
    carrier: Carrier,
    bound: &RunGraphs,
    provisional: bool,
) -> Res<Evidence> {
    let mut limits: Vec<String> = Vec::new();
    let raw = ev.raw_graphs.as_ref().ok_or_else(|| missing("raw graph coverage"))?;
    if raw.covered != raw.planned {
        return Err(E::RunEvidenceMissing(format!(
            "the raw graph coverage is {} of {} planned graphs: the evidence is not of the run's exact inventory (refused)",
            raw.covered, raw.planned
        )));
    }
    let coloured = ev.coloured_elements.as_ref().ok_or_else(|| missing("coloured-element coverage"))?;
    // C1, made by the engine (the locality flags): read by value, never "the lines are counted"
    if coloured.unclean != 0 || coloured.not_measured != 0 || coloured.clean != coloured.lines {
        return Err(E::RunEvidenceMissing(format!(
            "the coloured elements (C1, the engine's locality flags) are {} clean, {} unclean, {} not measured of {} lines: C1 needs every line clean, by value (refused)",
            coloured.clean, coloured.unclean, coloured.not_measured, coloured.lines
        )));
    }
    let constants = ev.constants.as_ref().ok_or_else(|| missing("per-category constant counts"))?;
    let unresolved = ev.unresolved_groups.as_ref().ok_or_else(|| missing("unresolved groups"))?;
    if !unresolved.is_empty() {
        return Err(E::FlaggedConstant(format!(
            "unresolved flagged constant groups: {unresolved:?} (refused until both deciders resolve them)"
        )));
    }
    // The lift of the flagged-group rule for retained (0, 0) groups erased by both deciders;
    // everything else stays refused
    flagged_constants_admitted(
        constants.flagged_all_resolved,
        constants.unresolved,
        unresolved,
        ev.erased_groups.as_deref(),
    )?;
    let erased = ev.erased_groups.as_ref().ok_or_else(|| missing("erased (0, 0) groups"))?;
    // The documented limit covers ONLY the positively identified engine pole removals
    // ([`ErasedGroup::pole_removal`]); every other entry, an empty map included, is checked below in both modes
    let exact_only = erased.iter().filter(|g| g.pole_removal().is_ok()).count();
    if provisional && exact_only > 0 {
        limits.push(LIMIT_ERASED_EXACT_ONLY.to_string());
    }
    for g in erased.iter().filter(|g| !(provisional && g.pole_removal().is_ok())) {
        let named: BTreeSet<&str> = g.deciders.keys().map(String::as_str).collect();
        if named != ERASED_GROUP_DECIDERS.into_iter().collect::<BTreeSet<&str>>() {
            return Err(E::RunEvidenceMissing(format!(
                "the erased group {} states the outcomes of the decider(s) {:?}; exactly the two named deciders {ERASED_GROUP_DECIDERS:?} are required (refused)",
                g.group, g.deciders
            )));
        }
        let not_zero: Vec<String> = g
            .deciders
            .iter()
            .filter(|(_, o)| o.as_str() != "zero")
            .map(|(d, o)| format!("{d}: {o}"))
            .collect();
        if !not_zero.is_empty() {
            return Err(E::OneDeciderErasure(format!(
                "the group {} is erased though {not_zero:?} (an erasure needs both deciders' zero; refused)",
                g.group
            )));
        }
        // An entry with deciders carries the complete identity of its erasure (the engine's and the contraction
        // tool's full commits, the second decider's and the side file's sha256) and its terms' sha256; the binding's
        // reader refuses an entry without them, a typed entry is checked here
        if !g.carries_identity() {
            return Err(E::RunEvidenceMissing(format!(
                "the erased group {} has no complete identity (terms_sha256 {:?}, identity {:?}; required: \
                 {ERASURE_IDENTITY_FIELDS:?}, two full commits and two sha256) (refused)",
                g.group, g.terms_sha256, g.identity
            )));
        }
    }
    // The retained proofs (every entry that is no pole removal) are, as a multiset, EXACTLY the erased groups the bound
    // class records' headers carry; a proof missing from the evidence, or one that no bound record carries, is refused
    let mut proofs: BTreeMap<String, usize> = BTreeMap::new();
    for g in erased.iter().filter(|g| g.pole_removal().is_err()) {
        *proofs.entry(erased_key(g)).or_default() += 1;
    }
    if proofs != bound.1 {
        let count = |m: &BTreeMap<String, usize>, k: &String| m.get(k).copied().unwrap_or(0);
        let differ: Vec<String> = proofs
            .keys()
            .chain(bound.1.keys())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .filter(|k| count(&proofs, *k) != count(&bound.1, *k))
            .take(3)
            .map(|k| format!("{k} (evidence {}, bound headers {})", count(&proofs, k), count(&bound.1, k)))
            .collect();
        return Err(E::ForeignSource(format!(
            "the evidence's retained erasures are not the erased groups of the bound class records' headers: \
             {differ:?} (refused)"
        )));
    }
    let receipts = match ev.receipts.as_ref() {
        Some(r) => Some(r),
        None if provisional => {
            limits.push(LIMIT_RECEIPTS_UNVERIFIED.to_string());
            None
        }
        None => {
            return Err(E::ReceiptsNotInVerdict(
                "the verdict's direct_run_evidence carries no writer-receipt outcome (refused)".into(),
            ));
        }
    };
    if let Some(receipts) = receipts
        && !(receipts.passed && receipts.engine && receipts.chunk_sums && receipts.class_sums)
    {
        return Err(E::ReceiptsNotInVerdict(format!(
            "the writer-receipt outcome (report {}) is passed {}, engine {}, chunk sums {}, class sums {}: all four required (refused)",
            receipts.report_sha256, receipts.passed, receipts.engine, receipts.chunk_sums, receipts.class_sums
        )));
    }
    if option == DirectOptionLabel::C && ev.option_c.is_none() {
        return Err(missing("option C counters (the run is of option C)"));
    }
    let attested = attestation
        .filter(|v| !v.is_null())
        .ok_or_else(|| missing("the direct records' attestation (the verdict key direct_records)"))?;
    let attested = DirectAttestation::from_json(attested).map_err(|e| {
        E::RunEvidenceMissing(format!("the direct records' attestation is not of its schema: {e} (refused)"))
    })?;
    if attested.run.option != option {
        return Err(E::RunEvidenceMissing(format!(
            "the direct records' attestation is of direct option {}; the run's is {} (refused)",
            attested.run.option.label(),
            option.label()
        )));
    }
    let of_run = ev.run.as_ref().ok_or_else(|| missing("run it is of (the key run)"))?;
    let differ = attested.run.differences(of_run);
    if !differ.is_empty() {
        return Err(E::RunEvidenceMissing(format!(
            "the direct records' attestation is of another run than the evidence: {differ:?} (refused)"
        )));
    }
    let declared = super::diagnostic::declared_space(ev, records_ghost_one, carrier)?;
    let graphs = ev.eligibility.as_ref().ok_or_else(|| missing("per-graph eligibility"))?;
    admit_inventory(graphs, raw.planned, bound, l)?;
    let mut report = json!({
        "raw_graphs": {"planned": raw.planned, "covered": raw.covered},
        "coloured_elements": {"lines": coloured.lines, "clean": coloured.clean, "unclean": coloured.unclean, "not_measured": coloured.not_measured},
        "constants": {"no_flagged_group": constants.no_flagged_group, "flagged_all_resolved": constants.flagged_all_resolved, "unresolved": constants.unresolved},
        "unresolved_groups": 0, "erased_groups": erased.len(), "erased_groups_exact_only": exact_only,
        "receipts": receipts.map(|r| json!({"report_sha256": r.report_sha256, "passed": true})),
        "option_c": ev.option_c.as_ref().map(|c| json!({"fallbacks": c.fallbacks, "root_channels": c.root_channels,
            "scalar_order_max": c.scalar_order_max, "root_scalar_order_max": c.root_scalar_order_max,
            "master_order_max": c.master_order_max, "master_depth_max": c.master_depth_max})),
        "direct_records": {"attested_by": "the gate verdict (its key direct_records)", "run_id": attested.run.run_id,
            "plan_sha256": attested.run.plan_sha256.as_str(), "outputs_digest": attested.run.outputs_digest.as_str()},
        "ghost_one_external_space": declared.as_str(),
        "graphs_eligible": graphs.len(),
    });
    // A run whose records were replayed from an admitted seed says so in the step report, as its evidence states it
    // (absent otherwise: the report as before)
    if let Some(replayed) = &ev.replayed_from {
        report["records_replayed_from"] = json!(replayed.statement());
    }
    Ok(Evidence {
        ghost_one: declared,
        report,
        limits,
    })
}

/// Step 4 ALONE on a verdict's `direct_run_evidence` JSON, as the step reads it (the gate's test shows that what the
/// gate writes is admitted; the may call it). It runs [`DirectRunEvidence::from_json`], then `admit_evidence_with`
/// through the reader carrier. `graphs` is the run's graph list (class id -> the ghost number the model gives the
/// class, and its graph ids), as the bound class records give it; `header_erased` the erased groups their headers
/// carry (every record's `header.erased_groups`, in any order), which the evidence's retained proofs must be exactly.
/// Returns the documented limits of the admission (empty without `provisional`).
///
/// # Errors
///
/// The refusals of step 4 by name; evidence that does not read is `RunEvidenceMissing`; a `header_erased` entry that
/// does not read is `Layer`.
pub fn admit_run_evidence(
    evidence: &Value,
    attestation: Option<&Value>,
    option: DirectOptionLabel,
    l: u32,
    records_ghost_one: Option<ExternalSpace>,
    graphs: BTreeMap<String, (u8, BTreeSet<String>)>,
    header_erased: &[Value],
    provisional: bool,
) -> Result<Vec<String>, E> {
    let ev = DirectRunEvidence::from_json(evidence).map_err(E::RunEvidenceMissing)?;
    let mut erased = BTreeMap::new();
    for (j, entry) in header_erased.iter().enumerate() {
        let g = ErasedGroup::read(entry, &format!("header_erased[{j}]")).map_err(E::Layer)?;
        *erased.entry(erased_key(&g)).or_default() += 1;
    }
    let bound = RunGraphs(graphs, erased);
    admit_evidence_with(&ev, attestation, option, l, records_ghost_one, Carrier::Reader, &bound, provisional)
        .map(|e| e.limits)
}

// ------------------------------------------------------------------------------------ step 4b: the producer fields

/// The context primes the step declares: [`OrderContext::prime`] `0..STEP_CONTEXT_PRIMES` (the fits' and the
/// solve's primes, the bound of `SYMBOLIC_STEP_PRIMES`).
pub(crate) const STEP_CONTEXT_PRIMES: usize = 8;

/// The engine primes a class record declares: its `header.arithmetic` is compared EXACTLY with the engine's own
/// declaration ([`crate::networks::formats::arithmetic_json`]: the arithmetic text and the TYPED `max_primes`;
/// the networks format's reader compares the same), never searched; the primes are then the first `max_primes`
/// of `exact::PrimeSequence::standard`, typed. `None`: not the engine's declaration.
fn declared_engine_primes(arithmetic: &Value) -> Option<Vec<u64>> {
    if *arithmetic != crate::networks::formats::arithmetic_json() {
        return None;
    }
    let n = usize::try_from(arithmetic["max_primes"].as_u64()?).ok()?;
    Some(PrimeSequence::standard().take(n).map(|p| p.p()).collect())
}

/// The primes one `class_bases.jsonl` line declares (step 4b): the union of its
/// [`crate::networks::formats::CLASS_LINE_PRIMES_KEY`] calls' primes (`None`: the line does not state them). Under
/// `provisional` ONLY, a line without them declares the engine's primes of its `arithmetic`
/// ([`declared_engine_primes`]: every basis call samples inside `standard().take(8)`, so this is a superset), with
/// [`LIMIT_BASIS_PRIMES_FROM_LINE_ARITHMETIC`]; an `arithmetic` that is not the engine's declaration declares nothing
/// (`None`, refused by [`declared_fields`] as without the flag).
pub(crate) fn line_primes(v: &Value, provisional: bool) -> (Option<Vec<u64>>, Option<&'static str>) {
    use crate::networks::formats::CLASS_LINE_PRIMES_KEY;
    match v.get(CLASS_LINE_PRIMES_KEY) {
        Some(calls) => {
            let mut p: Vec<u64> = calls
                .as_array()
                .into_iter()
                .flatten()
                .flat_map(|c| c["primes"].as_array().into_iter().flatten().filter_map(Value::as_u64))
                .collect();
            p.sort_unstable();
            p.dedup();
            (Some(p), None)
        }
        None if provisional => match declared_engine_primes(&v["arithmetic"]) {
            Some(p) => (Some(p), Some(LIMIT_BASIS_PRIMES_FROM_LINE_ARITHMETIC)),
            None => (None, None),
        },
        None => (None, None),
    }
}

/// The class id -> the primes its basis calls were sampled at, of the run's `class_bases.jsonl` (step 4b): every
/// line read by the strict reader ([`crate::networks::formats::ClassBasisLine::read`]), its primes by [`line_primes`]
/// (under `provisional`, with [`LIMIT_BASIS_PRIMES_FROM_LINE_ARITHMETIC`] when a line took the engine's).
///
/// # Errors
///
/// `ProducerFieldsMissing`: a line that cannot be read, or a class twice (the primes cannot be declared).
pub(crate) fn class_bases_primes_with(
    text: &str,
    provisional: bool,
) -> Res<(BTreeMap<String, Option<Vec<u64>>>, Option<&'static str>)> {
    use crate::networks::formats::ClassBasisLine;
    let unread = |n: usize, e: String| {
        E::ProducerFieldsMissing(format!(
            "class_bases.jsonl line {}: {e} (the primes its basis calls were sampled at cannot be declared; refused)",
            n + 1
        ))
    };
    let mut out = BTreeMap::new();
    let mut limit = None;
    for (n, line) in text.lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
        let v: Value = serde_json::from_str(line).map_err(|e| unread(n, e.to_string()))?;
        let read = ClassBasisLine::read(&v).map_err(|e| unread(n, e.to_string()))?;
        let (primes, from_arithmetic) = line_primes(&v, provisional);
        limit = limit.or(from_arithmetic);
        if out.insert(read.class.clone(), primes).is_some() {
            return Err(unread(n, format!("the class {} twice", read.class)));
        }
    }
    Ok((out, limit))
}

/// [`class_bases_primes_with`] without `provisional` (the unit tests' reader).
#[cfg(test)]
pub(crate) fn class_bases_primes(text: &str) -> Res<BTreeMap<String, Option<Vec<u64>>>> {
    class_bases_primes_with(text, false).map(|(bases, _)| bases)
}

/// [`read_class_bases_with`] without `provisional` (the unit tests' reader).
#[cfg(test)]
pub(crate) fn read_class_bases(path: &Path, stated: Option<&str>) -> Res<BTreeMap<String, Option<Vec<u64>>>> {
    read_class_bases_with(path, stated, false).map(|(bases, _)| bases)
}

/// The run's `class_bases.jsonl`, read against the digest the PLAN states (`header.class_bases_sha256`), then
/// [`class_bases_primes_with`].
///
/// # Errors
///
/// `ProducerFieldsMissing`: the plan states no digest, the file cannot be read or is not the plan's, a line cannot
/// be read.
pub(crate) fn read_class_bases_with(
    path: &Path,
    stated: Option<&str>,
    provisional: bool,
) -> Res<(BTreeMap<String, Option<Vec<u64>>>, Option<&'static str>)> {
    let stated = stated.ok_or_else(|| {
        E::ProducerFieldsMissing(format!(
            "the plan states no class_bases_sha256: the class bases {} cannot be verified, so the primes their basis calls were sampled at cannot be declared (refused)",
            path.display()
        ))
    })?;
    let names = Verified {
        missing: "ProducerFieldsMissing",
        mismatch: "ProducerFieldsMissing",
        what: "the class bases",
        stated_by: "the plan (header.class_bases_sha256)",
    };
    let bytes = read_verified_typed(path, stated, &names).map_err(|r| match r {
        ReadRefusal::Missing { detail } | ReadRefusal::Mismatch { detail } => E::ProducerFieldsMissing(detail),
    })?;
    let text = String::from_utf8(bytes).map_err(|e| {
        E::ProducerFieldsMissing(format!("the class bases {}: {e} (refused)", path.display()))
    })?;
    class_bases_primes_with(&text, provisional)
}

/// Step 4b: the step's OWN producing primes, the fits' context primes (`context`), the ENGINE's per-projection primes
/// as every record states them (`header.arithmetic`, exactly the engine's declaration: [`declared_engine_primes`]) and
/// the primes the run's `class_bases.jsonl` was sampled at for each record's class (`bases`, of
/// [`read_class_bases_with`]); the lower producer's fields are added by the admission after its checks 0-8.
///
/// # Errors
///
/// `ProducerFieldsMissing`: a record whose `header.arithmetic` is not the engine's declaration, or whose class's basis
/// line does not state its primes.
pub(crate) fn declared_fields(
    context: &[u64],
    records: &[(String, String)],
    bases: &BTreeMap<String, Option<Vec<u64>>>,
) -> Res<(Vec<u64>, Value)> {
    let mut engine: Vec<u64> = Vec::new();
    let mut sampled: BTreeSet<u64> = BTreeSet::new();
    for (path, text) in records {
        let doc: Value = serde_json::from_str(text).map_err(|e| layer(path, e))?;
        let id = doc["header"]["class"].as_str().unwrap_or("?");
        match bases.get(id) {
            Some(Some(p)) => sampled.extend(p),
            Some(None) => {
                return Err(E::ProducerFieldsMissing(format!(
                    "{path}: the class bases line of {id} does not state the primes its basis calls were sampled at ({}; refused)",
                    crate::networks::formats::CLASS_LINE_PRIMES_KEY
                )));
            }
            None => {
                return Err(E::ProducerFieldsMissing(format!(
                    "{path}: the run's class bases have no line of {id} (the primes of its basis cannot be declared; refused)"
                )));
            }
        }
        let primes = declared_engine_primes(&doc["header"]["arithmetic"]).ok_or_else(|| {
            E::ProducerFieldsMissing(format!(
                "{path}: the class record's header.arithmetic is not the engine's declaration (networks::formats::arithmetic_json: its text and max_primes, compared exactly; refused)"
            ))
        })?;
        // every record's declaration is the engine's one (compared exactly): the same list
        engine = primes;
    }
    let max = engine.len();
    let mut fields: Vec<u64> = context.iter().chain(&engine).chain(&sampled).copied().collect();
    fields.sort_unstable();
    fields.dedup();
    let report = json!({"context": context, "engine": {"max_primes": max, "primes": engine},
        "class_bases": {"primes": sampled}, "declared": fields});
    Ok((fields, report))
}

// ----------------------------------------------------------------------------------------- step 5: the lower store

/// Step 5's case: `(l = 1, lower given)` `LowerAtOrderOne`; `(l >= 2, none)` `NoLowerStore`; else the lower chain to
/// admit (`None` at `l = 1`). Structural: it fires before any producer-field refusal (step 4b (b)).
///
/// # Errors
///
/// `LowerAtOrderOne`, `NoLowerStore`.
pub(crate) fn lower_case<'i, 'a>(l: u32, lower: Option<&'i LowerInput<'a>>) -> Res<Option<&'i LowerInput<'a>>> {
    match (l, lower) {
        (1, None) => Ok(None),
        (1, Some(_)) => Err(lower_at_order_one()),
        (_, None) => Err(E::NoLowerStore(format!(
            "order {l} needs the direct store of the orders below and its producer's report (refused)"
        ))),
        (_, Some(li)) => Ok(Some(li)),
    }
}

fn lower_at_order_one() -> E {
    E::LowerAtOrderOne("the store of the orders below 1 is empty; none is read (refused)".into())
}

/// Step 5's structural case for a caller that reads the lower chain's options at EVERY order (the CLI): any of them
/// given at `l = 1` refuses `LowerAtOrderOne`, with its evidence, before anything is read.
///
/// # Errors
///
/// `LowerAtOrderOne`.
pub fn lower_options_at(l: u32, target: u32, given: bool) -> Result<(), Refused> {
    if l == 1 && given {
        let ev = json!({"order": l, "target": target, "producer": super::PRODUCER, "lower_options_given": true});
        return Err(at(lower_at_order_one(), &ev));
    }
    Ok(())
}

/// The run's binding FILE of a direct step (the CLI's `--verdict`), read BY NAME: a file that cannot be
/// read refuses `BindingUnreadable` with its evidence, never a bare error. Its bytes are admitted, with their pin,
/// by the step (step 2).
///
/// # Errors
///
/// `BindingUnreadable`.
pub fn read_direct_binding(path: &Path, l: u32, target: u32) -> Result<Vec<u8>, Refused> {
    crate::mu_ladder::binding::read_binding_file(path).map_err(|r| {
        let ev = json!({"order": l, "target": target, "producer": super::PRODUCER,
            "binding": {"path": path.display().to_string()}});
        at(E::Binding(r), &ev)
    })
}

// --------------------------------------------------------------------------------------------------- the reading

/// The class records of one campaign, verified, bound and with the form each has (step 3).
pub(super) struct RunRecords<'m> {
    /// (path, text) in the order of the ids.
    pub(super) records: Vec<(String, String)>,
    pub(super) bound: BoundRecords<'m>,
    pub(super) forms: Vec<RecordForm>,
    pub(super) graphs: RunGraphs,
    /// How many of them have a key.
    pub(super) nontrivial: usize,
}

/// Step 3's reading: the records the binding names, verified, bound to it, admitted for the solve.
pub(super) fn read_run_records<'m>(
    inp: &DirectStepInputs<'m>,
    binding: &VerifiedBinding,
    model_text: &str,
    classes_dir: &Path,
) -> Res<RunRecords<'m>> {
    let model = inp.model;
    let records = binding.read_records(classes_dir, None).map_err(E::Layer)?;
    typed_forms(&records)?;
    let bound = binding.bind_records(model, model_text, &records).map_err(E::Layer)?;
    let mut forms = Vec::with_capacity(records.len());
    let mut graphs = RunGraphs::default();
    let mut nontrivial = 0usize;
    for ((path, text), class) in records.iter().zip(bound.classes_in_given_order()) {
        let h = bound.header(class).ok_or_else(|| E::Layer(format!("{path}: the reader kept no header")))?;
        crate::forest_keys::class_records::solve_admission(h, inp.order, inp.row_form)
            .map_err(|e| E::Layer(format!("{path}: {e}")))?;
        let doc: Value = serde_json::from_str(text).map_err(|e| layer(path, e))?;
        if doc["keys"].as_array().is_some_and(|k| !k.is_empty()) {
            nontrivial += 1;
        }
        let ghost = crate::matching::ghost_number(model, class).map_err(|e| layer(path, e))?;
        graphs.add(path, &doc, ghost)?;
        forms.push(RecordForm {
            class: class.clone(),
            ghost,
            form: h.form(),
            hatted: hatted_heads(&doc),
        });
    }
    Ok(RunRecords { records, bound, forms, graphs, nontrivial })
}

/// Step 2 after the binding's admission, before the plan is read: a passing direct gate verdict of the run's option.
///
/// # Errors
///
/// `DirectBindingNotGateVerdict`, `DirectBindingOptionMismatch`.
pub(super) fn direct_binding(binding: &VerifiedBinding, option: DirectOptionLabel) -> Res<()> {
    if binding.kind() != BindingKind::GateVerdictDirect {
        return Err(E::DirectBindingNotGateVerdict(format!(
            "the binding is a {}; the direct step takes only a PASSING direct gate verdict ({}), checked before the plan is read (refused)",
            binding.kind().as_str(),
            crate::mu_ladder::binding::DIRECT_VERDICT_FORMAT
        )));
    }
    match binding.direct_option() {
        Some(o) if o == option => Ok(()),
        got => Err(E::DirectBindingOptionMismatch(format!(
            "the admitted verdict is of direct option {}; the run is configured with {} (refused)",
            got.map_or("none", DirectOptionLabel::label),
            option.label()
        ))),
    }
}

/// What steps 0 to 5 read and admitted (the closing core's input).
pub(crate) struct Read<'m> {
    pub(crate) binding: VerifiedBinding,
    pub(crate) ctx: OrderContext<'m>,
    pub(crate) bound: StepRecords<'m>,
    pub(crate) settled: Settled,
    pub(crate) key_text: KeyTextBound,
    pub(crate) evidence: Evidence,
    pub(crate) fields: Vec<u64>,
    pub(crate) lower: Option<AdmittedLower>,
    pub(crate) run_model: Option<RunModelAdmission>,
    /// The step's stage scope on the run's plan.
    pub(crate) scope: super::scope::StepScope,
    /// What was read and admitted (the report's head; a refusal's evidence).
    pub(crate) report: Value,
}

/// The binding layer's refusal of a run evidence: `RunEvidenceMissing` (an unreadable evidence is missing evidence,
/// as in [`bind_publication`]).
pub(super) fn evidence_refusal(e: String) -> E {
    E::RunEvidenceMissing(format!("the verdict's direct run evidence: {e} (refused)"))
}

/// The limits the reading adds to the admission's: check 10 run under `provisional`
/// ([`LIMIT_WRITER_CERTIFICATES_NOT_EMITTED`], [`LIMIT_PUBLICATION_MANIFEST_SKIPPED`]), then a symbolic model's, with
/// or without `provisional` ([`LIMIT_NG_SUPPORT_ENVELOPE`], [`LIMIT_FLAVOUR_COVARIANCE`]).
pub(crate) fn step_limits(provisional_m13: bool, symbolic: bool) -> Vec<&'static str> {
    let mut out = Vec::new();
    if provisional_m13 {
        out.extend([LIMIT_WRITER_CERTIFICATES_NOT_EMITTED, LIMIT_PUBLICATION_MANIFEST_SKIPPED]);
    }
    if symbolic {
        out.extend([LIMIT_NG_SUPPORT_ENVELOPE, LIMIT_FLAVOUR_COVARIANCE]);
    }
    out
}

/// Pushes `limits` onto the step output's ONE `documented_limits` array (assigned once at step 4: never
/// re-assigned; the closing's step 15 pushes its `--provisional-direct` limits onto it too).
pub(crate) fn push_limits(ev: &mut Value, limits: &[&str]) {
    if let Some(a) = ev["documented_limits"].as_array_mut() {
        a.extend(limits.iter().map(|l| json!(l)));
    }
}

/// [`push_limits`] of the limits the array does not have yet (the second campaign's beside the main one's).
pub(super) fn push_new_limits(ev: &mut Value, limits: &[String]) {
    if let Some(a) = ev["documented_limits"].as_array_mut() {
        for l in limits.iter().map(|l| json!(l)) {
            if !a.contains(&l) {
                a.push(l);
            }
        }
    }
}

/// (B), the run model's admission record under the step's target rule ([`crate::model_admission::rule_at`]; the
/// retrospective path and the pre-use arm), checked on `model_text`, the model bytes the plan's digest verified,
/// against the step's own port model (`inp.model`, built by `classes::step_model`) and order and what the verified
/// plan states (`plan`: its sha256, its port model and the pre-use pin it names). `None`: no record is read (a
/// numeric model, or a target below
/// 3) and the output gains no key. A record given where none is read is refused by the rule before a byte of it is
/// read. The step's own M13-ng admission (check 10, `admit_run_model_locked`) is unchanged and reads no record: an
/// admitted pre-use record's unbound pre-launch evidence never stands for it.
fn model_admission_record(
    inp: &DirectStepInputs<'_>,
    model_text: &str,
    plan: &crate::model_admission::StepPlan<'_>,
) -> Res<Option<Value>> {
    use crate::model_admission as ma;
    let rule = ma::rule_at(super::is_symbolic(inp.model), inp.order, inp.target);
    let bytes = match (&inp.model_admission, rule) {
        (Some(f), ma::Rule::Retrospective | ma::Rule::PreUseOwed) => std::fs::read(f.path).map_err(|e| {
            E::ModelAdmissionRecord(format!("{}: {}: {e} (refused)", ma::RECORD_UNREADABLE, f.path.display()))
        })?,
        // refused (or not read) by the rule below, before the file is opened
        _ => Vec::new(),
    };
    let given = inp.model_admission.as_ref().map(|f| (bytes.as_slice(), f.pin));
    ma::admit_at(rule, given, model_text.as_bytes(), inp.model.name(), inp.order, plan)
        .map(|a| a.map(|a| a.report))
        .map_err(|r| E::ModelAdmissionRecord(r.to_string()))
}

/// Steps 0 to 5 of the direct step, under the caller's lock and certificate scope.
///
/// # Errors
///
/// Every refusal of steps 0 to 5 by name, with the evidence gathered up to it.
#[allow(clippy::too_many_lines)]
pub(crate) fn read_step<'m>(inp: &DirectStepInputs<'m>) -> Result<Read<'m>, Refused> {
    let (model, l, t, option) = (inp.model, inp.order, inp.target, inp.option);
    let mut ev = json!({"order": l, "target": t, "option": option.label(), "producer": super::PRODUCER});
    // 0. the order, before anything is read (an order >= 3 is read and admitted: its closing is refused after the
    // reading, `closing::tree_terms_reviewed`)
    if !(1..=t).contains(&l) {
        return Err(at(
            E::OrderOutsideTarget(format!("order {l} outside 1..={t} (nothing read; refused)")),
            &ev,
        ));
    }
    // 1. certificates on (the caller's scope); no list of an earlier step survives: a record made before step 4b
    // carries none and is refused at the gate
    certificate::set_producer_fields(&[]);
    // 2. the binding, then AT ONCE its kind and option, before the plan is read
    let cut = second::main_cut(inp);
    let binding = VerifiedBinding::admit_typed_cut(&inp.binding, l, cut).map_err(|r| at(E::Binding(r), &ev))?;
    ev["binding"] = json!({"kind": binding.kind().as_str(), "pin": inp.binding.pin});
    direct_binding(&binding, option).map_err(|e| at(e, &ev))?;
    let order_l::Chain {
        binding,
        plan,
        plan_sha256,
        model_text,
        mut inputs,
    } = order_l::read_chain_admitted(binding, inp.plan_file, inp.model_file, l).map_err(|e| at(E::Layer(e), &ev))?;
    // The model's admission record (retrospective or pre-use), on the bytes the plan's digest verified, before any
    // reader decodes them, against what the verified plan states; a key only where a record is read (a symbolic model
    // at a target of at least 3)
    let stated = crate::model_admission::StepPlan {
        sha256: &plan_sha256,
        port_model: &plan.header.port_model,
        model_admission_sha256: plan.header.model_admission_sha256.as_deref(),
    };
    if let Some(r) = model_admission_record(inp, &model_text, &stated).map_err(|e| at(e, &ev))? {
        ev["model_admission_record"] = r;
    }
    // The run's stage scope (its plan's) and the verdict's are one; it must cover the step's
    let run_scope = plan.header.stage_scope;
    ev["stage_scope"] = json!({"step": inp.stage_scope.label(), "run": run_scope.label(), "verdict": binding.stage_scope().label()});
    if binding.stage_scope() != run_scope {
        return Err(at(
            E::StageScopeVerdictNotThePlans(format!(
                "the verdict states the stage scope {}, the plan it pins {} (refused)",
                binding.stage_scope(),
                run_scope
            )),
            &ev,
        ));
    }
    if !run_scope.covers(inp.stage_scope) {
        return Err(at(
            E::StageScopeNotCovered(format!(
                "the step's stage scope {} (stages {:?}) is not covered by the run's {} (stages {:?}): the run computed no record of a stage the step reads (refused)",
                inp.stage_scope,
                inp.stage_scope.stages(),
                run_scope,
                run_scope.stages()
            )),
            &ev,
        ));
    }
    let mut scope = super::scope::StepScope::of_plan(inp.stage_scope, &plan).map_err(|e| at(e, &ev))?;
    let rows_against_plan = binding.check_plan_rows(&plan).map_err(|e| at(E::Layer(e), &ev))?;
    // the component model, read as given, only now (after the chain), hashed on the bytes decoded
    let component = match inp.component_model {
        None => None,
        Some(p) => {
            let raw = std::fs::read(p)
                .map_err(|e| at(layer(&format!("the component model {}", p.display()), e), &ev))?;
            let sha = certificate::sha256_hex(&raw);
            let text = String::from_utf8(raw)
                .map_err(|e| at(layer(&format!("the component model {}", p.display()), e), &ev))?;
            Some((text, sha))
        }
    };
    let reproved = order_l::verify_plan_proofs(&plan, model, &model_text).map_err(|e| at(E::Layer(e), &ev))?;
    ev["inputs"] = inputs.clone();
    ev["plan"] = json!({"sha256": plan_sha256, "proofs_re_run": reproved, "rows_against_the_plan": rows_against_plan});
    // the inputs read as given: on a symbolic model the bases are admitted against their manifest and the step's own
    // sampling (`order_l::admit_bases_sampling`, as the order step does), then the digests of the bytes decoded must
    // be the manifest's; `None` for a numeric model (nothing read, nothing recorded)
    let bases_sampling =
        order_l::admit_bases_sampling(model, l, inp.bases_dir, &inp.bases).map_err(|e| at(E::Layer(e), &ev))?;
    let (mut ctx, bases_sha256) =
        read_context_digested(model, l, &inp.bases).map_err(|e| at(layer("the bases", e), &ev))?;
    if let Some(b) = &bases_sampling {
        crate::order_loop::bind_bases_digests(b, &bases_sha256).map_err(|e| at(E::Layer(e), &ev))?;
    }
    let sampling = inp.sampling.apply(&mut ctx).map_err(|e| at(layer("the sampling", e), &ev))?;
    inputs["bases"] = json!(bases_sha256);
    if let Some(b) = bases_sampling {
        inputs["bases_sampling"] = b;
    }
    inputs["component_model"] = json!(component.as_ref().map(|(_, sha)| sha));
    ev["inputs"] = inputs;
    ev["sampling"] = sampling;
    let every = [
        fit_classes(&ctx, 0).map_err(|e| at(layer("the ghost-zero classes", e), &ev))?,
        fit_classes(&ctx, 1).map_err(|e| at(layer("the ghost-one classes", e), &ev))?,
    ];
    order_l::plan_rows([&every[0], &every[1]], &plan).map_err(|e| at(E::Layer(e), &ev))?;
    // A restricted step, under any parent (a `full` one too), reads stage 1 as exactly the verified ghost-zero
    // enumeration just matched with the plan's rows (proved-empty rows included)
    scope.check_stage_one(&every[0]).map_err(|e| at(e, &ev))?;
    // 3. the records the binding names, verified, bound, admitted
    let RunRecords { records, bound, mut forms, graphs: run_graphs, nontrivial } =
        read_run_records(inp, &binding, &model_text, inp.classes_dir).map_err(|e| at(e, &ev))?;
    ev["class_records"] = json!({"read_and_verified": records.len(), "named_by_the_binding": binding.digests().len(), "with_keys": nontrivial});
    // option (2), under `provisional` only: a record stating no space is d_dimensional once the sealed declaration is read
    let space_limit = space_from_run_evidence(
        &mut forms,
        || binding.run_evidence().map_err(evidence_refusal),
        inp.provisional,
    )
    .map_err(|e| at(e, &ev))?;
    let have: BTreeSet<Vec<String>> = bound.classes_in_given_order().iter().cloned().collect();
    // the other campaign of a joined order, under its own verdict; from here on both campaigns' records are one run's
    let enumerated: [&[Vec<String>]; 2] = [&every[0], &every[1]];
    let (joined, second_records) = match &inp.joined {
        None => (None, None),
        Some(j) => {
            let main = second::Main { plan: &plan, plan_sha256: &plan_sha256, bound: &bound };
            let (mut a, records) = second::read(inp, j, &main, enumerated).map_err(|e| at(e, &ev))?;
            ev["campaign_a"] = a.report.take();
            forms.append(&mut a.forms);
            (Some(a), Some(records))
        }
    };
    let run_forms = admit_forms(&forms, option, Carrier::Reader).map_err(|e| at(e, &ev))?;
    ev["forms"] = run_forms.report.clone();
    if space_limit.is_some() {
        ev["forms"][LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE] = json!(EXTERNAL_SPACE_FROM_RUN_EVIDENCE_TEXT);
    }
    // Settled in the RUN's scope (the records the verdict names), then cut to the STEP's scope; under `full` this
    // is `settle_classes` unchanged
    let mut settled =
        order_l::settle_classes_in(enumerated, &have, &plan, run_scope).map_err(|e| at(E::Layer(e), &ev))?;
    if let Some(a) = &joined {
        settled = a.settled_with(settled, enumerated);
    }
    if scope.is_restricted() {
        for g in 0..2 {
            let (keep, drop): (Vec<Vec<String>>, Vec<Vec<String>>) =
                settled.kept[g].drain(..).partition(|c| scope.keeps(c));
            settled.kept[g] = keep;
            settled.out_of_scope.extend(drop.into_iter().map(|c| (c, String::new())));
        }
        let (keep, drop): (Vec<_>, Vec<_>) = settled.proved_empty.drain(..).partition(|(c, _)| scope.keeps(c));
        settled.proved_empty = keep;
        settled.out_of_scope.extend(drop.into_iter().map(|(c, _)| (c, String::new())));
        for (c, stage) in &mut settled.out_of_scope {
            if stage.is_empty() {
                let mut key = c.clone();
                key.sort();
                stage.clone_from(scope.classes.dropped.get(&key).unwrap_or(&String::new()));
            }
        }
    }
    ev["stage_scope"]["scope"] = scope.report();
    ev["stage_scope"]["fit_classes_out_of_scope"] = json!(settled.out_of_scope.len());
    let all: Vec<Vec<String>> = settled.kept.iter().flatten().cloned().collect();
    // both campaigns' records are one source from here on: a class of both is the sum of its two records
    let (bound, documents) = StepRecords::new(bound, (&plan, &plan_sha256), second_records.zip(joined.as_ref()))
        .map_err(|e| at(e, &ev))?;
    if let Some(documents) = documents {
        ev["campaign_a"]["joined_classes"] = documents;
    }
    let (mut key_text, by_bound) = crate::mu_ladder::order1::class_key_text_bound(
        model,
        &bound,
        &all,
        "the direct class records (key text)",
    )
    .map_err(|e| at(E::Layer(e), &ev))?;
    for (c, _) in &settled.proved_empty {
        let mut canon = c.clone();
        canon.sort();
        key_text.classes.insert(
            canon,
            ClassKeyBound {
                bounds: BoundSet::default(),
                keys: 0,
            },
        );
    }
    let undecided = key_text.undecided(MAX_DIMENSION);
    if !undecided.is_empty() {
        return Err(at(
            E::Layer(format!(
                "classes whose key text the dimensions up to the limit do not decide: {undecided:?} (refused)"
            )),
            &ev,
        ));
    }
    ev["classes"] = json!({"fitted": {"ghost0": settled.kept[0].len(), "ghost1": settled.kept[1].len()},
        "proved_empty": settled.proved_empty.iter().map(|(c, r)| json!({"class": c.join(" "), "route": r})).collect::<Vec<_>>(),
        "key_text": {"keys": by_bound.values().sum::<usize>(), "maximal_bounds": key_text.bounds().describe()}});
    // 4. the run evidence of the verdict
    let run_evidence = binding.run_evidence().map_err(|e| at(evidence_refusal(e), &ev))?;
    let evidence = admit_evidence_with(
        &run_evidence,
        binding.direct_records(),
        option,
        l,
        run_forms.ghost_one,
        Carrier::Reader,
        &run_graphs,
        inp.provisional,
    )
    .map_err(|e| at(e, &ev))?;
    if cut.is_cut() {
        second::in_campaign(&run_evidence, cut, l).map_err(|e| at(e, &ev))?;
    }
    // A class with no plan row is dropped like an excluded stage's class when a fit element the subset fit does
    // not retain reaches it, on the fits' basis in the run's declared ghost-one space (the closing's); then the
    // solve's rows and its verification lose every class the scope drops (the context's row scope)
    if scope.is_restricted() {
        scope.settle_planless(&ctx, evidence.ghost_one).map_err(|e| at(e, &ev))?;
        ctx.scope_ghost_one_rows(inp.stage_scope.label(), &scope.dropped_classes())
            .map_err(|e| at(layer("the stage scope's rows", e), &ev))?;
        ev["stage_scope"]["scope"] = scope.report();
    }
    ev["run_evidence"] = evidence.report.clone();
    // the step output's ONE documented_limits array (the check 10 reads it)
    ev["provisional"] = json!(inp.provisional);
    ev["documented_limits"] = json!(evidence.limits);
    push_limits(&mut ev, space_limit.as_slice());
    if let Some(a) = &joined {
        push_new_limits(&mut ev, &a.limits);
    }
    // 4b. the step's own producing primes (declared below: by itself at l = 1, by the admission after its checks
    // 0-8 at l >= 2, so that no structural refusal is pre-empted)
    let context: Vec<u64> = (0..STEP_CONTEXT_PRIMES)
        .map(|k| ctx.prime(k).map(|f| f.p()))
        .collect::<Result<_, _>>()
        .map_err(|e| at(layer("the context's primes", e), &ev))?;
    let class_bases =
        read_class_bases_with(inp.class_bases, plan.header.class_bases_sha256.as_deref(), inp.provisional);
    let basis_limit = class_bases.as_ref().ok().and_then(|(_, limit)| *limit);
    let mut caller = class_bases.and_then(|(bases, _)| declared_fields(&context, &records, &bases));
    if let Some(a) = &joined {
        caller = a.declared_with(&context, caller);
    }
    // 5. the lower store
    let lower_input = lower_case(l, inp.lower.as_ref()).map_err(|e| at(e, &ev))?;
    let (lower, fields) = match lower_input {
        None => {
            let (fields, report) = caller.map_err(|e| at(e, &ev))?;
            certificate::set_producer_fields(&fields);
            ev["producer_fields"] = report;
            (None, fields)
        }
        Some(li) => {
            let admitted = admit_lower_locked_with(model, li, l, t, option, &|| {
                caller.as_ref().map(|(f, _)| f.clone()).map_err(Clone::clone)
            })
            .map_err(|e| at(e, &ev))?;
            if let Ok((_, report)) = &caller {
                ev["producer_fields"] = report.clone();
            }
            ev["producer_fields"]["declared_with_the_lower_producer"] = json!(admitted.required_fields());
            ev["lower_store"] = admitted.report().clone();
            let fields = admitted.required_fields().to_vec();
            (Some(admitted), fields)
        }
    };
    // step 4b's `provisional` fallback, named once the fields are declared
    push_limits(&mut ev, basis_limit.as_slice());
    // check 10: M13 on the run's model, under the step's full fields
    let run_model = match &lower {
        None => None,
        Some(admitted) => {
            let (component_text, _) = component.as_ref().ok_or_else(|| {
                at(
                    E::ModelAdmission(format!(
                        "M13 at order {l}: the run's component model is not given (required at order >= 2; refused)"
                    )),
                    &ev,
                )
            })?;
            // Under `provisional` the publication is neither required, bound nor verified
            let publication = if inp.provisional {
                None
            } else {
                let manifest = inp.publication.ok_or_else(|| {
                    at(
                        E::PublicationManifestMismatch(format!(
                            "M13 at order {l}: no publication manifest is given (required at order >= 2; refused)"
                        )),
                        &ev,
                    )
                })?;
                Some(bind_publication(&binding, manifest).map_err(|e| at(e, &ev))?)
            };
            let m13 = admit_run_model_locked(
                model,
                admitted,
                l,
                &model_text,
                component_text,
                publication.as_ref(),
                Some(&binding),
            )
            .map_err(|e| at(e, &ev))?;
            ev["model_admission"] = m13.report.clone();
            Some(m13)
        }
    };
    // Check 10's provisional limits (when it ran) and a symbolic model's, AFTER the M13 call, pushed onto the ONE array
    push_limits(&mut ev, &step_limits(inp.provisional && run_model.is_some(), super::is_symbolic(model)));
    let report = ev;
    Ok(Read {
        binding,
        ctx,
        bound,
        settled,
        key_text,
        evidence,
        fields,
        lower,
        run_model,
        scope,
        report,
    })
}

#[cfg(test)]
pub(super) mod tests;
