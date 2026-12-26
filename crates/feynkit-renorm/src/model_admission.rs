//! (B), the RETROSPECTIVE model admission record and its check by the consuming direct step.
//!
//! ONE record per run-model file, keyed by the file's sha256, holding the byte-bound REGENERATION evidence of that
//! file: the writer binary and its commit by digest, the writer's arguments by digest, the writer's exit 0 (its
//! launcher's receipt, by digest), every file argument pinned, and every output (the document and, when the arguments
//! write one, the rank table) byte-equal to the sealed original. There is no record without regeneration (no
//! pin-chain-only route).
//!
//! What the record states, and what it does not:
//! - it is RETROSPECTIVE ([`KIND_RETROSPECTIVE`], the only kind this module makes or admits): the sealed run's model
//!   bytes are this writer's regeneration from the pinned inputs, shown after the run. It is never launch evidence:
//!   the step admits it only to re-close a sealed lower order ([`SEALED_LOWER_ORDERS`]) below the target
//!   ([`rule_at`]); every other order (an order >= 3 at any target, or a new run at its target) needs the pre-use
//!   record of the future wiring, which is not built here ([`RECORD_OWED`]);
//! - it binds no composition: the consuming step keeps its own M13-ng admission against its own composition
//!   (`direct_closing::compose::admit_run_model_locked`, unchanged); no composition digest is compared across
//!   targets;
//! - the stated `limits` are the maker's caller's texts (for example the gaps of a historical attribution), carried
//!   verbatim and never interpreted.
//!
//! No model is named here: the port model and the order are the caller's, bound in the record and compared by the
//! step with its own.
//!
//! # The PRE-USE record
//!
//! The same schema, maker and regeneration check as the retrospective record, of the kind [`KIND_PRE_USE`], made by
//! whoever launches the run, AFTER the run model is written and BEFORE the plan, for a NEW symbolic run at an order
//! outside [`SEALED_LOWER_ORDERS`] ([`pre_use_required`]). It differs in exactly these points:
//! - its regeneration is a SECOND write by the same pinned writer into a NEW directory, every output byte-equal to
//!   the first write (the document to the run model, the rank table to the run's rank table, both required). The
//!   maker checks the separation on the resolved paths and file identities, and requires the launcher's receipt to
//!   state the fresh directory and the two writes ([`RECEIPT_FRESH_DIR`], [`RECEIPT_WROTE`]); the history itself is
//!   the launcher's, which no record proves;
//! - the write is the DIRECT symbolic write of the order ([`DIRECT_WRITE_OPTIONS`]: `write --generations symbolic
//!   --loops direct --layout multiplet --max-loop-order <order - 1>`, every file option absolute with its digest
//!   option), and every file option's digest argument is the pin of the input given for it;
//! - it states no sealed plan (`sealed_run.plan_sha256` is null: no plan exists yet; no circular pin);
//! - it binds the c-composition the run model is written from ([`Composition`]: the writer's `--store` and
//!   `--producer` with their digest arguments, both pinned inputs), under the key `composition`;
//! - it carries the EVIDENCE of M13-ng's stages run before launch on the run model's bytes against that DIRECT
//!   composition of the order ([`crate::m13_ng::pre_launch`]), under the key `pre_launch_m13_ng`: an unbound result,
//!   never the consuming step's admission (the step's own bound M13-ng at its order stays mandatory and separate).
//!
//! [`check_pre_use`] is the ONE check of such a record, reusable by every reader that opens the run model (the plan
//! writer, the runner, the step): over the bytes the reader verified and is about to load, the reader's port model
//! and order, and the rank table's bytes when the reader holds them ([`PreUseSubject`]). The retrospective record,
//! its maker's output and [`check_retrospective`] are unchanged.
//!
//! # The lower-order solution
//!
//! The counterterms of an order need the counterterms of the orders below it, the lower-order solution. This program
//! reads one that its own closing produced. A composition or a record that names a lower-order solution of another
//! origin ([`crate::m13_ng::LOWER_SOLUTION_KEYS`]) is refused by name ([`LOWER_SOLUTION_NOT_READABLE`]) by the maker,
//! by every reader of the record, and by the readers that open the record's composition.
//!
//! # The trusted composition and the seal
//!
//! A record states its composition (paths and digests), and a record can be rewritten and re-pinned with every internal
//! digest consistent: its composition pointed at an empty file, a forged report, or an unrelated store and report. Equal
//! numerical values establish no origin.
//! So every reader on the route (the record FILE's reader [`read_and_check_pre_use`], [`check_pre_use_anchored`])
//! binds the record to a TRUSTED COMPOSITION held outside it ([`CompositionAnchor`]: the composition producer
//! report's sha256, stated by the reader's caller, never read from the record), after the record's own check:
//! - none stated: [`COMPOSITION_ANCHOR_OWED`] (a reader states it with the plan writer's
//!   `--composition-producer-sha256` or the runner's `[backend] model_admission.composition_producer_sha256`; before the
//!   seal the composition's report and store are readable at the record's paths);
//! - the record names another composition producer report: [`COMPOSITION_NOT_ANCHORED`];
//! - BEFORE the run's seal ([`CompositionAnchor::BeforeSeal`]) the report is read by the trusted digest and its store
//!   by the report's, checked as the direct composition of the order;
//! - AFTER a verified seal ([`CompositionAnchor::Sealed`]: the runner's frozen identity carries the trusted digest)
//!   no file of the maker is read: workers, resume, barrier, DOT writer and gate depend on the run's bound inputs only.
//!
//! The step's arm ([`admit_at`]) has no trusted composition of its own: it admits only the record its VERIFIED plan
//! names, and that plan's pin was admitted by the anchored plan writer and the run's anchored first freeze (a limit:
//! a plan written by hand around both is outside this guarantee).
//!
//! # The step's pre-use arm
//!
//! [`admit_at`] under [`Rule::PreUseOwed`] (a symbolic step at an order >= 3) now ADMITS a pre-use record, and only
//! with ONE symbolic port: the step's own port model (symbolic, [`port_is_symbolic`]) is the verified plan's
//! ([`StepPlan::port_model`]) and the record's; the plan names the supplied pin ([`StepPlan::model_admission_sha256`],
//! the C1 key) and the pin is the record's bytes' sha256; the record is of the step's order and of the model bytes the
//! plan's digest verified ([`check_pre_use`]). No fallback to another port: a plan of a numeric planning port (the
//! sealed lower plans state `sm_one_family`) is refused on this route ([`PRE_USE_PORT_MISMATCH`]). The other arms
//! are unchanged: a sealed lower order keeps its retrospective record and its plan's port is not compared. The
//! record's pre-launch evidence is UNBOUND and never the step's own M13-ng (check 10, unchanged).

use std::collections::BTreeMap;
use std::io::Read as _;
use std::path::Path;

use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};

/// The record's schema.
pub const SCHEMA: &str = "model-admission/1";
/// The one kind of record of this module: made after the sealed run, never launch evidence.
pub const KIND_RETROSPECTIVE: &str = "retrospective";
/// The maker's name, as the record states it.
pub const MAKER: &str = "feynkit-multiplet-writer admission-record";
/// The statement every admitted record carries in the step's report.
pub const STATEMENT: &str = "retrospective: the model bytes the sealed run read are byte-equal to this writer's \
    regeneration from the pinned inputs, shown after the run; not launch evidence; no composition is bound (the \
    step's own M13-ng admission stands)";

// ------------------------------------------------------------------------------------------ the check's refusals

/// The record file cannot be read.
pub const RECORD_UNREADABLE: &str = "ModelAdmissionRecordUnreadable";
/// The record's bytes are not its pin.
pub const RECORD_NOT_THE_PIN: &str = "ModelAdmissionRecordNotThePin";
/// The record is not JSON, not canonical, or a key is missing, extra or mistyped.
pub const RECORD_MALFORMED: &str = "ModelAdmissionRecordMalformed";
/// The record's schema or kind is not admitted here.
pub const RECORD_KIND: &str = "ModelAdmissionRecordKindNotAdmitted";
/// The record is of other model bytes than the bytes the step verified against its plan.
pub const FOREIGN_MODEL: &str = "ModelAdmissionRecordForeignModel";
/// The record's port model or order is not the step's.
pub const FOREIGN_PORT_OR_ORDER: &str = "ModelAdmissionRecordForeignPortOrOrder";
/// The record states a sealed run's plan that is not the step's.
pub const SEALED_RUN_MISMATCH: &str = "ModelAdmissionRecordSealedRunMismatch";
/// The record does not state a successful, byte-equal regeneration of every output.
pub const NOT_REGENERATED: &str = "ModelAdmissionRecordNotRegenerated";
/// A step that needs a record has none.
pub const RECORD_OWED: &str = "ModelAdmissionRecordOwed";
/// A retrospective record offered for an order on the pre-use route (an order >= 3 at any target, or the target).
pub const RETROSPECTIVE_NOT_LAUNCH: &str = "RetrospectiveRecordNotLaunchEvidence";
/// A record offered where the step reads none (a numeric model, or a target below 3).
pub const NOT_ADMITTED_HERE: &str = "ModelAdmissionRecordNotAdmittedHere";

// ------------------------------------------------------------------------------------------ the maker's refusals

/// A malformed maker input (a pin that is no sha256, a relative path argument, an empty argument list, ...).
pub const MAKER_INPUT: &str = "ModelAdmissionMakerInput";
/// A file's bytes are not its pin.
pub const PIN_MISMATCH: &str = "ModelAdmissionPinMismatch";
/// The writer binary, its commit file or the first argument is not the pinned writer.
pub const WRITER_NOT_PINNED: &str = "ModelAdmissionWriterNotPinned";
/// The launcher's receipt does not state the writer's exit 0 exactly once.
pub const WRITER_EXIT: &str = "ModelAdmissionWriterExit";
/// An argument names an existing file that is neither a pinned input nor a regenerated output.
pub const UNPINNED_FILE_ARGUMENT: &str = "ModelAdmissionUnpinnedFileArgument";
/// A regenerated output is not the value of its option in the arguments, or an option writes an output not given.
pub const OUTPUT_NOT_IN_ARGUMENTS: &str = "ModelAdmissionOutputNotInArguments";
/// A regenerated output differs from its sealed original.
pub const BYTES_DIFFER: &str = "ModelAdmissionBytesDiffer";

// ------------------------------------------------------------------------------------- the pre-use record

/// The kind of a record made before the plan of a new run (the pre-use route).
pub const KIND_PRE_USE: &str = "pre_use";
/// The statement every admitted pre-use record carries in its reader's report.
pub const STATEMENT_PRE_USE: &str = "pre-use: the run model's bytes and its rank table are byte-equal to a second \
    direct symbolic write of the order by the same pinned writer, every file argument's digest the pin of its input, \
    into a separate directory the launcher's receipt states fresh (its history is the launcher's), before the plan; \
    the c-composition (store and producer) is the write's; M13-ng's stages passed before launch on these bytes \
    against that direct composition of the order, UNBOUND (no run's records); not the consuming step's admission (the \
    step's own bound M13-ng stays mandatory)";
/// The top-level keys of a pre-use record, every one present and no other.
pub const PRE_USE_KEYS: [&str; 11] = [
    "schema",
    "kind",
    "model",
    "port_model",
    "order",
    "sealed_run",
    "regeneration",
    "composition",
    "pre_launch_m13_ng",
    "limits",
    "made_by",
];

/// A pre-use record states a sealed plan (it is made before the plan; no circular pin).
pub const PRE_USE_PLAN_STATED: &str = "ModelAdmissionPreUsePlanStated";
/// The composition is not the writer's `--store` and `--producer` (path and digest argument), each a pinned input of
/// the regeneration; or the producer report does not state the store's sha256.
pub const COMPOSITION_NOT_BOUND: &str = "ModelAdmissionCompositionNotBound";
/// The second write is not separate: its two outputs not in one directory, that directory (resolved) the first
/// write's or inside it, or a regenerated file the same file (device and inode) as an original or as the other output.
pub const REGENERATION_NOT_SEPARATE: &str = "ModelAdmissionRegenerationNotSeparate";
/// The regeneration's arguments are not the direct symbolic write of the order ([`DIRECT_WRITE_OPTIONS`], each once;
/// `--generations symbolic --loops direct --layout multiplet --max-loop-order <order - 1>`; absolute paths; digests).
pub const NOT_DIRECT_WRITE: &str = "ModelAdmissionPreUseNotDirectWrite";
/// A file option's digest argument is not the pin of the input given for that file, or the file is not a pinned
/// input, or an input is not one of the write's file options.
pub const ARGUMENT_PIN_MISMATCH: &str = "ModelAdmissionPreUseArgumentPinMismatch";
/// The launcher's receipt does not state the fresh directory of the second write and its two writes
/// ([`RECEIPT_FRESH_DIR`], [`RECEIPT_WROTE`]).
pub const SECOND_WRITE_NOT_RECORDED: &str = "ModelAdmissionPreUseSecondWriteNotRecorded";
/// The receipt line of a pre-use regeneration that states the second write's directory was created by the launcher
/// and empty before the write: `FRESH_DIR=<absolute directory> entries=0`, exactly once.
pub const RECEIPT_FRESH_DIR: &str = "FRESH_DIR=";
/// The receipt line of each write of a pre-use regeneration, after the writer's exit: `WROTE=<absolute path>
/// sha256=<hex>`, exactly once for the document and once for the rank table, no other.
pub const RECEIPT_WROTE: &str = "WROTE=";
/// M13-ng's pre-launch stages refused the run model against the composition (the maker writes no record).
pub const PRE_LAUNCH_REFUSED: &str = "ModelAdmissionPreLaunchM13ngRefused";
/// The pre-launch M13-ng evidence is not of the record's model bytes, composition, port model or order.
pub const PRE_LAUNCH_NOT_BOUND: &str = "ModelAdmissionPreLaunchNotBound";
/// The rank table the reader holds is not the record's.
pub const FOREIGN_RANK_TABLE: &str = "ModelAdmissionRecordForeignRankTable";
/// The checked maker was asked for a pre-use record of a port model and order no reader reads one for (a numeric port,
/// or an order of [`SEALED_LOWER_ORDERS`]; [`pre_use_required`] false): an unsupported combination, refused.
pub const PRE_USE_UNSUPPORTED: &str = "ModelAdmissionPreUseUnsupported";
/// The composition (maker) or the record, or the composition it names (reader), refers to a lower-order solution that
/// this program did not compute ([`crate::m13_ng::own_lower`]).
pub const LOWER_SOLUTION_NOT_READABLE: &str = "ModelAdmissionLowerSolutionNotReadable";
/// A reader on the pre-use route states no trusted composition: the sha256 of the composition's producer report, given
/// OUTSIDE the record by the reader's caller (the plan writer's `--composition-producer-sha256`; the runner's
/// `[backend] model_admission.composition_producer_sha256`), or one that is not a sha256. Decided after the record's
/// own check ([`check_pre_use`]), whose refusals come first.
pub const COMPOSITION_ANCHOR_OWED: &str = "ModelAdmissionCompositionAnchorOwed";
/// The record's composition is not the trusted one: the record's composition producer report is not the trusted
/// digest; before the seal also the report at the record's path is not that digest (or unreadable, or not JSON), the
/// store is not the report's (or unreadable, or not JSON), or the pair is not the direct composition of the record's
/// order (the report passed; producers, orders, target, one direct option, the lower's store and report stated once).
pub const COMPOSITION_NOT_ANCHORED: &str = "ModelAdmissionCompositionNotAnchored";

/// THE TRUSTED COMPOSITION of a pre-use reader: the sha256 of the composition's producer report, held OUTSIDE the
/// record (the record never selects its own trust anchor), and the reader's phase.
/// - [`CompositionAnchor::BeforeSeal`] (the plan writer, `dropped-classes`, `plan3-check`, a run's first freeze, its
///   DOT writer before the freeze): the record's composition producer must be the trusted digest, and the report (at
///   the record's path, by that digest) and its store (by the report's digest) are read and checked as the direct
///   composition of the order;
/// - [`CompositionAnchor::Sealed`] (after a verified seal: the run's start, resume, workers, barrier, DOT writer and
///   gate, whose frozen identity carries the digest): the record's composition producer must be the trusted digest;
///   NO file of the maker is read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CompositionAnchor<'a> {
    /// Before the run's seal: the trusted digest, the composition's files read.
    BeforeSeal(&'a str),
    /// After a verified seal: the trusted digest only.
    Sealed(&'a str),
}

impl CompositionAnchor<'_> {
    /// The trusted composition producer report's sha256.
    #[must_use]
    pub fn producer_sha256(&self) -> &str {
        match self {
            CompositionAnchor::BeforeSeal(h) | CompositionAnchor::Sealed(h) => h,
        }
    }
}

/// Whether a NEW run of `order` on a model that is (`symbolic`) or is not symbolic needs a pre-use record before
/// launch: a symbolic model at an order above [`SEALED_LOWER_ORDERS`] (3 or higher). No target enters: a graph run is
/// of one order; the sealed runs of orders 1 and 2 keep their retrospective records.
#[must_use]
pub fn pre_use_required(symbolic: bool, order: u32) -> bool {
    symbolic && order > *SEALED_LOWER_ORDERS.end()
}

/// Whether the port model `name` has a symbolic multiplicity, decided from its builtin specification (the predicate
/// behind `Model::is_symbolic`, without sampling), so that no supplied file can relabel it.
///
/// # Errors
///
/// [`MAKER_INPUT`] for an unknown port model.
pub fn port_is_symbolic(name: &str) -> Result<bool, Refusal> {
    let spec = crate::spec::Model::builtin_spec(name)
        .map_err(|e| refuse(MAKER_INPUT, format!("the port model {name:?}: {e}")))?;
    Ok(matches!(spec.generations, crate::spec::Multiplicity::Symbol(_)))
}

/// A refusal of this module, by name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Refusal {
    /// One of the constants of this module.
    pub name: &'static str,
    /// What happened.
    pub detail: String,
}

impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.name, self.detail)
    }
}

impl std::error::Error for Refusal {}

fn refuse(name: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal { name, detail: detail.into() }
}

fn hex(s: &str, n: usize) -> bool {
    s.len() == n && s.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

/// sha256 (lower-case hex) and length of a file's bytes, read in a stream (a writer binary may be large).
///
/// # Errors
///
/// The reader's error text.
pub fn sha256_file(path: &Path) -> Result<(String, u64), String> {
    let mut f = std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut n: u64 = 0;
    loop {
        let k = f.read(&mut buf).map_err(|e| format!("{}: {e}", path.display()))?;
        if k == 0 {
            break;
        }
        h.update(&buf[..k]);
        n += k as u64;
    }
    Ok((h.finalize().iter().map(|b| format!("{b:02x}")).collect(), n))
}

/// A file and its pin (the sha256 of its bytes).
#[derive(Clone, Copy, Debug)]
pub struct Pinned<'a> {
    /// The file.
    pub path: &'a Path,
    /// Its sha256, 64 lower-case hexadecimal digits.
    pub sha256: &'a str,
}

fn pin_ok(what: &str, p: &Pinned<'_>) -> Result<(), Refusal> {
    if hex(p.sha256, 64) {
        Ok(())
    } else {
        Err(refuse(MAKER_INPUT, format!("the pin {:?} of {what} is not a sha256", p.sha256)))
    }
}

/// The bytes of a pinned file, checked against the pin.
fn read_pinned(what: &str, p: &Pinned<'_>) -> Result<Vec<u8>, Refusal> {
    pin_ok(what, p)?;
    let bytes = std::fs::read(p.path).map_err(|e| refuse(MAKER_INPUT, format!("{what} {}: {e}", p.path.display())))?;
    let sha = crate::certificate::sha256_hex(&bytes);
    if sha != p.sha256 {
        return Err(refuse(PIN_MISMATCH, format!("{what} {} has sha256 {sha}; it is pinned by {}", p.path.display(), p.sha256)));
    }
    Ok(bytes)
}

/// The length of a pinned file, its stream checked against the pin.
fn hash_pinned(what: &str, p: &Pinned<'_>, name: &'static str) -> Result<u64, Refusal> {
    pin_ok(what, p)?;
    let (sha, n) = sha256_file(p.path).map_err(|e| refuse(MAKER_INPUT, format!("{what}: {e}")))?;
    if sha != p.sha256 {
        return Err(refuse(name, format!("{what} {} has sha256 {sha}; it is pinned by {}", p.path.display(), p.sha256)));
    }
    Ok(n)
}

/// A regenerated output and its sealed original.
#[derive(Clone, Copy, Debug)]
pub struct Output<'a> {
    /// The file the regeneration wrote (the value of its option in the arguments).
    pub regenerated: &'a Path,
    /// The sealed original, pinned.
    pub original: Pinned<'a>,
}

/// The maker's inputs: the regeneration evidence of ONE sealed model file, every file by pin.
#[derive(Clone, Debug)]
pub struct MakeInputs<'a> {
    /// The sealed model file (the document's original): its bytes are the record's key.
    pub model: Pinned<'a>,
    /// The port model the consuming step builds (its `--port-model`), bound in the record.
    pub port_model: &'a str,
    /// The order of the step that reads this model, bound in the record.
    pub order: u32,
    /// The sealed run's plan pin, when stated: the step then requires it to be its own plan's.
    pub sealed_plan_sha256: Option<&'a str>,
    /// The writer binary that regenerated the outputs.
    pub writer: Pinned<'a>,
    /// The writer's commit (40 lower-case hexadecimal digits), as its commit file states it.
    pub writer_commit: &'a str,
    /// The writer's commit file (`<binary>.commit`): its text, trimmed, is `writer_commit`.
    pub writer_commit_file: &'a Path,
    /// The writer's arguments as run: one per line, the first the writer binary's path.
    pub arguments: Pinned<'a>,
    /// The launcher's receipt: exactly one line `WRITE_RC=<rc> ...`, with rc 0.
    pub receipt: Pinned<'a>,
    /// The writer's own log (bound by digest, not read).
    pub write_log: Pinned<'a>,
    /// The launching script (bound by digest, not read).
    pub script: Pinned<'a>,
    /// Every input file the arguments name, pinned.
    pub inputs: Vec<Pinned<'a>>,
    /// The regenerated document (`--out`); its original is [`MakeInputs::model`].
    pub document: &'a Path,
    /// The regenerated rank table (`--rank-table`) and its sealed original, when the arguments write one.
    pub rank_table: Option<Output<'a>>,
    /// Stated texts carried verbatim (for example the gaps of a historical attribution).
    pub limits: Vec<String>,
}

/// The value following `option` in `argv`, when the option is given exactly once with a value.
fn option_value<'v>(argv: &'v [String], option: &str) -> Result<Option<&'v str>, Refusal> {
    let at: Vec<usize> = argv.iter().enumerate().filter(|(_, a)| *a == option).map(|(i, _)| i).collect();
    match at.as_slice() {
        [] => Ok(None),
        [i] => argv
            .get(i + 1)
            .map(|v| Some(v.as_str()))
            .ok_or_else(|| refuse(MAKER_INPUT, format!("the arguments give {option} without a value"))),
        _ => Err(refuse(MAKER_INPUT, format!("the arguments give {option} {} times", at.len()))),
    }
}

/// MAKES the retrospective record of one sealed model file from its regeneration evidence: every file re-read by its
/// pin, the writer binary and its commit file, the arguments (the first the writer's path; every file argument a
/// pinned input or a regenerated output; no relative path), the receipt's `WRITE_RC=0` (exactly one `WRITE_RC=` line),
/// and every regenerated output byte-equal to its sealed original (the document to the model file). Returns the
/// record's bytes: its canonical JSON ([`crate::index_model::canonical_json_bytes`]) and one newline.
///
/// # Errors
///
/// The maker's refusals, by name.
pub fn make_retrospective(inp: &MakeInputs<'_>) -> Result<Vec<u8>, Refusal> {
    let r = regenerate(inp)?;
    let record = json!({
        "schema": SCHEMA,
        "kind": KIND_RETROSPECTIVE,
        "model": {"sha256": inp.model.sha256, "bytes": r.model_len},
        "port_model": inp.port_model,
        "order": inp.order,
        "sealed_run": {"plan_sha256": inp.sealed_plan_sha256},
        "regeneration": r.regeneration,
        "limits": inp.limits,
        "made_by": {"tool": MAKER, "build_commit": crate::build_identity::build_commit()},
    });
    let mut bytes = crate::index_model::canonical_json_bytes(&record);
    bytes.push(b'\n');
    Ok(bytes)
}

/// The regeneration evidence the maker checked ([`regenerate`]): the model file's length, the writer's arguments and
/// the record's `regeneration` block.
struct Regenerated {
    model_len: usize,
    argv: Vec<String>,
    regeneration: Value,
}

/// The maker's checks of the regeneration evidence, shared by both kinds (the body of [`make_retrospective`] before
/// the pre-use kind; moved, not changed): every file re-read by its pin, the writer binary and its commit file, the
/// arguments, the receipt's `WRITE_RC=0`, every regenerated output byte-equal to its original.
#[allow(clippy::too_many_lines)]
fn regenerate(inp: &MakeInputs<'_>) -> Result<Regenerated, Refusal> {
    if inp.port_model.is_empty() || inp.order == 0 {
        return Err(refuse(MAKER_INPUT, "the port model is empty or the order is 0"));
    }
    if let Some(p) = inp.sealed_plan_sha256
        && !hex(p, 64)
    {
        return Err(refuse(MAKER_INPUT, format!("the sealed plan pin {p:?} is not a sha256")));
    }
    if !hex(inp.writer_commit, 40) {
        return Err(refuse(MAKER_INPUT, format!("the writer commit {:?} is not 40 hexadecimal digits", inp.writer_commit)));
    }
    // the writer: its binary by pin, its commit file
    let writer_bytes = hash_pinned("the writer binary", &inp.writer, WRITER_NOT_PINNED)?;
    let commit = std::fs::read_to_string(inp.writer_commit_file)
        .map_err(|e| refuse(WRITER_NOT_PINNED, format!("the writer's commit file {}: {e}", inp.writer_commit_file.display())))?;
    if commit.trim() != inp.writer_commit {
        return Err(refuse(
            WRITER_NOT_PINNED,
            format!("the writer's commit file states {:?}; the commit given is {}", commit.trim(), inp.writer_commit),
        ));
    }
    // the arguments
    let args_text = String::from_utf8(read_pinned("the arguments", &inp.arguments)?)
        .map_err(|e| refuse(MAKER_INPUT, format!("the arguments are not UTF-8: {e}")))?;
    let argv: Vec<String> = args_text.strip_suffix('\n').unwrap_or(&args_text).split('\n').map(str::to_owned).collect();
    let writer_path = inp.writer.path.to_string_lossy();
    match argv.first() {
        Some(a0) if *a0 == writer_path && argv.len() >= 2 => {}
        _ => {
            return Err(refuse(
                WRITER_NOT_PINNED,
                format!("the arguments' first line is not the writer {writer_path}, or no argument follows it"),
            ));
        }
    }
    // the receipt: the writer's exit, exactly once, 0
    let receipt = String::from_utf8(read_pinned("the receipt", &inp.receipt)?)
        .map_err(|e| refuse(MAKER_INPUT, format!("the receipt is not UTF-8: {e}")))?;
    let rc: Vec<&str> = receipt.lines().filter(|l| l.starts_with("WRITE_RC=")).collect();
    match rc.as_slice() {
        [line] if line.split_whitespace().next() == Some("WRITE_RC=0") => {}
        _ => {
            return Err(refuse(WRITER_EXIT, format!("the receipt states {rc:?}; exactly one line WRITE_RC=0 is required")));
        }
    }
    let write_log = read_pinned("the writer's log", &inp.write_log)?;
    let script = read_pinned("the script", &inp.script)?;
    // the inputs: each by pin, each named by the arguments
    let mut inputs = Vec::with_capacity(inp.inputs.len());
    for (k, p) in inp.inputs.iter().enumerate() {
        let what = format!("input {k}");
        let bytes = hash_pinned(&what, p, PIN_MISMATCH)?;
        let s = p.path.to_string_lossy();
        if !argv[1..].iter().any(|a| *a == s) {
            return Err(refuse(MAKER_INPUT, format!("{what} {s} is not named by the arguments")));
        }
        inputs.push(json!({"path": s, "sha256": p.sha256, "bytes": bytes}));
    }
    // the outputs: each the value of its option
    let doc = inp.document.to_string_lossy();
    if option_value(&argv, "--out")? != Some(&*doc) {
        return Err(refuse(OUTPUT_NOT_IN_ARGUMENTS, format!("the regenerated document {doc} is not the value of --out")));
    }
    let table_arg = option_value(&argv, "--rank-table")?;
    let table = match (&inp.rank_table, table_arg) {
        (None, None) => None,
        (Some(o), Some(v)) if o.regenerated.to_string_lossy() == v => Some(o),
        _ => {
            return Err(refuse(
                OUTPUT_NOT_IN_ARGUMENTS,
                format!("the arguments' --rank-table is {table_arg:?}; the rank table given is {:?}", inp.rank_table.map(|o| o.regenerated.display().to_string())),
            ));
        }
    };
    // every file argument is pinned: an absolute path naming an existing file is the writer, an input or an output;
    // a relative path is refused (the record must not depend on a working directory)
    for a in &argv[1..] {
        let p = Path::new(a);
        if a.contains('/') && !p.is_absolute() {
            return Err(refuse(MAKER_INPUT, format!("the argument {a} is a relative path")));
        }
        if p.is_absolute() && p.exists() {
            let known = *a == doc
                || table.is_some_and(|o| o.regenerated.to_string_lossy() == *a)
                || inp.inputs.iter().any(|q| q.path.to_string_lossy() == *a);
            if !known {
                return Err(refuse(UNPINNED_FILE_ARGUMENT, format!("the argument {a} names an existing path that is not pinned")));
            }
        }
    }
    // byte equality: the document with the sealed model, the rank table with its sealed original
    let model = read_pinned("the model file", &inp.model)?;
    let regenerated = std::fs::read(inp.document)
        .map_err(|e| refuse(MAKER_INPUT, format!("the regenerated document {doc}: {e}")))?;
    if regenerated != model {
        return Err(refuse(
            BYTES_DIFFER,
            format!("the regenerated document {doc} (sha256 {}) is not the model file's bytes ({})", crate::certificate::sha256_hex(&regenerated), inp.model.sha256),
        ));
    }
    let mut outputs = vec![json!({
        "role": "document", "regenerated_sha256": crate::certificate::sha256_hex(&regenerated),
        "original_sha256": inp.model.sha256, "bytes": regenerated.len(), "byte_equal": true
    })];
    if let Some(o) = table {
        let original = read_pinned("the sealed rank table", &o.original)?;
        let again = std::fs::read(o.regenerated)
            .map_err(|e| refuse(MAKER_INPUT, format!("the regenerated rank table {}: {e}", o.regenerated.display())))?;
        if again != original {
            return Err(refuse(
                BYTES_DIFFER,
                format!("the regenerated rank table {} (sha256 {}) is not the sealed one ({})", o.regenerated.display(), crate::certificate::sha256_hex(&again), o.original.sha256),
            ));
        }
        outputs.push(json!({
            "role": "rank_table", "regenerated_sha256": crate::certificate::sha256_hex(&again),
            "original_sha256": o.original.sha256, "bytes": again.len(), "byte_equal": true
        }));
    }
    let regeneration = json!({
        "writer": {"binary_sha256": inp.writer.sha256, "binary_bytes": writer_bytes, "commit": inp.writer_commit},
        "arguments": {"sha256": inp.arguments.sha256, "argv": argv},
        "exit": 0,
        "receipt_sha256": inp.receipt.sha256,
        "write_log_sha256": crate::certificate::sha256_hex(&write_log),
        "script_sha256": crate::certificate::sha256_hex(&script),
        "inputs": inputs,
        "outputs": outputs,
    });
    Ok(Regenerated { model_len: model.len(), argv, regeneration })
}

// --------------------------------------------------------------------------------- the pre-use maker

/// The c-composition a pre-use run model is written from: its store (the writer's `--store`) and its producer report
/// (the writer's `--producer`), each by pin. Both are inputs of the regeneration ([`MakeInputs::inputs`]).
#[derive(Clone, Copy, Debug)]
pub struct Composition<'a> {
    /// The composition store (`feynkit-mu-ladder direct-composition`'s store).
    pub store: Pinned<'a>,
    /// Its producer report.
    pub producer: Pinned<'a>,
}

/// [`crate::m13_ng::own_lower`] of the provenance `provenance` of `what`, as this module's refusal.
fn own_lower(what: &str, provenance: &Value) -> Result<(), Refusal> {
    crate::m13_ng::own_lower(provenance).map_err(|e| refuse(LOWER_SOLUTION_NOT_READABLE, format!("{what}: {e}")))
}

/// The options of the direct symbolic write (`feynkit-multiplet-writer write`, its `write_loops`): in a pre-use
/// regeneration every one is given exactly once, with its value, and no other argument.
pub const DIRECT_WRITE_OPTIONS: [&str; 14] = [
    "--store",
    "--store-sha256",
    "--producer",
    "--producer-sha256",
    "--base",
    "--base-sha256",
    "--layout",
    "--loops",
    "--out",
    "--generations",
    "--max-loop-order",
    "--base-rank-table",
    "--base-rank-table-sha256",
    "--rank-table",
];
/// The direct symbolic write's fixed option values.
const DIRECT_WRITE_FIXED: [(&str, &str); 3] = [("--generations", "symbolic"), ("--loops", "direct"), ("--layout", "multiplet")];
/// The direct write's input files and their digest options: the writer reads each file by that digest.
const DIRECT_WRITE_FILES: [(&str, &str); 4] = [
    ("--store", "--store-sha256"),
    ("--producer", "--producer-sha256"),
    ("--base", "--base-sha256"),
    ("--base-rank-table", "--base-rank-table-sha256"),
];

/// A direct symbolic write read from its arguments ([`direct_write`]).
#[derive(Debug)]
struct DirectWrite<'v> {
    /// Every input file option of [`DIRECT_WRITE_FILES`], in its order: (option, absolute path, the digest argument in
    /// lower case, as the writer compares it).
    files: Vec<(&'static str, &'v str, String)>,
    /// `--out`, absolute.
    out: &'v str,
    /// `--rank-table`, absolute.
    rank_table: &'v str,
}

impl DirectWrite<'_> {
    /// The path and digest argument of the input file option `option`.
    fn file(&self, option: &str) -> (&str, &str) {
        self.files.iter().find(|(o, _, _)| *o == option).map_or(("", ""), |(_, p, d)| (*p, d.as_str()))
    }
}

fn option_of<'v>(given: &BTreeMap<&'v str, &'v str>, option: &str) -> &'v str {
    given.get(option).copied().unwrap_or_default()
}

fn absolute_option<'v>(given: &BTreeMap<&'v str, &'v str>, option: &str) -> Result<&'v str, Refusal> {
    let v = option_of(given, option);
    if Path::new(v).is_absolute() {
        Ok(v)
    } else {
        Err(refuse(NOT_DIRECT_WRITE, format!("{option} {v:?} is not an absolute path")))
    }
}

/// THE DIRECT SYMBOLIC WRITE of order `order` that a pre-use regeneration must be, read from its arguments (`argv[0]`
/// the writer): the subcommand `write`, then every option of [`DIRECT_WRITE_OPTIONS`] exactly once with its value and
/// no other argument; `--generations symbolic --loops direct --layout multiplet`; `--max-loop-order` the decimal `order
/// - 1`, `order >= 2` (the writer checks it against the composition's provenance order minus one,
/// `flavour_rows::mode_max_loop_order`); every input file and both outputs an absolute path; every digest argument 64
/// hexadecimal digits. Shared by the maker and [`check_pre_use`].
fn direct_write(argv: &[String], order: u32) -> Result<DirectWrite<'_>, Refusal> {
    let not_direct = |d: String| refuse(NOT_DIRECT_WRITE, d);
    if argv.get(1).map(String::as_str) != Some("write") {
        return Err(not_direct(format!("the writer's subcommand is {:?}, not write", argv.get(1))));
    }
    let rest = &argv[2..];
    if rest.len() != 2 * DIRECT_WRITE_OPTIONS.len() {
        return Err(not_direct(format!(
            "{} arguments follow write; the direct write gives its {} options once each, each with its value",
            rest.len(),
            DIRECT_WRITE_OPTIONS.len()
        )));
    }
    let mut given: BTreeMap<&str, &str> = BTreeMap::new();
    for pair in rest.chunks(2) {
        let (o, v) = (pair[0].as_str(), pair[1].as_str());
        if !DIRECT_WRITE_OPTIONS.contains(&o) || given.insert(o, v).is_some() {
            return Err(not_direct(format!("the argument {o:?} is not an option of the direct write, or it is given twice")));
        }
    }
    for (o, want) in DIRECT_WRITE_FIXED {
        let v = option_of(&given, o);
        if v != want {
            return Err(not_direct(format!("{o} {v:?}: the direct symbolic write has {o} {want}")));
        }
    }
    let max = option_of(&given, "--max-loop-order");
    if order < 2 || max != (order - 1).to_string() {
        return Err(not_direct(format!(
            "--max-loop-order {max:?}: the direct write of order {order} (>= 2) has --max-loop-order {}",
            order.saturating_sub(1)
        )));
    }
    let mut files = Vec::with_capacity(DIRECT_WRITE_FILES.len());
    for (o, d) in DIRECT_WRITE_FILES {
        let path = absolute_option(&given, o)?;
        let digest = option_of(&given, d);
        if digest.len() != 64 || !digest.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(not_direct(format!("{d} {digest:?} is not a sha256")));
        }
        files.push((o, path, digest.to_ascii_lowercase()));
    }
    Ok(DirectWrite { files, out: absolute_option(&given, "--out")?, rank_table: absolute_option(&given, "--rank-table")? })
}

/// Every input file of the write is a pinned input of the regeneration, at the same path with the write's digest
/// argument as its pin, and every pinned input is one of them (the writer reads each file by that digest, so a report
/// changed at the same path is refused). `inputs`: (path, pin) of the regeneration's inputs.
fn bind_write_inputs(w: &DirectWrite<'_>, inputs: &[(&str, &str)]) -> Result<(), Refusal> {
    for (o, path, digest) in &w.files {
        let pins: Vec<&str> = inputs.iter().filter(|(p, _)| p == path).map(|(_, s)| *s).collect();
        if pins.as_slice() != [digest.as_str()] {
            return Err(refuse(
                ARGUMENT_PIN_MISMATCH,
                format!("{o} {path} has the digest argument {digest}; the regeneration's inputs at that path are pinned by {pins:?} (exactly that one digest is required)"),
            ));
        }
    }
    if let Some((p, s)) = inputs.iter().find(|(p, _)| !w.files.iter().any(|(_, q, _)| q == p)) {
        return Err(refuse(ARGUMENT_PIN_MISMATCH, format!("the input {p} ({s}) is not an input file of the direct write")));
    }
    Ok(())
}

/// The composition is the write's `--store` and `--producer`: the same path, and the digest argument as its pin.
fn bind_composition(w: &DirectWrite<'_>, store: (&str, &str), producer: (&str, &str)) -> Result<(), Refusal> {
    for (key, option, (path, pin)) in [("store", "--store", store), ("producer", "--producer", producer)] {
        let (p, d) = w.file(option);
        if p != path || d != pin {
            return Err(refuse(
                COMPOSITION_NOT_BOUND,
                format!("the composition's {key} {path} ({pin}) is not the write's {option} {p} with its digest argument {d}"),
            ));
        }
    }
    Ok(())
}

/// The identity of a file on this host: (device, inode).
#[cfg(unix)]
fn file_identity(p: &Path) -> Result<(u64, u64), Refusal> {
    use std::os::unix::fs::MetadataExt as _;
    let m = std::fs::metadata(p).map_err(|e| refuse(MAKER_INPUT, format!("{}: {e}", p.display())))?;
    Ok((m.dev(), m.ino()))
}

/// The identity of a file: not read off unix, so no pre-use record is made there.
#[cfg(not(unix))]
fn file_identity(p: &Path) -> Result<(u64, u64), Refusal> {
    Err(refuse(MAKER_INPUT, format!("{}: file identities (device, inode) are read on unix only", p.display())))
}

/// The second write is SEPARATE, on the resolved paths and the file identities: both regenerated outputs in one
/// resolved directory; that directory neither original's resolved directory nor inside one; no regenerated file the
/// same file (device and inode) as an original or as the other output. A static check: that the directory was created
/// empty for this write is the launcher's word in its receipt ([`second_write_recorded`]).
fn separate_outputs(inp: &MakeInputs<'_>, table: &Output<'_>) -> Result<(), Refusal> {
    let resolve = |what: &str, p: &Path| {
        std::fs::canonicalize(p).map_err(|e| refuse(MAKER_INPUT, format!("{what} {}: {e}", p.display())))
    };
    let doc = resolve("the regenerated document", inp.document)?;
    let again = resolve("the regenerated rank table", table.regenerated)?;
    let model = resolve("the model file", inp.model.path)?;
    let original = resolve("the original rank table", table.original.path)?;
    let not_separate = |d: String| refuse(REGENERATION_NOT_SEPARATE, d);
    let dir = doc.parent().unwrap_or_else(|| Path::new("/"));
    if again.parent() != Some(dir) {
        return Err(not_separate(format!(
            "the second write's document {} and rank table {} are not in one directory",
            doc.display(),
            again.display()
        )));
    }
    for o in [&model, &original] {
        let first = o.parent().unwrap_or_else(|| Path::new("/"));
        if dir.starts_with(first) {
            return Err(not_separate(format!(
                "the second write's directory {} is the first write's directory {} or inside it",
                dir.display(),
                first.display()
            )));
        }
    }
    let ids = [file_identity(&doc)?, file_identity(&again)?, file_identity(&model)?, file_identity(&original)?];
    if ids[0] == ids[1] || ids[2..].contains(&ids[0]) || ids[2..].contains(&ids[1]) {
        return Err(not_separate(format!(
            "a regenerated file is the same file (device, inode) as an original or as the other output: {ids:?} \
             (document, rank table, model, original rank table)"
        )));
    }
    Ok(())
}

/// The launcher's receipt states the second write (its history is the launcher's): exactly one line
/// [`RECEIPT_FRESH_DIR`]`<directory> entries=0`, the directory absolute and resolving to the outputs' directory; and
/// exactly one line [`RECEIPT_WROTE`]`<path> sha256=<hex>` for each of `--out` and `--rank-table`, the path as the
/// arguments give it and the digest the regenerated bytes', and no other such line.
fn second_write_recorded(inp: &MakeInputs<'_>, w: &DirectWrite<'_>, r: &Regenerated) -> Result<(), Refusal> {
    let missing = |d: String| refuse(SECOND_WRITE_NOT_RECORDED, d);
    let receipt = String::from_utf8(read_pinned("the receipt", &inp.receipt)?)
        .map_err(|e| refuse(MAKER_INPUT, format!("the receipt is not UTF-8: {e}")))?;
    let fresh: Vec<&str> = receipt.lines().filter_map(|l| l.strip_prefix(RECEIPT_FRESH_DIR)).collect();
    let [line] = fresh.as_slice() else {
        return Err(missing(format!("the receipt has {} {RECEIPT_FRESH_DIR} lines; exactly one is required", fresh.len())));
    };
    let mut t = line.split_whitespace();
    let (Some(stated), Some("entries=0"), None) = (t.next(), t.next(), t.next()) else {
        return Err(missing(format!("the receipt's line {RECEIPT_FRESH_DIR}{line} is not '<directory> entries=0'")));
    };
    let resolved = std::fs::canonicalize(stated).map_err(|e| missing(format!("{RECEIPT_FRESH_DIR}{stated}: {e}")))?;
    let doc = std::fs::canonicalize(inp.document)
        .map_err(|e| refuse(MAKER_INPUT, format!("the regenerated document {}: {e}", inp.document.display())))?;
    if !Path::new(stated).is_absolute() || doc.parent() != Some(resolved.as_path()) {
        return Err(missing(format!(
            "the receipt's fresh directory {stated} is not absolute or is not the second write's directory {}",
            doc.parent().map(Path::display).map(|d| d.to_string()).unwrap_or_default()
        )));
    }
    let sha_of_role = |role: &str| {
        r.regeneration["outputs"]
            .as_array()
            .and_then(|o| o.iter().find(|x| x["role"] == role))
            .and_then(|x| x["regenerated_sha256"].as_str())
            .unwrap_or_default()
            .to_owned()
    };
    let want = [format!("{} sha256={}", w.out, sha_of_role("document")), format!("{} sha256={}", w.rank_table, sha_of_role("rank_table"))];
    let wrote: Vec<&str> = receipt.lines().filter_map(|l| l.strip_prefix(RECEIPT_WROTE)).collect();
    if wrote.len() != want.len() || want.iter().any(|x| wrote.iter().filter(|y| **y == x.as_str()).count() != 1) {
        return Err(missing(format!("the receipt's {RECEIPT_WROTE} lines are {wrote:?}; exactly {want:?} are required")));
    }
    Ok(())
}

/// The pre-use checks that need no M13-ng (cheap; run first): no sealed plan; a rank table; the second write separate
/// ([`separate_outputs`]); the regeneration ([`regenerate`]); the arguments the direct symbolic write of the order
/// ([`direct_write`]), every file option's digest argument the pin of its input and every input one of them
/// ([`bind_write_inputs`]); the composition the write's `--store` and `--producer` ([`bind_composition`]); the
/// launcher's record of the second write ([`second_write_recorded`]); the producer report (by pin) stating the
/// store's sha256, as the writer requires, and a lower-order solution of this program ([`own_lower`]). Returns the
/// regeneration and the record's `composition` block.
fn prepare_pre_use(inp: &MakeInputs<'_>, composition: &Composition<'_>) -> Result<(Regenerated, Value), Refusal> {
    if let Some(p) = inp.sealed_plan_sha256 {
        return Err(refuse(
            PRE_USE_PLAN_STATED,
            format!("a pre-use record is made before the plan and states no sealed plan; {p} was given (no circular pin)"),
        ));
    }
    let Some(table) = &inp.rank_table else {
        return Err(refuse(MAKER_INPUT, "a pre-use record binds the run model's rank table: its second write and original are required"));
    };
    separate_outputs(inp, table)?;
    let r = regenerate(inp)?;
    let w = direct_write(&r.argv, inp.order)?;
    let paths: Vec<String> = inp.inputs.iter().map(|p| p.path.to_string_lossy().into_owned()).collect();
    let inputs: Vec<(&str, &str)> = paths.iter().zip(&inp.inputs).map(|(p, q)| (p.as_str(), q.sha256)).collect();
    bind_write_inputs(&w, &inputs)?;
    pin_ok("the composition's store", &composition.store)?;
    pin_ok("the composition's producer", &composition.producer)?;
    let store = composition.store.path.to_string_lossy();
    let producer = composition.producer.path.to_string_lossy();
    bind_composition(&w, (&*store, composition.store.sha256), (&*producer, composition.producer.sha256))?;
    second_write_recorded(inp, &w, &r)?;
    let report: Value = serde_json::from_slice(&read_pinned("the composition's producer", &composition.producer)?)
        .map_err(|e| refuse(COMPOSITION_NOT_BOUND, format!("the composition's producer {producer} is not JSON: {e}")))?;
    if report["store"]["sha256"].as_str() != Some(composition.store.sha256) {
        return Err(refuse(
            COMPOSITION_NOT_BOUND,
            format!("the composition's producer {producer} states the store sha256 {}; the store is {}", report["store"]["sha256"], composition.store.sha256),
        ));
    }
    own_lower(&format!("the composition's producer {producer}"), &report["provenance"])?;
    let block = json!({
        "store": {"path": store, "sha256": composition.store.sha256},
        "producer": {"path": producer, "sha256": composition.producer.sha256},
    });
    Ok((r, block))
}

/// The pre-launch result must be of the record's model bytes, composition store, port model and order, on the direct
/// composition of that order (its provenance's producer, the writer's maximum `order - 1`).
fn bind_pre_launch(
    inp: &MakeInputs<'_>,
    composition: &Composition<'_>,
    launch: &crate::m13_ng::PreLaunch,
) -> Result<(), Refusal> {
    let direct = crate::m13_ng::direct_composition_producer();
    let have = (
        launch.model_sha256(),
        launch.composition_sha256(),
        launch.port_model(),
        launch.consuming_order(),
        launch.provenance_producer(),
        launch.writer_max_loop_order(),
    );
    let want = (
        inp.model.sha256,
        composition.store.sha256,
        inp.port_model,
        inp.order,
        direct.as_str(),
        inp.order.saturating_sub(1),
    );
    if have != want {
        return Err(refuse(
            PRE_LAUNCH_NOT_BOUND,
            format!("the pre-launch M13-ng is of (model, composition, port, order, provenance, writer maximum) {have:?}; the record is of {want:?}"),
        ));
    }
    Ok(())
}

/// MAKES the pre-use record of one run model from its regeneration evidence (a second write into a new directory,
/// [`regenerate`]'s checks), its c-composition ([`Composition`]) and M13-ng's pre-launch result `launch`
/// ([`crate::m13_ng::pre_launch`], which only that function constructs), bound to the same model bytes, composition,
/// port model and order. Returns the record's bytes: its canonical JSON and one newline. [`make_pre_use_checked`] runs
/// the pre-launch stages itself.
///
/// # Errors
///
/// The maker's refusals, by name; [`PRE_USE_PLAN_STATED`], [`REGENERATION_NOT_SEPARATE`], [`NOT_DIRECT_WRITE`],
/// [`ARGUMENT_PIN_MISMATCH`], [`COMPOSITION_NOT_BOUND`], [`SECOND_WRITE_NOT_RECORDED`], [`PRE_LAUNCH_NOT_BOUND`],
/// [`LOWER_SOLUTION_NOT_READABLE`].
pub fn make_pre_use(
    inp: &MakeInputs<'_>,
    composition: &Composition<'_>,
    launch: &crate::m13_ng::PreLaunch,
) -> Result<Vec<u8>, Refusal> {
    let (r, block) = prepare_pre_use(inp, composition)?;
    bind_pre_launch(inp, composition, launch)?;
    Ok(pre_use_bytes(inp, r, block, launch))
}

/// [`make_pre_use`] with M13-ng's pre-launch stages run here, after the cheap checks: the run model and the
/// composition store re-read by their pins, the port model of the consuming order as the direct step builds it
/// ([`crate::classes::step_model`] at the record's order, no margin), then [`crate::m13_ng::pre_launch`]. A refusal of
/// the stages writes no record. Only for a port model and order that need the record ([`pre_use_required`]: a
/// symbolic port at an order of 3 or higher); any other combination is unsupported and refused first.
///
/// # Errors
///
/// As [`make_pre_use`]; [`MAKER_INPUT`] (an unknown port model), [`PRE_USE_UNSUPPORTED`]; [`PRE_LAUNCH_REFUSED`] with
/// the stage's own name in the detail.
pub fn make_pre_use_checked(inp: &MakeInputs<'_>, composition: &Composition<'_>) -> Result<Vec<u8>, Refusal> {
    let symbolic = port_is_symbolic(inp.port_model)?;
    if !pre_use_required(symbolic, inp.order) {
        return Err(refuse(
            PRE_USE_UNSUPPORTED,
            format!(
                "the port model {:?} (symbolic {symbolic}) at order {}: no reader reads a pre-use record for it (a new symbolic run at an order of 3 or higher only)",
                inp.port_model, inp.order
            ),
        ));
    }
    let (r, block) = prepare_pre_use(inp, composition)?;
    let text = |what: &str, p: &Pinned<'_>| -> Result<String, Refusal> {
        String::from_utf8(read_pinned(what, p)?).map_err(|e| refuse(MAKER_INPUT, format!("{what} is not UTF-8: {e}")))
    };
    let model_text = text("the model file", &inp.model)?;
    let composition_text = text("the composition store", &composition.store)?;
    let (spec, _) = crate::classes::step_model(inp.port_model, inp.order, None)
        .map_err(|e| refuse(MAKER_INPUT, format!("the port model {:?} at order {}: {e}", inp.port_model, inp.order)))?;
    let launch = crate::m13_ng::pre_launch(&spec, &model_text, &composition_text, inp.order)
        .map_err(|e| refuse(PRE_LAUNCH_REFUSED, format!("[{}] {}", e.name, e.detail)))?;
    bind_pre_launch(inp, composition, &launch)?;
    Ok(pre_use_bytes(inp, r, block, &launch))
}

/// The pre-use record's bytes (canonical JSON and one newline).
fn pre_use_bytes(inp: &MakeInputs<'_>, r: Regenerated, composition: Value, launch: &crate::m13_ng::PreLaunch) -> Vec<u8> {
    let record = json!({
        "schema": SCHEMA,
        "kind": KIND_PRE_USE,
        "model": {"sha256": inp.model.sha256, "bytes": r.model_len},
        "port_model": inp.port_model,
        "order": inp.order,
        "sealed_run": {"plan_sha256": Value::Null},
        "regeneration": r.regeneration,
        "composition": composition,
        "pre_launch_m13_ng": launch.report(),
        "limits": inp.limits,
        "made_by": {"tool": MAKER, "build_commit": crate::build_identity::build_commit()},
    });
    let mut bytes = crate::index_model::canonical_json_bytes(&record);
    bytes.push(b'\n');
    bytes
}

// ------------------------------------------------------------------------------------------------- the check

fn object<'v>(v: &'v Value, what: &str, want: &[&str]) -> Result<&'v Map<String, Value>, Refusal> {
    let o = v.as_object().ok_or_else(|| refuse(RECORD_MALFORMED, format!("{what} is not an object")))?;
    if let Some(k) = want.iter().find(|k| !o.contains_key(**k)) {
        return Err(refuse(RECORD_MALFORMED, format!("{what} has no key {k:?}")));
    }
    if let Some(k) = o.keys().find(|k| !want.contains(&k.as_str())) {
        return Err(refuse(RECORD_MALFORMED, format!("{what} has the key {k:?}, not one of {want:?}")));
    }
    Ok(o)
}

fn string<'v>(o: &'v Map<String, Value>, what: &str, k: &str) -> Result<&'v str, Refusal> {
    o[k].as_str().ok_or_else(|| refuse(RECORD_MALFORMED, format!("{what}.{k} is not a string")))
}

fn sha<'v>(o: &'v Map<String, Value>, what: &str, k: &str) -> Result<&'v str, Refusal> {
    let s = string(o, what, k)?;
    if hex(s, 64) { Ok(s) } else { Err(refuse(RECORD_MALFORMED, format!("{what}.{k} {s:?} is not a sha256"))) }
}

fn count(o: &Map<String, Value>, what: &str, k: &str) -> Result<u64, Refusal> {
    o[k].as_u64().ok_or_else(|| refuse(RECORD_MALFORMED, format!("{what}.{k} is not a count")))
}

/// What the step binds of an admitted record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Admitted {
    /// The record's pin.
    pub pin: String,
    /// The report the step writes into its output (`model_admission_record`).
    pub report: Value,
}

/// CHECKS a retrospective record against the model bytes the step verified against its plan's digest, the step's
/// port model and order, and the step's plan pin: the pin; the canonical bytes (the canonical JSON and one newline);
/// every key at every level present and no other; the schema and the kind; `model.sha256` and `model.bytes` of
/// `model_bytes`; the port model and the order; `sealed_run.plan_sha256`, when stated, the step's `plan_sha256`; the
/// writer's exit 0 and every output byte-equal (the document's original the model's sha256). Nothing is re-derived:
/// the regeneration is the maker's, bound by the record's digests.
///
/// # Errors
///
/// The check's refusals, by name.
#[allow(clippy::too_many_lines)]
pub fn check_retrospective(
    record: &[u8],
    pin: &str,
    model_bytes: &[u8],
    port_model: &str,
    order: u32,
    plan_sha256: &str,
) -> Result<Admitted, Refusal> {
    if !hex(pin, 64) {
        return Err(refuse(RECORD_NOT_THE_PIN, format!("the pin {pin:?} is not a sha256")));
    }
    let got = crate::certificate::sha256_hex(record);
    if got != pin {
        return Err(refuse(RECORD_NOT_THE_PIN, format!("the record's bytes have sha256 {got}; the pin is {pin}")));
    }
    let v: Value =
        serde_json::from_slice(record).map_err(|e| refuse(RECORD_MALFORMED, format!("the record is not JSON: {e}")))?;
    let mut canonical = crate::index_model::canonical_json_bytes(&v);
    canonical.push(b'\n');
    if canonical != record {
        return Err(refuse(RECORD_MALFORMED, "the record's bytes are not its canonical JSON and one newline"));
    }
    let top = object(
        &v,
        "the record",
        &["schema", "kind", "model", "port_model", "order", "sealed_run", "regeneration", "limits", "made_by"],
    )?;
    let schema = string(top, "the record", "schema")?;
    let kind = string(top, "the record", "kind")?;
    if schema != SCHEMA || kind != KIND_RETROSPECTIVE {
        return Err(refuse(RECORD_KIND, format!("schema {schema:?}, kind {kind:?}: only {SCHEMA} {KIND_RETROSPECTIVE} is admitted")));
    }
    let model = object(&top["model"], "model", &["sha256", "bytes"])?;
    let model_sha = sha(model, "model", "sha256")?;
    let model_len = count(model, "model", "bytes")?;
    let have = crate::certificate::sha256_hex(model_bytes);
    if model_sha != have || model_len != model_bytes.len() as u64 {
        return Err(refuse(
            FOREIGN_MODEL,
            format!("the record is of the model {model_sha} ({model_len} bytes); the step read {have} ({} bytes)", model_bytes.len()),
        ));
    }
    let port = string(top, "the record", "port_model")?;
    let at = count(top, "the record", "order")?;
    if port != port_model || at != u64::from(order) {
        return Err(refuse(
            FOREIGN_PORT_OR_ORDER,
            format!("the record binds the port model {port:?} at order {at}; the step is {port_model:?} at order {order}"),
        ));
    }
    let sealed = object(&top["sealed_run"], "sealed_run", &["plan_sha256"])?;
    let sealed_plan = match &sealed["plan_sha256"] {
        Value::Null => None,
        _ => Some(sha(sealed, "sealed_run", "plan_sha256")?),
    };
    if let Some(p) = sealed_plan
        && p != plan_sha256
    {
        return Err(refuse(SEALED_RUN_MISMATCH, format!("the record states the sealed plan {p}; the step's plan is {plan_sha256}")));
    }
    let g = check_regeneration(&top["regeneration"], model_sha)?;
    let limits = top["limits"]
        .as_array()
        .filter(|a| a.iter().all(Value::is_string))
        .ok_or_else(|| refuse(RECORD_MALFORMED, "limits is not a list of strings"))?;
    let made = object(&top["made_by"], "made_by", &["tool", "build_commit"])?;
    string(made, "made_by", "tool")?;
    string(made, "made_by", "build_commit")?;
    let report = json!({
        "pin": pin,
        "kind": KIND_RETROSPECTIVE,
        "model_sha256": model_sha,
        "port_model": port,
        "order": at,
        "sealed_plan_sha256": sealed_plan,
        "writer": {"binary_sha256": g.writer_sha, "commit": g.commit},
        "arguments_sha256": g.args_sha,
        "outputs": g.outputs,
        "limits": limits,
        "statement": STATEMENT,
    });
    Ok(Admitted { pin: pin.to_owned(), report })
}

/// The `regeneration` block a check read ([`check_regeneration`]).
struct CheckedRegeneration<'v> {
    writer_sha: &'v str,
    commit: &'v str,
    args_sha: &'v str,
    argv: &'v [Value],
    inputs: &'v [Value],
    outputs: &'v Vec<Value>,
}

/// The check of a record's `regeneration` block, shared by both kinds (the body of [`check_retrospective`] before the
/// pre-use kind; moved, not changed): every key present and no other, the writer's digest and commit, the arguments,
/// the digests, the exit 0, the inputs, every output byte-equal, the document's original the model `model_sha`,
/// exactly one document and at most one rank table.
fn check_regeneration<'v>(regeneration: &'v Value, model_sha: &str) -> Result<CheckedRegeneration<'v>, Refusal> {
    let regen = object(
        regeneration,
        "regeneration",
        &["writer", "arguments", "exit", "receipt_sha256", "write_log_sha256", "script_sha256", "inputs", "outputs"],
    )?;
    let writer = object(&regen["writer"], "regeneration.writer", &["binary_sha256", "binary_bytes", "commit"])?;
    let writer_sha = sha(writer, "regeneration.writer", "binary_sha256")?;
    count(writer, "regeneration.writer", "binary_bytes")?;
    let commit = string(writer, "regeneration.writer", "commit")?;
    if !hex(commit, 40) {
        return Err(refuse(RECORD_MALFORMED, format!("regeneration.writer.commit {commit:?} is not 40 hexadecimal digits")));
    }
    let args = object(&regen["arguments"], "regeneration.arguments", &["sha256", "argv"])?;
    let args_sha = sha(args, "regeneration.arguments", "sha256")?;
    let argv = args["argv"]
        .as_array()
        .filter(|a| a.len() >= 2 && a.iter().all(Value::is_string))
        .ok_or_else(|| refuse(RECORD_MALFORMED, "regeneration.arguments.argv is not a list of at least two strings"))?;
    for k in ["receipt_sha256", "write_log_sha256", "script_sha256"] {
        sha(regen, "regeneration", k)?;
    }
    if regen["exit"].as_u64() != Some(0) {
        return Err(refuse(NOT_REGENERATED, format!("regeneration.exit is {}, not 0", regen["exit"])));
    }
    let inputs = regen["inputs"]
        .as_array()
        .ok_or_else(|| refuse(RECORD_MALFORMED, "regeneration.inputs is not a list"))?;
    for (k, i) in inputs.iter().enumerate() {
        let o = object(i, &format!("regeneration.inputs[{k}]"), &["path", "sha256", "bytes"])?;
        string(o, "an input", "path")?;
        sha(o, "an input", "sha256")?;
        count(o, "an input", "bytes")?;
    }
    let outputs = regen["outputs"]
        .as_array()
        .ok_or_else(|| refuse(RECORD_MALFORMED, "regeneration.outputs is not a list"))?;
    let mut roles = Vec::with_capacity(outputs.len());
    for (k, x) in outputs.iter().enumerate() {
        let what = format!("regeneration.outputs[{k}]");
        let o = object(x, &what, &["role", "regenerated_sha256", "original_sha256", "bytes", "byte_equal"])?;
        let role = string(o, &what, "role")?;
        let (a, b) = (sha(o, &what, "regenerated_sha256")?, sha(o, &what, "original_sha256")?);
        count(o, &what, "bytes")?;
        if o["byte_equal"] != Value::Bool(true) || a != b {
            return Err(refuse(NOT_REGENERATED, format!("{what} ({role}) is not byte-equal: {a} against {b}")));
        }
        if role == "document" && b != model_sha {
            return Err(refuse(NOT_REGENERATED, format!("{what}: the document's original {b} is not the model {model_sha}")));
        }
        if role != "document" && role != "rank_table" {
            return Err(refuse(RECORD_MALFORMED, format!("{what}: role {role:?} is not document or rank_table")));
        }
        roles.push(role.to_owned());
    }
    if roles.iter().filter(|r| *r == "document").count() != 1 || roles.iter().filter(|r| *r == "rank_table").count() > 1 {
        return Err(refuse(NOT_REGENERATED, format!("the outputs' roles are {roles:?}: exactly one document, at most one rank table")));
    }
    Ok(CheckedRegeneration { writer_sha, commit, args_sha, argv, inputs, outputs })
}

// ------------------------------------------------------------------------------------ the pre-use check

/// What a reader that opens a run model checks a pre-use record against ([`check_pre_use`]): the model's bytes the
/// reader verified and is about to load, the reader's port model and order (never the record's), and the rank table's
/// bytes when the reader holds them (`None`: not compared by this reader, stated in the report).
#[derive(Clone, Copy, Debug)]
pub struct PreUseSubject<'a> {
    /// The run model's bytes the reader is about to load.
    pub model_bytes: &'a [u8],
    /// The reader's port model.
    pub port_model: &'a str,
    /// The reader's order (the run's).
    pub order: u32,
    /// The run's rank table's bytes, when the reader holds them.
    pub rank_table_bytes: Option<&'a [u8]>,
}

fn sha_of<'v>(v: &'v Value, what: &str) -> Result<&'v str, Refusal> {
    v.as_str().filter(|s| hex(s, 64)).ok_or_else(|| refuse(RECORD_MALFORMED, format!("{what} is not a sha256")))
}

/// THE CHECK of a pre-use record, the one function every reader of a new symbolic run model at an order >= 3 calls
/// ([`pre_use_required`]): the pin; the canonical bytes; every key ([`PRE_USE_KEYS`] at the top) present and no other;
/// the schema and the kind [`KIND_PRE_USE`]; `model` of `subject.model_bytes`; the port model and the order the
/// reader's; no sealed plan; the regeneration as the retrospective check reads it, with a rank table, and the reader's
/// rank table bytes (when given) the rank table's original; the arguments the direct symbolic write of the reader's
/// order ([`NOT_DIRECT_WRITE`]), every file option's digest argument the pin of its recorded input and every recorded
/// input one of them; the composition (store and producer) the write's `--store` and `--producer` with their digest
/// arguments; the pre-launch `m13_ng` evidence (`pre_launch_m13_ng`, [`crate::m13_ng::PreLaunch::report`]'s keys)
/// passed, unbound, of the record's model bytes, composition store, port model and order, on the direct composition of
/// that order (its provenance and the writer's maximum), of a lower-order solution of this program. Nothing is
/// re-derived: the regeneration and the pre-launch stages are the maker's, bound by the record's digests; the separation of the second
/// write on the file system and its history are the maker's and the launcher's (the record holds no original path). Not
/// the plan pin nor the step's arm: their callers compare the pin they hold with the returned [`Admitted::pin`]. Not
/// the composition against a trusted one: [`check_pre_use_anchored`] adds it.
///
/// # Errors
///
/// [`RECORD_NOT_THE_PIN`], [`RECORD_MALFORMED`], [`RECORD_KIND`], [`FOREIGN_MODEL`], [`FOREIGN_PORT_OR_ORDER`],
/// [`PRE_USE_PLAN_STATED`], [`NOT_REGENERATED`], [`FOREIGN_RANK_TABLE`], [`NOT_DIRECT_WRITE`],
/// [`ARGUMENT_PIN_MISMATCH`], [`COMPOSITION_NOT_BOUND`], [`PRE_LAUNCH_NOT_BOUND`], [`LOWER_SOLUTION_NOT_READABLE`].
#[allow(clippy::too_many_lines)]
pub fn check_pre_use(record: &[u8], pin: &str, subject: &PreUseSubject<'_>) -> Result<Admitted, Refusal> {
    if !hex(pin, 64) {
        return Err(refuse(RECORD_NOT_THE_PIN, format!("the pin {pin:?} is not a sha256")));
    }
    let got = crate::certificate::sha256_hex(record);
    if got != pin {
        return Err(refuse(RECORD_NOT_THE_PIN, format!("the record's bytes have sha256 {got}; the pin is {pin}")));
    }
    let v: Value =
        serde_json::from_slice(record).map_err(|e| refuse(RECORD_MALFORMED, format!("the record is not JSON: {e}")))?;
    let mut canonical = crate::index_model::canonical_json_bytes(&v);
    canonical.push(b'\n');
    if canonical != record {
        return Err(refuse(RECORD_MALFORMED, "the record's bytes are not its canonical JSON and one newline"));
    }
    // the kind before the key set: a retrospective record offered here is refused by its kind
    let kind = v.get("kind").and_then(Value::as_str).unwrap_or_default();
    let schema = v.get("schema").and_then(Value::as_str).unwrap_or_default();
    if schema != SCHEMA || kind != KIND_PRE_USE {
        return Err(refuse(RECORD_KIND, format!("schema {schema:?}, kind {kind:?}: only {SCHEMA} {KIND_PRE_USE} is admitted here")));
    }
    let top = object(&v, "the record", &PRE_USE_KEYS)?;
    let model = object(&top["model"], "model", &["sha256", "bytes"])?;
    let model_sha = sha(model, "model", "sha256")?;
    let model_len = count(model, "model", "bytes")?;
    let have = crate::certificate::sha256_hex(subject.model_bytes);
    if model_sha != have || model_len != subject.model_bytes.len() as u64 {
        return Err(refuse(
            FOREIGN_MODEL,
            format!("the record is of the model {model_sha} ({model_len} bytes); the reader holds {have} ({} bytes)", subject.model_bytes.len()),
        ));
    }
    let port = string(top, "the record", "port_model")?;
    let at = count(top, "the record", "order")?;
    if port != subject.port_model || at != u64::from(subject.order) {
        return Err(refuse(
            FOREIGN_PORT_OR_ORDER,
            format!("the record binds the port model {port:?} at order {at}; the reader is {:?} at order {}", subject.port_model, subject.order),
        ));
    }
    let sealed = object(&top["sealed_run"], "sealed_run", &["plan_sha256"])?;
    if !sealed["plan_sha256"].is_null() {
        return Err(refuse(PRE_USE_PLAN_STATED, format!("the pre-use record states the sealed plan {}; it is made before the plan", sealed["plan_sha256"])));
    }
    let g = check_regeneration(&top["regeneration"], model_sha)?;
    // the rank table: required, and the reader's bytes (when given) its original
    let table = g
        .outputs
        .iter()
        .find(|o| o["role"] == "rank_table")
        .ok_or_else(|| refuse(NOT_REGENERATED, "a pre-use record binds the run model's rank table: no rank_table output"))?;
    let table_sha = sha_of(&table["original_sha256"], "the rank table's original_sha256")?;
    let table_len = table["bytes"].as_u64().ok_or_else(|| refuse(RECORD_MALFORMED, "the rank table's bytes is not a count"))?;
    if let Some(t) = subject.rank_table_bytes {
        let h = crate::certificate::sha256_hex(t);
        if h != table_sha || table_len != t.len() as u64 {
            return Err(refuse(
                FOREIGN_RANK_TABLE,
                format!("the record binds the rank table {table_sha} ({table_len} bytes); the reader holds {h} ({} bytes)", t.len()),
            ));
        }
    }
    // the write: the direct symbolic write of the reader's order, every file option's digest argument the pin of its
    // recorded input, and every recorded input one of them
    let argv: Vec<String> = g.argv.iter().filter_map(|a| a.as_str().map(str::to_owned)).collect();
    let w = direct_write(&argv, subject.order)?;
    let inputs: Vec<(&str, &str)> = g
        .inputs
        .iter()
        .map(|i| (i["path"].as_str().unwrap_or_default(), i["sha256"].as_str().unwrap_or_default()))
        .collect();
    bind_write_inputs(&w, &inputs)?;
    // the composition: the write's --store and --producer, path and digest argument
    let comp = object(&top["composition"], "composition", &["store", "producer"])?;
    let mut pins = Vec::with_capacity(2);
    let mut composition = Map::new();
    for key in ["store", "producer"] {
        let what = format!("composition.{key}");
        let c = object(&comp[key], &what, &["path", "sha256"])?;
        let (path, h) = (string(c, &what, "path")?, sha(c, &what, "sha256")?);
        pins.push((path, h));
        composition.insert(key.to_owned(), json!({"path": path, "sha256": h}));
    }
    bind_composition(&w, pins[0], pins[1])?;
    let store_sha = pins[0].1;
    // the pre-launch M13-ng evidence: passed, unbound, of this model, this direct composition of the order, port, order
    let what = "pre_launch_m13_ng";
    let p = object(&top[what], what, &crate::m13_ng::PRE_LAUNCH_KEYS)?;
    let bound_to = (
        p["check"].as_str(),
        p["bound"].as_bool(),
        p["model_sha256"].as_str(),
        p["composition_sha256"].as_str(),
        p["port_model"].as_str(),
        p["consuming_order"].as_u64(),
    );
    let want = (
        Some(crate::m13_ng::PRE_LAUNCH_CHECK),
        Some(false),
        Some(model_sha),
        Some(store_sha),
        Some(port),
        Some(at),
    );
    // before the provenance is compared, so that the refusal says what is missing
    own_lower("the record", &p["composition_provenance"])?;
    let provenance = json!({
        "producer": crate::m13_ng::direct_composition_producer(),
        "order": at,
        "writer_max_loop_order": at.saturating_sub(1),
    });
    if bound_to != want || p["composition_provenance"] != provenance {
        return Err(refuse(
            PRE_LAUNCH_NOT_BOUND,
            format!(
                "{what} states (check, bound, model, composition, port, order) {bound_to:?} and the provenance {}; the record is of {want:?} and the provenance {provenance}",
                p["composition_provenance"]
            ),
        ));
    }
    let strings = |k: &str| p[k].as_array().filter(|a| !a.is_empty() && a.iter().all(Value::is_string)).is_some();
    let values = object(&p["values"], "pre_launch_m13_ng.values", &["groups", "digest"])?;
    count(values, "pre_launch_m13_ng.values", "groups")?;
    sha(values, "pre_launch_m13_ng.values", "digest")?;
    if !strings("operators")
        || !strings("statement")
        || p["expected_groups"].as_u64().is_none()
        || p["written_groups"].as_u64().is_none()
        || !p["propagator_gate_run"].is_boolean()
        || !p["states"].is_string()
    {
        return Err(refuse(RECORD_MALFORMED, format!("{what}: a key is mistyped (operators and statement non-empty lists of strings, counts, a boolean, a text)")));
    }
    let limits = top["limits"]
        .as_array()
        .filter(|a| a.iter().all(Value::is_string))
        .ok_or_else(|| refuse(RECORD_MALFORMED, "limits is not a list of strings"))?;
    let made = object(&top["made_by"], "made_by", &["tool", "build_commit"])?;
    string(made, "made_by", "tool")?;
    string(made, "made_by", "build_commit")?;
    let report = json!({
        "pin": pin,
        "kind": KIND_PRE_USE,
        "model_sha256": model_sha,
        "port_model": port,
        "order": at,
        "rank_table": {"sha256": table_sha, "bytes": table_len, "compared_by_reader": subject.rank_table_bytes.is_some()},
        "composition": composition,
        "writer": {"binary_sha256": g.writer_sha, "commit": g.commit},
        "arguments_sha256": g.args_sha,
        "outputs": g.outputs,
        "pre_launch_m13_ng": top[what],
        "limits": limits,
        "statement": STATEMENT_PRE_USE,
    });
    Ok(Admitted { pin: pin.to_owned(), report })
}

/// [`check_pre_use_anchored`] on the record FILE `path`: its bytes read once, then checked against `pin`, `subject` and
/// the reader's trusted composition `anchor` (`None`: none stated, refused [`COMPOSITION_ANCHOR_OWED`] after the
/// record's own check). This is the route of every reader that opens the run model for work (the plan writer, the
/// dropped-classes and plan3 checks, the runner, its workers, its DOT writer and gate).
///
/// # Errors
///
/// [`RECORD_UNREADABLE`]; [`check_pre_use_anchored`]'s.
pub fn read_and_check_pre_use(
    path: &Path,
    pin: &str,
    subject: &PreUseSubject<'_>,
    anchor: Option<CompositionAnchor<'_>>,
) -> Result<Admitted, Refusal> {
    let bytes = std::fs::read(path).map_err(|e| refuse(RECORD_UNREADABLE, format!("{}: {e}", path.display())))?;
    check_pre_use_anchored(&bytes, pin, subject, anchor)
}

/// THE ANCHORED CHECK of a pre-use record: [`check_pre_use`] first (its refusals by their names), then the composition
/// the record names against the reader's TRUSTED composition `anchor`, a digest held outside the record (the record
/// never selects its own trust anchor):
/// - none stated, or not a sha256: [`COMPOSITION_ANCHOR_OWED`];
/// - the record's composition producer report is not the trusted digest: [`COMPOSITION_NOT_ANCHORED`] (a record
///   rewritten to name a replacement producer report, or a replacement store and report, whatever its internal digests
///   state; under both anchors);
/// - [`CompositionAnchor::BeforeSeal`] only: the recorded arguments are the arguments the record's digest pins
///   ([`NOT_REGENERATED`]); the report is read at the record's path BY THE TRUSTED DIGEST and its store by the
///   report's digest, both the direct composition of the record's order ([`composition_files`]:
///   [`COMPOSITION_NOT_ANCHORED`]), of a lower-order solution of this program ([`LOWER_SOLUTION_NOT_READABLE`]). The
///   admitted report gains `composition_anchor` (what was bound);
/// - [`CompositionAnchor::Sealed`]: no file of the maker is read; the report states `files_read` false.
///
/// M13-ng's value check is unchanged: the maker runs its stages on the model against the composition store
/// ([`make_pre_use_checked`]) and the record binds their evidence ([`check_pre_use`]); the consuming step's own bound
/// M13-ng stays mandatory. Equal values establish no origin: the origin is the trusted digest's.
///
/// # Errors
///
/// [`check_pre_use`]'s; [`COMPOSITION_ANCHOR_OWED`], [`COMPOSITION_NOT_ANCHORED`], [`NOT_REGENERATED`],
/// [`LOWER_SOLUTION_NOT_READABLE`].
pub fn check_pre_use_anchored(
    record: &[u8],
    pin: &str,
    subject: &PreUseSubject<'_>,
    anchor: Option<CompositionAnchor<'_>>,
) -> Result<Admitted, Refusal> {
    let mut admitted = check_pre_use(record, pin, subject)?;
    let Some(anchor) = anchor else {
        return Err(refuse(
            COMPOSITION_ANCHOR_OWED,
            "the reader states no trusted composition (the sha256 of the composition's producer report, given outside the record: --composition-producer-sha256, [backend] model_admission.composition_producer_sha256)",
        ));
    };
    let trusted = anchor.producer_sha256();
    if !hex(trusted, 64) {
        return Err(refuse(COMPOSITION_ANCHOR_OWED, format!("the trusted composition {trusted:?} is not a sha256")));
    }
    let named = admitted.report["composition"]["producer"]["sha256"].as_str().unwrap_or_default().to_owned();
    if named != trusted {
        return Err(refuse(
            COMPOSITION_NOT_ANCHORED,
            format!("the record names the composition producer report {named}; the trusted composition (stated outside the record) is {trusted}"),
        ));
    }
    let block = match anchor {
        CompositionAnchor::Sealed(_) => json!({"phase": "sealed", "producer_sha256": trusted, "files_read": false}),
        CompositionAnchor::BeforeSeal(_) => {
            let v: Value = serde_json::from_slice(record)
                .map_err(|e| refuse(RECORD_MALFORMED, format!("the record is not JSON: {e}")))?;
            arguments_digest(&v["regeneration"]["arguments"])?;
            let mut b = composition_files(&admitted, subject.order)?;
            b["phase"] = Value::from("before_seal");
            b
        }
    };
    admitted.report["composition_anchor"] = block;
    Ok(admitted)
}

/// The recorded arguments are the ones their digest pins: `sha256` is the digest of `argv` joined by newlines, with or
/// without one final newline (the maker splits the arguments file so, [`regenerate`]).
fn arguments_digest(arguments: &Value) -> Result<(), Refusal> {
    let argv: Vec<&str> = arguments["argv"].as_array().map(|a| a.iter().filter_map(Value::as_str).collect()).unwrap_or_default();
    let text = argv.join("\n");
    let with = crate::certificate::sha256_hex(format!("{text}\n").as_bytes());
    let without = crate::certificate::sha256_hex(text.as_bytes());
    let stated = arguments["sha256"].as_str().unwrap_or_default();
    if stated != with && stated != without {
        return Err(refuse(
            NOT_REGENERATED,
            format!("regeneration.arguments.sha256 is {stated}; the recorded argv's digest is {with} (or {without} without the final newline)"),
        ));
    }
    Ok(())
}

/// The trusted composition's files before the seal ([`check_pre_use_anchored`]): the producer report at the record's
/// path by the trusted digest (the admitted `composition.producer.sha256`, already the trusted one), its store by the
/// report's digest, and the pair the DIRECT composition of `order` (`direct_closing::composing`'s report and
/// `direct_closing::compose`'s store provenance): the report passed; the report's producer
/// [`crate::direct_closing::PRODUCER`] and the store's [`crate::m13_ng::direct_composition_producer`]; both of `order`,
/// of one target at least `order`, of one direct option; the lower's store and producer report stated once by both, and
/// computed by this program ([`own_lower`]). Returns the block the admitted report states.
fn composition_files(admitted: &Admitted, order: u32) -> Result<Value, Refusal> {
    use crate::direct::OPTION_FIELD;
    let not = |d: String| refuse(COMPOSITION_NOT_ANCHORED, d);
    let comp = &admitted.report["composition"];
    let file = |key: &str| (comp[key]["path"].as_str().unwrap_or_default().to_owned(), comp[key]["sha256"].as_str().unwrap_or_default().to_owned());
    let ((rp, rs), (sp, ss)) = (file("producer"), file("store"));
    let read = |what: &str, path: &str, sha256: &str| {
        read_pinned(what, &Pinned { path: Path::new(path), sha256 }).map_err(|r| not(format!("[{}] {}", r.name, r.detail)))
    };
    let report: Value = serde_json::from_slice(&read("the trusted composition's producer report", rp.as_str(), rs.as_str())?)
        .map_err(|e| not(format!("the trusted composition's producer report {rp} is not JSON: {e}")))?;
    if report["store"]["sha256"].as_str() != Some(ss.as_str()) {
        return Err(not(format!("the trusted composition's producer report states the store {}; the record's store is {ss}", report["store"]["sha256"])));
    }
    let doc: Value = serde_json::from_slice(&read("the composition store", sp.as_str(), ss.as_str())?)
        .map_err(|e| not(format!("the composition store {sp} is not JSON: {e}")))?;
    let (prov, store_prov) = (&report["provenance"], &doc["header"]["provenance"]);
    let at = Value::from(order);
    let sha = |v: &Value| v.as_str().is_some_and(|s| hex(s, 64));
    let target = prov["target"].as_u64().unwrap_or(0);
    let mut bad = Vec::new();
    for (what, ok) in [
        ("the report passed", report["pass"] == Value::Bool(true)),
        ("the report's producer the direct closing", prov["producer"] == crate::direct_closing::PRODUCER),
        ("the store's producer the direct composer", store_prov["producer"] == crate::m13_ng::direct_composition_producer().as_str()),
        ("the report of the record's order", report["order"] == at && prov["order"] == at),
        ("the store of the record's order", store_prov["order"] == at),
        ("one target at least the order", target >= u64::from(order) && report["target"] == prov["target"] && store_prov["target"] == prov["target"]),
        ("one direct option", crate::direct::option_from_json(&prov[OPTION_FIELD]).is_ok() && store_prov[OPTION_FIELD] == prov[OPTION_FIELD]),
        ("the lower's store stated once", sha(&prov["lower_store_sha256"]) && store_prov["lower_store_sha256"] == prov["lower_store_sha256"]),
        (
            "the lower's producer report stated once",
            sha(&prov["producer_report_sha256"]) && store_prov["producer_report_sha256"] == prov["producer_report_sha256"],
        ),
    ] {
        if !ok {
            bad.push(what);
        }
    }
    if !bad.is_empty() {
        return Err(not(format!("the trusted composition ({rp}, {sp}) is not the direct composition of order {order}: not {}", bad.join(", not "))));
    }
    own_lower("the trusted composition's producer report", prov)?;
    own_lower("the trusted composition's store", store_prov)?;
    Ok(json!({
        "producer_sha256": rs,
        "producer": {"path": rp, "sha256": rs},
        "store": {"path": sp, "sha256": ss},
        "files_read": true,
        "order": order,
        "target": target,
        OPTION_FIELD: prov[OPTION_FIELD],
        "lower": {"store_sha256": prov["lower_store_sha256"], "producer_report_sha256": prov["producer_report_sha256"]},
    }))
}

// ------------------------------------------------------------------------------------- the step's target rule

/// The orders sealed before the pre-use wiring (1 and 2): the only orders a retrospective record may re-close, each
/// below the target. Every higher order stays on the pre-use route at EVERY target (a larger target alone never
/// turns a new run into a sealed lower order). No model is named.
pub const SEALED_LOWER_ORDERS: std::ops::RangeInclusive<u32> = 1..=2;

/// What a direct step does with a model admission record (the contract's rule table).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rule {
    /// A numeric model, or a target below 3: no record is read (the path unchanged); one given is refused.
    NotRead,
    /// A symbolic model at a target of at least 3, a sealed lower order ([`SEALED_LOWER_ORDERS`]) below the target
    /// (its re-closure): a retrospective record is REQUIRED.
    Retrospective,
    /// A symbolic model at a target of at least 3, any other order (an order >= 3 at any target, or the target: a new
    /// run): its PRE-USE record is required ([`admit_at`]: one symbolic port, the plan's pin); a retrospective record
    /// is refused.
    PreUseOwed,
}

/// On the pre-use route, the step's port model is not symbolic, or the verified plan's port model is not the step's
/// (one symbolic port at planning, admission and closing; no fallback to a numeric planning port). The record's own
/// port is compared by [`check_pre_use`] ([`FOREIGN_PORT_OR_ORDER`]).
pub const PRE_USE_PORT_MISMATCH: &str = "PreUseStepPortNotThePlans";
/// On the pre-use route, the verified plan does not name the supplied record's pin (its header's
/// `model_admission_sha256`, C1, absent or another pin).
pub const PRE_USE_NOT_IN_PLAN: &str = "PreUseRecordNotInPlan";

/// What the step's VERIFIED plan (the plan its binding pins, read by `order_l::read_chain_admitted`) states, as
/// [`admit_at`] reads it.
#[derive(Clone, Copy, Debug)]
pub struct StepPlan<'a> {
    /// The plan's sha256 (the verdict's `plan_sha256`).
    pub sha256: &'a str,
    /// The plan header's port model (compared on the pre-use route only: the sealed lower plans state their numeric
    /// planning port and keep it).
    pub port_model: &'a str,
    /// The pre-use record's pin the plan header names (`group_plan::plan3::MODEL_ADMISSION_FIELD`, C1); `None`: not
    /// stated.
    pub model_admission_sha256: Option<&'a str>,
}

/// The rule of a step of order `order` at target `target` on a model that is (`symbolic`) or is not symbolic.
#[must_use]
pub fn rule_at(symbolic: bool, order: u32, target: u32) -> Rule {
    if !symbolic || target < 3 {
        Rule::NotRead
    } else if SEALED_LOWER_ORDERS.contains(&order) && order < target {
        Rule::Retrospective
    } else {
        Rule::PreUseOwed
    }
}

/// The step's admission of a given record (`given`: its bytes and pin) under `rule`, against the model bytes the plan's
/// digest verified, the step's own port model and order, and what the verified plan states (`plan`). `Ok(None)` only
/// under [`Rule::NotRead`] with no record: the step's output then gains no key. Under [`Rule::Retrospective`] the
/// record is checked against the plan's sha256 ([`check_retrospective`]; the plan's port is not compared). Under
/// [`Rule::PreUseOwed`]: the retrospective kind refused; one symbolic port (the step's, the verified plan's and the
/// record's); the plan's pin, the supplied pin and the record's sha256 one; [`check_pre_use`] on the step's own model
/// bytes, port model and order.
///
/// # Errors
///
/// [`NOT_ADMITTED_HERE`], [`RECORD_OWED`], [`RETROSPECTIVE_NOT_LAUNCH`], [`PRE_USE_PORT_MISMATCH`],
/// [`PRE_USE_NOT_IN_PLAN`], and [`check_retrospective`]'s and [`check_pre_use`]'s.
pub fn admit_at(
    rule: Rule,
    given: Option<(&[u8], &str)>,
    model_bytes: &[u8],
    port_model: &str,
    order: u32,
    plan: &StepPlan<'_>,
) -> Result<Option<Admitted>, Refusal> {
    match (rule, given) {
        (Rule::NotRead, None) => Ok(None),
        (Rule::NotRead, Some(_)) => Err(refuse(
            NOT_ADMITTED_HERE,
            "a model admission record is read only by a step on a symbolic model at a target of at least 3 (refused)",
        )),
        (Rule::Retrospective, None) => Err(refuse(
            RECORD_OWED,
            format!("the re-closure of order {order} at a target of at least 3 needs the model's retrospective record (--model-admission; refused)"),
        )),
        (Rule::Retrospective, Some((bytes, pin))) => {
            check_retrospective(bytes, pin, model_bytes, port_model, order, plan.sha256).map(Some)
        }
        (Rule::PreUseOwed, None) => Err(refuse(
            RECORD_OWED,
            format!("order {order} is on the pre-use route (not a sealed lower order below the target): its pre-use record is required (--model-admission; refused)"),
        )),
        (Rule::PreUseOwed, Some((bytes, pin))) => admit_pre_use(bytes, pin, model_bytes, port_model, order, plan).map(Some),
    }
}

/// THE STEP'S PRE-USE ARM. In order:
/// 1. a retrospective record is no launch evidence ([`RETROSPECTIVE_NOT_LAUNCH`], kept; its kind is read only to name
///    this refusal);
/// 2. ONE symbolic port: the step's port model is symbolic ([`port_is_symbolic`]) and is the verified plan's
///    ([`PRE_USE_PORT_MISMATCH`]; no fallback to a numeric planning port);
/// 3. the plan names the supplied pin ([`PRE_USE_NOT_IN_PLAN`]);
/// 4. [`check_pre_use`] on the step's own model bytes, port model and order: the pin is the record bytes' sha256, the
///    record's port and order are the step's ([`FOREIGN_PORT_OR_ORDER`]), its model the plan-verified bytes. The step
///    reads no rank table: the report states it was not compared (the run's worker compares it).
///
/// So the plan's pin, the supplied pin and the record's sha256 are one, and the plan's, the step's and the record's
/// port are one. The admitted report gains `plan` (its sha256, port model and stated pin). The record's pre-launch
/// M13-ng evidence stays unbound: it never stands for the step's own bound M13-ng (check 10), which runs unchanged.
/// The step states no trusted composition ([`StepPlan`] is the step's, unchanged): it relies on its verified plan's pin, which the anchored plan
/// writer and the run's anchored first freeze admitted ([`check_pre_use_anchored`]; a documented limit).
fn admit_pre_use(
    bytes: &[u8],
    pin: &str,
    model_bytes: &[u8],
    port_model: &str,
    order: u32,
    plan: &StepPlan<'_>,
) -> Result<Admitted, Refusal> {
    let kind = serde_json::from_slice::<Value>(bytes).ok().and_then(|v| v.get("kind").and_then(Value::as_str).map(str::to_owned));
    if kind.as_deref() == Some(KIND_RETROSPECTIVE) {
        return Err(refuse(
            RETROSPECTIVE_NOT_LAUNCH,
            format!("order {order} is on the pre-use route (not a sealed lower order below the target): a retrospective record is not launch evidence (refused)"),
        ));
    }
    let symbolic = port_is_symbolic(port_model).unwrap_or(false);
    if !symbolic || plan.port_model != port_model {
        return Err(refuse(
            PRE_USE_PORT_MISMATCH,
            format!(
                "order {order} on the pre-use route: the step's port model {port_model:?} (symbolic: {symbolic}) and the verified plan's {:?} must be one symbolic port (refused)",
                plan.port_model
            ),
        ));
    }
    if plan.model_admission_sha256 != Some(pin) {
        return Err(refuse(
            PRE_USE_NOT_IN_PLAN,
            format!(
                "order {order} on the pre-use route: the verified plan {} names the pre-use pin {:?}; the supplied record's pin is {pin} (refused)",
                plan.sha256, plan.model_admission_sha256
            ),
        ));
    }
    let subject = PreUseSubject { model_bytes, port_model, order, rank_table_bytes: None };
    let mut admitted = check_pre_use(bytes, pin, &subject)?;
    admitted.report["plan"] = json!({"sha256": plan.sha256, "port_model": plan.port_model, "model_admission_sha256": pin});
    Ok(admitted)
}

#[cfg(test)]
mod tests;
