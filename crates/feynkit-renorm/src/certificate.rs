//! THE CERTIFICATE AT THE BOUNDARY (the format is documented in this module). A non-exact zero or equality
//! decision that TAKES EFFECT (admits, discards, erases or publishes something) leaves ONE record, written by the
//! ONE writer of this module ([`record`]); the CONSUMER of the result computes the obligations itself, from the
//! bound pre-decision inputs and the stage's specification, and verifies them against the records ([`verify`])
//! before it releases the result. Missing, duplicate or substituted evidence, an overlap of the independent fields
//! with the producers' fields, a disagreement of the fields and an undecided check are refusals by name
//! ([`RefusalName`]).
//!
//! The one-family path and `sm_ng` path call the same functions: [`certify_in_fields`] (or [`record`]) at the
//! boundary, [`take`] and [`write_jsonl`] beside the step's results (never into a store or a model file),
//! [`verify`] in the consumer. The producers' fields of a step are declared once with [`set_producer_fields`].

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Mutex;

use serde_json::{Value, json};
use sha2::{Digest, Sha256};

use crate::exact::{FieldRole, FieldsRefusal, PrimeField, decision_fields, fields_verdict};

mod bd_collector;
mod ng;
mod prune_evidence;
pub use bd_collector::{bd_prunes_not_carried, collect_bd_prunes, require_bd_collector};
pub(crate) use bd_collector::{bd_scope_held, record_bd_prune};
pub use ng::{
    AXES_SCHEMA, AxesTable, GaugeAxis, NgGroup, ng_nonzero_obligations, ng_operand_text, ng_scope,
    ng_value_obligations,
};
pub use prune_evidence::{BoundPrune, EXACT_SOURCES, PruneBinding, PruneEvidence};

/// The format of a record (`/5`, the identity's eta power and gauge component tuple members of their own at every
/// boundary: its multiplicity: exact-input provenance as [`EXACT_INPUTS`], never an empty list). ONLY this schema is
/// read (no legacy structure): a record of [`CERTIFICATE_SCHEMA_R8`], [`CERTIFICATE_SCHEMA_R7`] or
/// [`CERTIFICATE_SCHEMA_R6`] is refused, and no member is defaulted.
pub const CERTIFICATE_SCHEMA: &str = "gamma5-zero-cert/5";

/// The format, before the identity stated its eta power and gauge component tuple: REFUSED on reading. A record
/// of it stays evidence of its own head, readable by that head's binary.
pub const CERTIFICATE_SCHEMA_R8: &str = "gamma5-zero-cert/4";

/// The format, before the identity stated its multiplicity: REFUSED on reading.
pub const CERTIFICATE_SCHEMA_R7: &str = "gamma5-zero-cert/3";

/// The format of the records before the last change of format: REFUSED on reading.
pub const CERTIFICATE_SCHEMA_R6: &str = "gamma5-zero-cert/2";

/// How a record of [`CERTIFICATE_SCHEMA`] says that its producers' fields are declared NONE (an input of exact
/// algebra): this string in place of the list, never an empty list.
pub const EXACT_INPUTS: &str = "exact_inputs";

/// The closed list of boundaries. A new boundary is added here or refused.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Boundary {
    /// `orders::zero_in_check`: pole identities, C2, C3, D-4, C6, C10 (b).
    OrderCheck,
    /// `order1::compare_stores`.
    CompareStores,
    /// The writer's read-back G1 and `store-values`.
    ReadBack,
    /// `mu_ladder::order_l` key-zero tests.
    KeyZero,
    /// `forest_keys::c9_decide`.
    C9,
    /// `laurent_data::check_support`.
    Support,
    /// `multiplet_check` M1 to M4, `index_model::values::check_values`.
    MultipletCheck,
    /// The explicit check of `rules_min`.
    RulesMin,
    /// `model_values` (M13 (A), `model_equivalence`).
    ModelValues,
    /// `orders::zero_in_construction` inside `brst::prune` (a discard boundary).
    Prune,
    /// `orders::zero_in_construction` inside `brst::vanishes`.
    Vanishes,
    /// An erasure of a written zero (`tree_side`).
    TreeSideErasure,
    /// The writer's group-zero decision (`vertex_class`, `ParamForm::living`).
    WriterGroupZero,
    /// `Writer::nonzero`.
    WriterNonzero,
    /// The writer's declared products (`index_product`).
    WriterIndexProduct,
    /// The writer's coordinate erasures (`index_reduce`).
    WriterCoordinates,
    /// The strict normalisation of the restoring solve.
    StrictNormalisation,
    /// The published flavour-covariance verdict.
    FlavourCovariance,
    /// Every decision of M13-ng in the decision fields that takes effect (`check = "value"`, one per group and gauge
    /// component tuple, which MUST hold; `check = "expected_nonzero"`, one per coverage group); the family of
    /// [`decision_fields`] (NOT the companion family of [`Boundary::ModelValues`]); appended LAST, so no earlier
    /// variant changes its ordinal ([`ng_value_obligations`], [`ng_nonzero_obligations`]).
    ModelValuesNg,
}

/// What a boundary does with its decisions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoundaryKind {
    /// Decides a fixed list of identities: every obligation needs a record.
    Check,
    /// Filters a list of candidates: a candidate is kept (it witnesses itself) or has a record.
    Discard,
}

impl Boundary {
    /// The stable name.
    pub fn name(self) -> &'static str {
        match self {
            Boundary::OrderCheck => "order_check",
            Boundary::CompareStores => "compare_stores",
            Boundary::ReadBack => "read_back",
            Boundary::KeyZero => "key_zero",
            Boundary::C9 => "c9",
            Boundary::Support => "support",
            Boundary::MultipletCheck => "multiplet_check",
            Boundary::RulesMin => "rules_min",
            Boundary::ModelValues => "model_values",
            Boundary::Prune => "prune",
            Boundary::Vanishes => "vanishes",
            Boundary::TreeSideErasure => "tree_side_erasure",
            Boundary::WriterGroupZero => "writer_group_zero",
            Boundary::WriterNonzero => "writer_nonzero",
            Boundary::WriterIndexProduct => "writer_index_product",
            Boundary::WriterCoordinates => "writer_coordinates",
            Boundary::StrictNormalisation => "strict_normalisation",
            Boundary::FlavourCovariance => "flavour_covariance",
            Boundary::ModelValuesNg => "model_values_ng",
        }
    }

    /// Check or discard boundary.
    pub fn kind(self) -> BoundaryKind {
        match self {
            Boundary::Prune
            | Boundary::TreeSideErasure
            | Boundary::WriterGroupZero
            | Boundary::WriterNonzero
            | Boundary::WriterCoordinates => BoundaryKind::Discard,
            _ => BoundaryKind::Check,
        }
    }
}

/// What a decision decides: its coordinates. `scope` binds it to one call (for example the sha256 of the input of
/// that call), so that the same check in two calls has two identities; `occurrence` counts repetitions.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Identity {
    /// The boundary.
    pub boundary: Boundary,
    /// The call: an input digest or another binding of the call.
    pub scope: String,
    /// The stage (`order 2`, `writer`, ...).
    pub stage: String,
    /// The check (`C3`, `prune`, `G1`, ...).
    pub check: String,
    /// The class (leg fields).
    pub class: Vec<String>,
    /// The key (text) or empty.
    pub key: String,
    /// The power of eps, if any.
    pub power: Option<i64>,
    /// The D3 word, if any.
    pub word: Option<String>,
    /// The repetition of the same coordinates (0 for the first).
    pub occurrence: u32,
    /// The multiplicity `k` of the decision's model (0 for a numeric model): a TYPED coordinate of its own, folded
    /// into neither `word` nor `scope`.
    pub multiplicity: u32,
    /// The eta power `r` of the store key `(r, e)` of a `model_values_ng` value decision (`check = "value"`), a
    /// TYPED coordinate of its own; `0` where it does not apply (every other boundary and check).
    pub eta_power: u32,
    /// The gauge component tuple of a `model_values_ng` value decision: one entry per axis of the row `(key, class)` of
    /// its axes table ([`AxesTable`]), in that row's order; `[]` where it does not apply, and the one tuple of a row
    /// with no axes.
    pub components: Vec<u32>,
}

impl Identity {
    /// An identity with the boundary, scope, stage, check and class, no key, power or word.
    pub fn new(
        boundary: Boundary,
        scope: &str,
        stage: &str,
        check: &str,
        class: &[String],
    ) -> Self {
        Self {
            boundary,
            scope: scope.to_owned(),
            stage: stage.to_owned(),
            check: check.to_owned(),
            class: class.to_vec(),
            key: String::new(),
            power: None,
            word: None,
            occurrence: 0,
            multiplicity: 0,
            eta_power: 0,
            components: Vec::new(),
        }
    }
}

/// What the result does with the decision.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Disposition {
    /// A check passed and the step goes on.
    Admitted,
    /// A candidate was dropped.
    Discarded,
    /// A written object was erased.
    Erased,
    /// A report or file states it.
    Published,
    /// The candidate was kept (a non-zero outcome recorded at a check boundary).
    Kept,
}

/// The outcome of one field.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FieldOutcome {
    /// The field's name in [`decision_fields`] (or the companion family).
    pub name: String,
    /// `standard` or `independent`.
    pub role: String,
    /// The prime.
    pub prime: u64,
    /// True: zero (or equal) in this field.
    pub zero: bool,
}

/// The evidence of a decision.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Evidence {
    /// An exact witness (canonical form zero, an exact reduction record, the derivation of an erasure).
    Exact {
        /// The witness, replayable.
        witness: String,
    },
    /// Evaluations in fields: one entry per field evaluated (one for a non-zero in the first field, all four
    /// otherwise), the dimensions and the samples.
    Modular {
        /// Per field evaluated.
        fields: Vec<FieldOutcome>,
        /// The dimensions `D`, if any.
        dims: Vec<usize>,
        /// The samples (seed, salt, dimension, domain) as text.
        samples: String,
    },
}

/// The name of the refusal of a `bd_image` with no collector and no not-carried scope on its thread
/// (`Brst::bd_image_certified`'s first statement) and of [`require_bd_collector`] with no collector; each writes
/// `"<this>: <site> … (refused)"`. The ONE spelling of the literal outside [`RefusalName`]'s attribute.
pub const BD_PRUNES_NOT_COLLECTED: &str = "BdPrunesNotCollected";

/// The closed list of refusals.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, thiserror::Error)]
pub enum RefusalName {
    /// The standard pair zero, the independent pair not: the signature of a wrong reconstruction.
    #[error("FieldsDisagree")]
    FieldsDisagree,
    /// The two primes of the standard pair disagree.
    #[error("StandardPairDisagree")]
    StandardPairDisagree,
    /// The two primes of the independent pair disagree.
    #[error("IndependentPairDisagree")]
    IndependentPairDisagree,
    /// An independent field is among the producers' fields.
    #[error("FieldsOverlap")]
    FieldsOverlap,
    /// A modular record without the producers' fields.
    #[error("ProducerFieldsMissing")]
    ProducerFieldsMissing,
    /// The producers' fields of a record are not those its bound input declares.
    #[error("ProducerFieldsMismatch")]
    ProducerFieldsMismatch,
    /// The evaluations of a modular record are not the family of [`decision_fields`]: a short family for a zero, a
    /// repeated characteristic, a field out of its place, name or role.
    #[error("FieldFamily")]
    FieldFamily,
    /// A modular record without its operand.
    #[error("OperandMissing")]
    OperandMissing,
    /// Neither an exact witness nor evaluations.
    #[error("EvidenceMissing")]
    EvidenceMissing,
    /// The operand's digest does not reproduce from its inputs.
    #[error("OperandUnbound")]
    OperandUnbound,
    /// The check does not decide (dimensions alone, a reduction that is not faithful).
    #[error("Undecided")]
    Undecided,
    /// An obligation without evidence, or a candidate dropped without evidence.
    #[error("UnaccountedDecision")]
    UnaccountedDecision,
    /// Two records for one identity.
    #[error("DuplicateEvidence")]
    DuplicateEvidence,
    /// A record for no obligation, or a record that contradicts the result.
    #[error("SubstitutedEvidence")]
    SubstitutedEvidence,
    /// A check that must hold does not.
    #[error("CheckFails")]
    CheckFails,
    /// A consumed class-level result of the reader reports mismatches ([`consume_class_results`]).
    #[error("ReaderMismatch")]
    ReaderMismatch,
    /// The `N_g` envelope's evidence does not cover its solve when the record is made or read: a graded report or
    /// covariance verdicts that do not cover the solve, an entry of the solve the store does not hold, a record of
    /// another shape ([`crate::ng_envelope::NgEnvelope::bind`]: the envelope is a RECORD only, nothing admits by
    /// it).
    #[error("NgEvidenceMismatch")]
    NgEvidenceMismatch,
    /// A bd prune made with no collector and no not-carried scope on its thread, or a carried path's
    /// [`require_bd_collector`] with no collector ([`BD_PRUNES_NOT_COLLECTED`]).
    #[error("BdPrunesNotCollected")]
    BdPrunesNotCollected,
}

impl From<&FieldsRefusal> for RefusalName {
    fn from(r: &FieldsRefusal) -> Self {
        match r {
            FieldsRefusal::FieldsDisagree { .. } => RefusalName::FieldsDisagree,
            FieldsRefusal::StandardPairDisagree(_) => RefusalName::StandardPairDisagree,
            FieldsRefusal::IndependentPairDisagree(_) => RefusalName::IndependentPairDisagree,
            FieldsRefusal::Count { .. } => RefusalName::Undecided,
        }
    }
}

/// The verdict of a decision.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// Zero (or equal): the proposition holds.
    Holds,
    /// Not zero (or not equal).
    Fails,
    /// Refused by name.
    Refused {
        /// The name.
        name: RefusalName,
        /// What happened.
        detail: String,
    },
}

/// The operand: its digest and the digests of the inputs it was computed from (replayable).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Operand {
    /// sha256 of the canonical text of the decided operand.
    pub sha256: String,
    /// The inputs (store sha256 and entry, model sha256, producer report sha256, ...).
    pub inputs: Vec<String>,
}

/// The canonical text of the exact zero form (Symbolica's canonical `0`): the only operand an exact witness may
/// carry. The consumer's replay of the operand from its own bound input must give this text's digest.
pub const EXACT_ZERO_TEXT: &str = "0";

impl Operand {
    /// The operand of a canonical text and its inputs.
    pub fn of_text(text: &str, inputs: &[String]) -> Self {
        Self {
            sha256: sha256_hex(text.as_bytes()),
            inputs: inputs.to_vec(),
        }
    }
}

/// One record ([`CERTIFICATE_SCHEMA`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Certificate {
    /// [`CERTIFICATE_SCHEMA`].
    pub schema: String,
    /// What is decided.
    pub identity: Identity,
    /// What is claimed when the verdict holds.
    pub proposition: String,
    /// What the result does with it.
    pub disposition: Disposition,
    /// The verdict.
    pub verdict: Verdict,
    /// The operand, if the decision has one.
    pub operand: Option<Operand>,
    /// The fields the operand's numbers were made in, as DECLARED for its input (None: not declared, refused
    /// `ProducerFieldsMissing`; an empty list: declared none, an input of exact algebra, written [`EXACT_INPUTS`]).
    pub producer_fields: Option<Vec<u64>>,
    /// The evidence.
    pub evidence: Evidence,
}

/// sha256 in lower-case hex.
pub fn sha256_hex(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

// ------------------------------------------------------------------------------ the one writer

static SINK: Mutex<Vec<Certificate>> = Mutex::new(Vec::new());
static RECORDING: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
thread_local! {
    /// The record buffers of the certified invocations held on this thread, innermost last: ONE per invocation
    /// ([`ScopeGuard`]), made empty when it starts and DISCARDED with its guard, whatever the guard's exit (an early
    /// `?` included). [`record`] writes into the innermost; [`take`] and [`take_scope`] inside an invocation read
    /// only its own, never the process's sink nor an earlier invocation's. The three certified calls end theirs with
    /// [`ScopeGuard::finish`]: a record of another scope left in it REFUSES there ([`StrayRest`]), it is not
    /// discarded.
    static LOCAL_SINKS: std::cell::RefCell<Vec<Vec<Certificate>>> = const { std::cell::RefCell::new(Vec::new()) };
    /// The producers' fields bound by the scopes held on this thread, innermost last ([`ScopeGuard::hold_bound`]).
    static LOCAL_PRODUCERS: std::cell::RefCell<Vec<Vec<u64>>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Turns recording on or off for the process (a step that writes and verifies its certificates turns it on).
pub fn set_recording(on: bool) {
    RECORDING.store(on, std::sync::atomic::Ordering::SeqCst);
}

/// True while the writer records on this thread: turned on for the process by [`set_recording`], or held on this
/// thread by a [`ScopeGuard`].
pub fn recording() -> bool {
    RECORDING.load(std::sync::atomic::Ordering::SeqCst)
        || LOCAL_SINKS.with(|s| !s.borrow().is_empty())
}

/// ONE certified invocation's scope ON THIS THREAD: recording on, and the invocation's OWN record buffer (made empty
/// here; nested invocations each have theirs; another thread's decisions are not recorded in it). Dropping the guard
/// DISCARDS the buffer with every record not taken: an invocation that returns early (an error before its records are
/// taken) leaves nothing for a later invocation to borrow. The three certified calls hold it at their site
/// ([`Self::hold_bound_at`]) and end it with [`Self::finish`]: their rest refuses at its source.
#[derive(Debug)]
pub struct ScopeGuard {
    /// This guard bound the producers' fields ([`Self::hold_bound`]): they are withdrawn with it.
    bound: bool,
    /// The certified call this guard is held at ([`Self::hold_bound_at`]); `None` for every other holder.
    site: Option<CallSite>,
}

impl ScopeGuard {
    /// Recording on, into a new buffer of this invocation, until the guard is dropped.
    pub fn hold() -> Self {
        LOCAL_SINKS.with(|s| s.borrow_mut().push(Vec::new()));
        Self {
            bound: false,
            site: None,
        }
    }

    /// [`Self::hold`], the records of this thread carrying `producers` (the fields bound to the certified input)
    /// until the guard is dropped.
    pub fn hold_bound(producers: &[u64]) -> Self {
        let mut v = producers.to_vec();
        v.sort_unstable();
        v.dedup();
        LOCAL_PRODUCERS.with(|l| l.borrow_mut().push(v));
        LOCAL_SINKS.with(|s| s.borrow_mut().push(Vec::new()));
        Self {
            bound: true,
            site: None,
        }
    }

    /// [`Self::hold_bound`] at one of the three certified calls: the guard keeps `site`, which [`Self::finish`]
    /// names in [`StrayRest`]. QUALIFICATION PLANT ONLY: a hook planted for `site` ([`plant_in_call`]) runs here,
    /// once, right after the guard is installed and before the call reads anything.
    pub fn hold_bound_at(site: CallSite, producers: &[u64]) -> Self {
        let mut guard = Self::hold_bound(producers);
        guard.site = Some(site);
        fire_in_call(site);
        guard
    }

    /// The END of a certified call: the records of `scope` taken out of this invocation's OWN buffer, in their order
    /// (as [`take_scope`]), and the guard dropped. ANY record of another scope left in the buffer refuses
    /// [`StrayRest`], naming each record's scope and this guard's site, WITH or WITHOUT an enclosing guard: the rest is
    /// never discarded silently, never forwarded to an enclosing guard and never sent to the process's sink. The buffer
    /// read is the innermost of the thread: this guard's, as every guard held inside the call has ended.
    ///
    /// # Errors
    ///
    /// [`StrayRest`]: a record of another scope in the call's buffer.
    pub fn finish(self, scope: &str) -> Result<Vec<Certificate>, StrayRest> {
        let own = LOCAL_SINKS
            .with(|s| s.borrow_mut().last_mut().map(std::mem::take))
            .unwrap_or_default();
        let site = self.site;
        drop(self);
        let (mine, rest): (Vec<Certificate>, Vec<Certificate>) =
            own.into_iter().partition(|c| c.identity.scope == scope);
        if rest.is_empty() {
            return Ok(mine);
        }
        Err(StrayRest {
            site,
            refusal: site.map_or(RefusalName::SubstitutedEvidence, CallSite::stray_refusal),
            scope: scope.to_owned(),
            records: rest.into_iter().map(|c| c.identity).collect(),
        })
    }
}

impl Drop for ScopeGuard {
    fn drop(&mut self) {
        // the invocation's buffer goes with it: the records it did not take are discarded; the three calls take theirs
        // with `finish`, which refuses a rest first
        LOCAL_SINKS.with(|s| {
            s.borrow_mut().pop();
        });
        if self.bound {
            LOCAL_PRODUCERS.with(|l| {
                l.borrow_mut().pop();
            });
        }
    }
}

/// The three certified calls: each holds its guard at its site ([`ScopeGuard::hold_bound_at`]) and ends it with
/// [`ScopeGuard::finish`]; the in-call plant ([`plant_in_call`]) is aimed at one of them.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CallSite {
    /// `brst::prune_certified`.
    PruneCertified,
    /// The writer's run and its consumer's gate (`writer.rs`, `run` and `gate`).
    WriterRunGate,
    /// M13 (A), `mu_ladder::order_l::m13_in_family`.
    M13InFamily,
}

impl CallSite {
    /// Every site.
    pub const ALL: [Self; 3] = [Self::PruneCertified, Self::WriterRunGate, Self::M13InFamily];

    /// The site's name, as a refusal names it.
    pub fn name(self) -> &'static str {
        match self {
            Self::PruneCertified => "PruneCertified",
            Self::WriterRunGate => "WriterRunGate",
            Self::M13InFamily => "M13InFamily",
        }
    }

    /// The call the site is in.
    pub fn call(self) -> &'static str {
        match self {
            Self::PruneCertified => "brst::prune_certified",
            Self::WriterRunGate => "the writer's run and gate",
            Self::M13InFamily => "mu_ladder::order_l::m13_in_family",
        }
    }

    /// The refusal of a stray rest at this site, by kind (as the direct closing's gate (iii)): a
    /// prune's is `UnaccountedDecision`, any other `SubstitutedEvidence`.
    pub fn stray_refusal(self) -> RefusalName {
        match self {
            Self::PruneCertified => RefusalName::UnaccountedDecision,
            Self::WriterRunGate | Self::M13InFamily => RefusalName::SubstitutedEvidence,
        }
    }
}

/// Records of ANOTHER scope left in a certified call's own buffer when it ends ([`ScopeGuard::finish`]), refused at
/// their source, with or without an enclosing guard. The three calls refuse by it; a non-empty rest on real data is to
/// be reported, never a refusal by default.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StrayRest {
    /// The call's site; `None` for a guard held without one.
    pub site: Option<CallSite>,
    /// The refusal, by the site's kind ([`CallSite::stray_refusal`]; `SubstitutedEvidence` without a site).
    pub refusal: RefusalName,
    /// The call's own scope.
    pub scope: String,
    /// The identity of every record of the rest, in its order.
    pub records: Vec<Identity>,
}

impl std::fmt::Display for StrayRest {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let at = self.site.map_or_else(
            || "a guard without a site".to_owned(),
            |s| format!("{} ({})", s.name(), s.call()),
        );
        let records: Vec<String> = self
            .records
            .iter()
            .map(|i| {
                format!(
                    "scope {} ({} {} {:?})",
                    i.scope,
                    i.boundary.name(),
                    i.check,
                    i.class
                )
            })
            .collect();
        write!(
            f,
            "StrayRest: {}: {} record(s) of another scope than {} left in the call at {at}: {} (refused at its source: \
             never dropped, forwarded or sent to the process's sink)",
            self.refusal,
            self.records.len(),
            self.scope,
            records.join("; ")
        )
    }
}

impl std::error::Error for StrayRest {}
static PRODUCERS: Mutex<Option<Vec<u64>>> = Mutex::new(None);
static SUPPRESSED: Mutex<Vec<Identity>> = Mutex::new(Vec::new());

/// The lock of [`exclusive`].
static INVOCATION: Mutex<()> = Mutex::new(());
thread_local! {
    /// How many [`Exclusive`] guards this thread holds (the outermost holds [`INVOCATION`]).
    static INVOCATION_DEPTH: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// One certified invocation at a time in the process: held across the COMPLETE public call (the producers'
/// declaration read, the decisions, the records taken, the gate), so that concurrent calls, also on one input or
/// one lower store, never share the scope, the sink or the producers' fields mid-call. Re-entrant on its thread (a
/// certified call inside another takes no second lock); [`set_producer_fields`] and [`clear_producer_fields`] wait
/// for it.
#[derive(Debug)]
pub struct Exclusive {
    /// The process's lock, held by the outermost guard of a thread.
    _held: Option<std::sync::MutexGuard<'static, ()>>,
}

/// Takes the process's [`Exclusive`] guard (or, inside one on this thread, a re-entrant one).
pub fn exclusive() -> Exclusive {
    let outermost = INVOCATION_DEPTH.with(|d| {
        let n = d.get();
        d.set(n + 1);
        n == 0
    });
    Exclusive {
        _held: outermost.then(|| INVOCATION.lock().unwrap_or_else(|e| e.into_inner())),
    }
}

impl Drop for Exclusive {
    fn drop(&mut self) {
        INVOCATION_DEPTH.with(|d| d.set(d.get().saturating_sub(1)));
    }
}

/// THE ONE WRITER: records a certificate in this process's sink (to be taken by [`take`] and written beside the
/// step's results by [`write_jsonl`]), while [`recording`] is on. A record whose identity is planted as suppressed
/// ([`plant_suppress`]) is not written: the qualification plant of an unaccounted decision.
pub fn record(c: Certificate) {
    if !recording() {
        return;
    }
    if let Ok(s) = SUPPRESSED.lock()
        && s.contains(&c.identity)
    {
        return;
    }
    // inside a certified invocation on this thread: into ITS buffer (concurrent invocations on other threads, also of
    // the same input, and later invocations on this one never see or take it)
    let outside = LOCAL_SINKS.with(|s| match s.borrow_mut().last_mut() {
        Some(own) => {
            own.push(c);
            None
        }
        None => Some(c),
    });
    if let Some(c) = outside
        && let Ok(mut v) = SINK.lock()
    {
        v.push(c);
    }
}

/// Every record written since the last call, oldest first, emptied: inside a certified invocation ([`ScopeGuard`]) its
/// OWN buffer only; outside every invocation, the process's sink.
pub fn take() -> Vec<Certificate> {
    if let Some(own) = LOCAL_SINKS.with(|s| s.borrow_mut().last_mut().map(std::mem::take)) {
        return own;
    }
    SINK.lock()
        .map(|mut v| std::mem::take(&mut *v))
        .unwrap_or_default()
}

/// The records of one scope, taken out (the others stay): inside a certified invocation ([`ScopeGuard`]) from its OWN
/// buffer only, never from the process's sink nor from an earlier invocation's; outside every invocation, from the
/// process's sink.
pub fn take_scope(scope: &str) -> Vec<Certificate> {
    let split = |v: &mut Vec<Certificate>| -> Vec<Certificate> {
        let (mine, rest): (Vec<_>, Vec<_>) = std::mem::take(v)
            .into_iter()
            .partition(|c| c.identity.scope == scope);
        *v = rest;
        mine
    };
    if let Some(own) = LOCAL_SINKS.with(|s| s.borrow_mut().last_mut().map(&split)) {
        return own;
    }
    SINK.lock().map(|mut v| split(&mut v)).unwrap_or_default()
}

/// Declares the fields of the step's producers (the engine's projection primes, the fits' context primes with their
/// offset, the certifying primes of group reconstructions, imported ledgers): recorded in every modular record. An
/// empty list declares NO producer field (inputs of exact algebra); [`clear_producer_fields`] withdraws the
/// declaration.
pub fn set_producer_fields(primes: &[u64]) {
    let _x = exclusive();
    if let Ok(mut p) = PRODUCERS.lock() {
        let mut v = primes.to_vec();
        v.sort_unstable();
        v.dedup();
        *p = Some(v);
    }
}

/// Withdraws the declaration of [`set_producer_fields`]: a certified path refuses `ProducerFieldsMissing`.
pub fn clear_producer_fields() {
    let _x = exclusive();
    if let Ok(mut p) = PRODUCERS.lock() {
        *p = None;
    }
}

/// The producers' fields the records of this thread carry: the innermost binding on this thread (a certified call's
/// input, [`ScopeGuard::hold_bound`]; a public call's inputs, [`bind_producers`]), else the process's declaration;
/// None when nothing is declared.
pub fn producer_fields() -> Option<Vec<u64>> {
    if let Some(p) = LOCAL_PRODUCERS.with(|l| l.borrow().last().cloned()) {
        return Some(p);
    }
    PRODUCERS.lock().ok().and_then(|p| p.clone())
}

/// The producers' fields of the inputs of ONE PUBLIC CALL, bound on its thread for the WHOLE call: made by
/// [`bind_producers`] from the inputs' provenance at the call's start, read by every certified decision of the call
/// ([`producer_fields`]: the declaration, the writer, M13, the closing) and dropped at its end. Another call, on
/// another thread, binding another window, and the process's [`set_producer_fields`] change nothing in this one.
#[derive(Debug)]
pub struct ProducerBinding(());

/// Binds `primes` (the union of the producers' fields of the call's inputs) to the public call on this thread until
/// the returned guard is dropped.
#[must_use = "the binding holds only while the guard lives: keep it for the whole call"]
pub fn bind_producers(primes: &[u64]) -> ProducerBinding {
    let mut v = primes.to_vec();
    v.sort_unstable();
    v.dedup();
    LOCAL_PRODUCERS.with(|l| l.borrow_mut().push(v));
    // QUALIFICATION PLANT ONLY (plant_after_declaration): another call interleaved right after this declaration
    let planted = AFTER_DECLARATION.lock().ok().and_then(|mut h| h.take());
    if let Some(interleaved) = planted {
        interleaved();
    }
    ProducerBinding(())
}

impl Drop for ProducerBinding {
    fn drop(&mut self) {
        LOCAL_PRODUCERS.with(|l| {
            l.borrow_mut().pop();
        });
    }
}

/// The hook of [`plant_after_declaration`] and [`plant_in_call`].
pub type Interleaved = Box<dyn FnOnce() + Send>;
static AFTER_DECLARATION: Mutex<Option<Interleaved>> = Mutex::new(None);

/// What the hook of [`plant_in_call`] did: how often it fired, and the FIRST firing's site and stack depth (the number
/// of [`ScopeGuard`]s held on its thread, the call's own included).
#[derive(Debug, Default)]
struct InCallLog {
    fired: usize,
    first: Option<(CallSite, usize)>,
}

/// The plant of [`plant_in_call`]: its site, its hook (taken by its one firing) and its log.
type InCall = (
    CallSite,
    Option<Interleaved>,
    std::sync::Arc<Mutex<InCallLog>>,
);
static IN_CALL: Mutex<Option<InCall>> = Mutex::new(None);

/// The counting guard of [`plant_in_call`]: how often its hook fired, and the first firing's site and stack depth.
/// Dropping it withdraws nothing ([`plant_clear`] does).
#[derive(Debug)]
#[must_use = "the guard counts the hook's firings: keep it to read them"]
pub struct InCallPlant(std::sync::Arc<Mutex<InCallLog>>);

impl InCallPlant {
    /// How often the hook fired.
    pub fn fired(&self) -> usize {
        self.0.lock().map_or(0, |l| l.fired)
    }

    /// The first firing's site and stack depth (the [`ScopeGuard`]s held on its thread, the call's own included).
    pub fn first(&self) -> Option<(CallSite, usize)> {
        self.0.lock().ok().and_then(|l| l.first)
    }
}

/// QUALIFICATION PLANT ONLY: the NEXT [`ScopeGuard::hold_bound_at`] at `site` in the process runs `hook` ONCE, on the
/// calling thread, right after the call's guard is installed and before the call reads anything; a hook planted for
/// another site never fires at this one. A [`record`] inside the hook lands in the call's own buffer through the
/// normal write path ([`plant_suppress`] and [`recording`] applied). The hook must call ONLY [`record`]: it runs under
/// the call's [`exclusive`] guard and must not take [`exclusive`] again. The returned guard counts the firings and
/// names the first one's site and stack depth. Never called by a production path; [`plant_clear`] withdraws it.
pub fn plant_in_call(site: CallSite, hook: Interleaved) -> InCallPlant {
    let log = std::sync::Arc::new(Mutex::new(InCallLog::default()));
    if let Ok(mut p) = IN_CALL.lock() {
        *p = Some((site, Some(hook), log.clone()));
    }
    InCallPlant(log)
}

/// Runs the hook of [`plant_in_call`] when it is planted for `site` and not yet fired (nothing is planted in
/// production). The plant's lock is released before the hook runs.
fn fire_in_call(site: CallSite) {
    let planted = IN_CALL.lock().ok().and_then(|mut p| match p.as_mut() {
        Some((at, hook, log)) if *at == site => hook.take().map(|h| (h, log.clone())),
        _ => None,
    });
    if let Some((hook, log)) = planted {
        let depth = LOCAL_SINKS.with(|s| s.borrow().len());
        if let Ok(mut l) = log.lock() {
            l.fired += 1;
            if l.first.is_none() {
                l.first = Some((site, depth));
            }
        }
        hook();
    }
}

/// QUALIFICATION PLANT ONLY: the NEXT [`bind_producers`] in the process runs `hook` right after it binds, before the
/// call it opens reads anything: the plant of ANOTHER call interleaved between a call's declaration and its certified
/// decisions. Never called by a production path; [`plant_clear`] withdraws it.
pub fn plant_after_declaration(hook: Interleaved) {
    if let Ok(mut h) = AFTER_DECLARATION.lock() {
        *h = Some(hook);
    }
}

/// The ONLY prime offset admitted for the fits of a step and for every producer an input states (its own, a legacy
/// lower producer's, a summary's): the offset of the pinned chain (a step and its lower store: every producer at offset
/// 0). Another offset needs a decision that extends this list.
pub const ADMITTED_PRIME_OFFSETS: [usize; 1] = [0];

/// `offset` when it is admitted ([`ADMITTED_PRIME_OFFSETS`]); every entry that takes an offset calls it BEFORE any
/// window is built (`.nth(offset + k)`, `.skip(offset)`, `.take(offset + n)`).
///
/// # Errors
///
/// `UnsupportedPrimeOffset` naming `what` and the offset: never wrapped, dropped or defaulted.
pub fn admit_prime_offset(offset: usize, what: &str) -> Result<usize, String> {
    if ADMITTED_PRIME_OFFSETS.contains(&offset) {
        Ok(offset)
    } else {
        Err(format!(
            "UnsupportedPrimeOffset: {what} {offset} is not an admitted prime offset {ADMITTED_PRIME_OFFSETS:?} (refused before any window is built)"
        ))
    }
}

/// The window of the engine's reconstructions and of the fits at prime offset `prime_offset` (the first
/// [`crate::exact::RECONSTRUCTION_PRIMES`] primes of the standard sequence, and as many from the offset on): the
/// conservative declaration of a process whose inputs were made by the engine and the fits (a superset of the primes
/// they can have used; the certifying primes of group reconstructions are not in it), until the lower store records
/// its producers. The offset is admitted first ([`admit_prime_offset`]) and the window's end is checked arithmetic.
///
/// # Errors
///
/// `UnsupportedPrimeOffset`: an offset outside [`ADMITTED_PRIME_OFFSETS`], or a window end that overflows.
pub fn engine_and_fit_window(prime_offset: usize) -> Result<Vec<u64>, String> {
    let prime_offset = admit_prime_offset(prime_offset, "the fits' window at")?;
    let n = crate::exact::RECONSTRUCTION_PRIMES;
    let end = prime_offset.checked_add(n).ok_or_else(|| {
        format!("UnsupportedPrimeOffset: the fits' window at {prime_offset} overflows (refused)")
    })?;
    let mut v: Vec<u64> = crate::exact::PrimeSequence::standard()
        .take(end)
        .enumerate()
        .filter(|(i, _)| *i < n || *i >= prime_offset)
        .map(|(_, f)| f.p())
        .collect();
    v.sort_unstable();
    v.dedup();
    Ok(v)
}

/// QUALIFICATION PLANT ONLY: the record of this identity is not written. Never called by a production path.
pub fn plant_suppress(identity: Identity) {
    if let Ok(mut s) = SUPPRESSED.lock() {
        s.push(identity);
    }
}

/// Ends every plant of [`plant_suppress`], [`plant_skip`], [`plant_erase`], [`plant_drop`], [`plant_lose`],
/// [`plant_final_cell`], [`plant_after_declaration`] and [`plant_in_call`].
pub fn plant_clear() {
    if let Ok(mut s) = LOST.lock() {
        s.clear();
    }
    if let Ok(mut s) = FINAL_CELL.lock() {
        *s = None;
    }
    if let Ok(mut s) = SUPPRESSED.lock() {
        s.clear();
    }
    if let Ok(mut s) = SKIPPED.lock() {
        s.clear();
    }
    if let Ok(mut s) = ERASED.lock() {
        s.clear();
    }
    if let Ok(mut s) = DROPPED.lock() {
        s.clear();
    }
    if let Ok(mut h) = AFTER_DECLARATION.lock() {
        *h = None;
    }
    if let Ok(mut p) = IN_CALL.lock() {
        *p = None;
    }
}

/// Writes the records as JSON lines; returns the file's sha256.
///
/// # Errors
///
/// The serialisation; the write.
pub fn write_jsonl(path: &std::path::Path, certs: &[Certificate]) -> Result<String, String> {
    let mut text = String::new();
    for c in certs {
        text.push_str(&c.to_json().to_string());
        text.push('\n');
    }
    std::fs::write(path, &text).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(sha256_hex(text.as_bytes()))
}

/// Reads the records of [`write_jsonl`]; a line of another schema is refused.
///
/// # Errors
///
/// The read; a line that does not parse or has another schema.
pub fn read_jsonl(path: &std::path::Path) -> Result<Vec<Certificate>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut out = Vec::new();
    for (i, l) in text.lines().enumerate() {
        let v: Value = serde_json::from_str(l)
            .map_err(|e| format!("{} line {}: {e}", path.display(), i + 1))?;
        out.push(
            Certificate::from_json(&v)
                .map_err(|e| format!("{} line {}: {e}", path.display(), i + 1))?,
        );
    }
    Ok(out)
}

// ------------------------------------------------------------------------------ the boundary

/// A decision in the fields of [`decision_fields`] exactly as [`crate::exact::decide_in_fields`] takes it (a
/// non-zero in the first field is final; a zero there is decided in every field), RECORDED by the one writer with
/// the outcome of every field evaluated, the declared producers' fields, the operand, the proposition and the
/// disposition the caller states for each verdict. Returns what `decide_in_fields` returns.
///
/// # Errors
///
/// As [`crate::exact::decide_in_fields`]; the record says the refusal by name.
#[allow(clippy::too_many_arguments)]
pub fn certify_in_fields<E>(
    identity: Identity,
    proposition: &str,
    on_zero: Disposition,
    on_nonzero: Disposition,
    operand: Option<Operand>,
    dims: &[usize],
    samples: &str,
    mut decide: impl FnMut(usize, &PrimeField) -> Result<bool, E>,
    refused: impl FnOnce(FieldsRefusal) -> E,
) -> Result<bool, E> {
    let mut outcomes: Vec<bool> = Vec::new();
    let mut refusal: Option<(RefusalName, String)> = None;
    let result = crate::exact::decide_in_fields(
        |i, f| {
            let z = decide(i, f)?;
            outcomes.push(z);
            Ok(z)
        },
        |r| {
            refusal = Some((RefusalName::from(&r), r.to_string()));
            refused(r)
        },
    );
    let fields = decision_fields();
    let evidence = Evidence::Modular {
        fields: outcomes
            .iter()
            .zip(fields.iter())
            .map(|(z, df)| FieldOutcome {
                name: df.name.to_owned(),
                role: match df.role {
                    FieldRole::Standard => "standard".to_owned(),
                    FieldRole::Independent => "independent".to_owned(),
                },
                prime: df.field.p(),
                zero: *z,
            })
            .collect(),
        dims: dims.to_vec(),
        samples: samples.to_owned(),
    };
    let (verdict, disposition) = match (&result, refusal) {
        (_, Some((name, detail))) => (Verdict::Refused { name, detail }, on_nonzero),
        (Ok(true), None) => (Verdict::Holds, on_zero),
        (Ok(false), None) => (Verdict::Fails, on_nonzero),
        (Err(_), None) => (
            Verdict::Refused {
                name: RefusalName::Undecided,
                detail: "an evaluation failed".to_owned(),
            },
            on_nonzero,
        ),
    };
    record(Certificate {
        schema: CERTIFICATE_SCHEMA.to_owned(),
        identity,
        proposition: proposition.to_owned(),
        disposition,
        verdict,
        operand,
        producer_fields: producer_fields(),
        evidence,
    });
    result
}

/// A field of a decision's family: its name, role (`standard`, `independent`, `companion`) and prime.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FamilyField {
    /// The name.
    pub name: String,
    /// The role.
    pub role: String,
    /// The prime.
    pub prime: u64,
}

/// The family a modular record of `boundary` is evaluated in: the companion family of the written-model reader
/// (`model_values::companion_family`, role `companion`) for [`Boundary::ModelValues`]; the fields of
/// [`decision_fields`] (roles `standard` and `independent`) for every other boundary.
pub fn family(boundary: Boundary) -> Vec<FamilyField> {
    match boundary {
        Boundary::ModelValues => crate::model_values::companion_family()
            .iter()
            .map(|(name, prime)| FamilyField {
                name: (*name).to_owned(),
                role: "companion".to_owned(),
                prime: *prime,
            })
            .collect(),
        _ => decision_fields()
            .iter()
            .map(|df| FamilyField {
                name: df.name.to_owned(),
                role: match df.role {
                    FieldRole::Standard => "standard".to_owned(),
                    FieldRole::Independent => "independent".to_owned(),
                },
                prime: df.field.p(),
            })
            .collect(),
    }
}

/// The record of a decision whose outcomes in the fields of its boundary's [`family`] were computed elsewhere (in the
/// family's order; the first `zero.len()` fields): the caller states the verdict and the disposition.
#[allow(clippy::too_many_arguments)]
pub fn certify_family(
    identity: Identity,
    proposition: &str,
    disposition: Disposition,
    verdict: Verdict,
    operand: Option<Operand>,
    zero: &[bool],
    dims: &[usize],
    samples: &str,
) {
    let fields = zero
        .iter()
        .zip(family(identity.boundary))
        .map(|(z, f)| FieldOutcome {
            name: f.name,
            role: f.role,
            prime: f.prime,
            zero: *z,
        })
        .collect();
    record(Certificate {
        schema: CERTIFICATE_SCHEMA.to_owned(),
        identity,
        proposition: proposition.to_owned(),
        disposition,
        verdict,
        operand,
        producer_fields: producer_fields(),
        evidence: Evidence::Modular {
            fields,
            dims: dims.to_vec(),
            samples: samples.to_owned(),
        },
    });
}

/// The record of an exact decision (a witness, never modular): the caller states the verdict.
pub fn certify_exact(
    identity: Identity,
    proposition: &str,
    disposition: Disposition,
    verdict: Verdict,
    operand: Option<Operand>,
    witness: &str,
) {
    record(Certificate {
        schema: CERTIFICATE_SCHEMA.to_owned(),
        identity,
        proposition: proposition.to_owned(),
        disposition,
        verdict,
        operand,
        producer_fields: producer_fields(),
        evidence: Evidence::Exact {
            witness: witness.to_owned(),
        },
    });
}

/// The record of a decision whose per-field outcomes were computed elsewhere (`orders::ZeroEvidence`: every field of
/// [`decision_fields`] in its order): the caller states the verdict and the disposition.
#[allow(clippy::too_many_arguments)]
pub fn certify_outcomes(
    identity: Identity,
    proposition: &str,
    disposition: Disposition,
    verdict: Verdict,
    operand: Option<Operand>,
    zero: &[bool],
    dims: &[usize],
    samples: &str,
) {
    let fields = zero
        .iter()
        .zip(decision_fields().iter())
        .map(|(z, df)| FieldOutcome {
            name: df.name.to_owned(),
            role: match df.role {
                FieldRole::Standard => "standard".to_owned(),
                FieldRole::Independent => "independent".to_owned(),
            },
            prime: df.field.p(),
            zero: *z,
        })
        .collect();
    record(Certificate {
        schema: CERTIFICATE_SCHEMA.to_owned(),
        identity,
        proposition: proposition.to_owned(),
        disposition,
        verdict,
        operand,
        producer_fields: producer_fields(),
        evidence: Evidence::Modular {
            fields,
            dims: dims.to_vec(),
            samples: samples.to_owned(),
        },
    });
}

/// The refusal name a refusal's text carries (`FieldsDisagree`, `StandardPairDisagree`, `IndependentPairDisagree`),
/// else `Undecided`.
pub fn refusal_name_of(text: &str) -> RefusalName {
    if text.contains("StandardPairDisagree") {
        RefusalName::StandardPairDisagree
    } else if text.contains("IndependentPairDisagree") {
        RefusalName::IndependentPairDisagree
    } else if text.contains("FieldsDisagree") {
        RefusalName::FieldsDisagree
    } else {
        RefusalName::Undecided
    }
}

static SKIPPED: Mutex<Vec<Identity>> = Mutex::new(Vec::new());

/// QUALIFICATION PLANT ONLY: the candidate of this identity is dropped at its discard boundary WITHOUT a decision and
/// without a record. Never called by a production path.
pub fn plant_skip(identity: Identity) {
    if let Ok(mut s) = SKIPPED.lock() {
        s.push(identity);
    }
}

/// True when [`plant_skip`] planted this identity (a discard boundary asks before it decides).
pub fn plant_skips(identity: &Identity) -> bool {
    SKIPPED.lock().is_ok_and(|s| s.contains(identity))
}

static ERASED: Mutex<Vec<Identity>> = Mutex::new(Vec::new());
static DROPPED: Mutex<Vec<Identity>> = Mutex::new(Vec::new());

/// QUALIFICATION PLANT ONLY (the omission BEFORE registration): the filter of the candidate of this identity reads
/// it as an exact erasure although its exact values are not zero. Never called by a production path.
pub fn plant_erase(identity: Identity) {
    if let Ok(mut s) = ERASED.lock() {
        s.push(identity);
    }
}

/// True when [`plant_erase`] planted this identity.
pub fn plant_erases(identity: &Identity) -> bool {
    ERASED.lock().is_ok_and(|s| s.contains(identity))
}

/// QUALIFICATION PLANT ONLY (the omission AFTER the decision): the contribution of the candidate of this
/// identity, decided non-zero, is dropped before the cells are formed. Never called by a production path.
pub fn plant_drop(identity: Identity) {
    if let Ok(mut s) = DROPPED.lock() {
        s.push(identity);
    }
}

/// True when [`plant_drop`] planted this identity.
pub fn plant_drops(identity: &Identity) -> bool {
    DROPPED.lock().is_ok_and(|s| s.contains(identity))
}

static LOST: Mutex<Vec<Identity>> = Mutex::new(Vec::new());
static FINAL_CELL: Mutex<Option<bool>> = Mutex::new(None);

/// QUALIFICATION PLANT ONLY (the occupancy-only omission): the contributions of the candidate of this identity,
/// decided non-zero, are lost at their cells while the candidate counts as having reached them (another
/// contribution may occupy the same cell, so every cell stays written). Never called by a production path.
pub fn plant_lose(identity: Identity) {
    if let Ok(mut s) = LOST.lock() {
        s.push(identity);
    }
}

/// True when [`plant_lose`] planted this identity.
pub fn plant_loses(identity: &Identity) -> bool {
    LOST.lock().is_ok_and(|s| s.contains(identity))
}

/// QUALIFICATION PLANT ONLY: in the FINAL (minimised) document of a writing, the first written cell of the first rule
/// with two written cells is nulled (`wrong = false`) or given another coupling of the document, of another expression
/// (`wrong = true`), before the gate. Never called by a production path.
pub fn plant_final_cell(wrong: bool) {
    if let Ok(mut s) = FINAL_CELL.lock() {
        *s = Some(wrong);
    }
}

/// The plant of [`plant_final_cell`], if one is set.
pub fn planted_final_cell() -> Option<bool> {
    FINAL_CELL.lock().ok().and_then(|s| *s)
}

// ------------------------------------------------------------------------------ the consumer

/// A refusal of [`verify`]: its name, the identity concerned and what happened.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error("{name}: {detail} ({identity:?})")]
pub struct GateRefusal {
    /// The name.
    pub name: RefusalName,
    /// The identity.
    pub identity: Option<Box<Identity>>,
    /// What happened.
    pub detail: String,
}

/// What [`verify`] found when it releases.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GateReport {
    /// Obligations verified.
    pub obligations: usize,
    /// Of which kept candidates (they witness themselves).
    pub kept: usize,
    /// Of which records whose proposition holds.
    pub holds: usize,
    /// Of which records whose proposition fails (a check that may fail, or a kept candidate's record).
    pub fails: usize,
}

/// THE CONSUMER'S GATE. `obligations`: the identities the consumer expects, computed by itself from the bound
/// pre-decision inputs and the stage's specification (never from the records or the code that selects survivors),
/// with their multiplicity (`occurrence`). `kept`: the identities of the candidates present in the result (discard
/// boundaries). `certs`: the records of the scope. `producers`: the fields the BOUND INPUTS declare (computed by the
/// consumer from its inputs; empty for inputs of exact algebra). `replay`: recomputes an operand's digest from the
/// consumer's own inputs, or None where it cannot. `must_hold`: a check boundary whose propositions must hold (a
/// failing one refuses `CheckFails`). Releases with a report, or refuses by name: an obligation without evidence or a
/// candidate dropped without a holding record (`UnaccountedDecision`), two records for one identity
/// (`DuplicateEvidence`), a record for no obligation or contradicting the result (`SubstitutedEvidence`), a refused
/// record (its own name), an exact record without a witness or a modular one without evaluations (`EvidenceMissing`).
///
/// A MODULAR record: its evaluations are the family of its boundary ([`family`]: [`decision_fields`], or the companion
/// family at [`Boundary::ModelValues`]), each at its place with its name, role and prime, no characteristic twice
/// (`FieldFamily`); a zero needs the FULL family, all zero (the combination [`fields_verdict`]; in the companion
/// family, every field saying the same); the one-field form is a faithful NON-ZERO witness only (the first field,
/// non-zero: final as in [`crate::exact::decide_in_fields`]); a short family for a zero is `FieldFamily`. Its
/// producers' fields are recorded (`ProducerFieldsMissing`) and EQUAL to `producers` (`ProducerFieldsMismatch`); no
/// independent field it evaluated is among them (`FieldsOverlap`). It names its operand (`OperandMissing`), and the
/// consumer replays it: no replay or a different digest is `OperandUnbound`, never a skipped comparison. An operand on
/// an exact record is replayed alike.
///
/// # Errors
///
/// [`GateRefusal`], the first found (obligations in their order).
pub fn verify(
    obligations: &[Identity],
    kept: &[Identity],
    certs: &[Certificate],
    producers: &[u64],
    replay: &dyn Fn(&Certificate) -> Option<String>,
    must_hold: bool,
) -> Result<GateReport, GateRefusal> {
    let refuse = |name: RefusalName, identity: Option<&Identity>, detail: String| GateRefusal {
        name,
        identity: identity.cloned().map(Box::new),
        detail,
    };
    let expected: BTreeSet<&Identity> = obligations.iter().collect();
    let kept: BTreeSet<&Identity> = kept.iter().collect();
    let mut by_identity: BTreeMap<&Identity, &Certificate> = BTreeMap::new();
    for c in certs {
        if by_identity.insert(&c.identity, c).is_some() {
            return Err(refuse(
                RefusalName::DuplicateEvidence,
                Some(&c.identity),
                "two records for one identity".into(),
            ));
        }
        if !expected.contains(&c.identity) {
            return Err(refuse(
                RefusalName::SubstitutedEvidence,
                Some(&c.identity),
                "a record for no obligation".into(),
            ));
        }
    }
    let bound: Vec<u64> = {
        let mut v = producers.to_vec();
        v.sort_unstable();
        v.dedup();
        v
    };
    let mut seen: BTreeSet<&Identity> = BTreeSet::new();
    let mut report = GateReport::default();
    for o in obligations {
        if !seen.insert(o) {
            return Err(refuse(
                RefusalName::DuplicateEvidence,
                Some(o),
                "an obligation listed twice (give each repetition its occurrence)".into(),
            ));
        }
        report.obligations += 1;
        let is_kept = kept.contains(&o);
        let Some(c) = by_identity.get(o) else {
            if is_kept && o.boundary.kind() == BoundaryKind::Discard {
                report.kept += 1;
                continue;
            }
            return Err(refuse(
                RefusalName::UnaccountedDecision,
                Some(o),
                if o.boundary.kind() == BoundaryKind::Discard {
                    "a candidate absent from the result without a record".into()
                } else {
                    "an obligation without a record".into()
                },
            ));
        };
        if let Verdict::Refused { name, detail } = &c.verdict {
            return Err(refuse(*name, Some(o), detail.clone()));
        }
        match &c.evidence {
            Evidence::Exact { witness } if witness.is_empty() => {
                return Err(refuse(
                    RefusalName::EvidenceMissing,
                    Some(o),
                    "an exact record without a witness".into(),
                ));
            }
            Evidence::Exact { .. } => {
                // An exact witness proves nothing by itself. The record carries its operand (the digest of the
                // canonical text it decides), that operand is the exact zero form (`EXACT_ZERO_TEXT`), and the
                // consumer re-establishes it on its OWN bound input: its replay below must give the same digest, i.e.
                // the canonical text the consumer computes from the input it bound is the zero form. An exact witness
                // witnesses a zero only.
                let Some(op) = &c.operand else {
                    return Err(refuse(
                        RefusalName::OperandMissing,
                        Some(o),
                        "an exact record without its operand (a witness alone proves nothing)"
                            .into(),
                    ));
                };
                if c.verdict != Verdict::Holds {
                    return Err(refuse(
                        RefusalName::SubstitutedEvidence,
                        Some(o),
                        "an exact witness witnesses a zero only".into(),
                    ));
                }
                if op.sha256 != sha256_hex(EXACT_ZERO_TEXT.as_bytes()) {
                    return Err(refuse(
                        RefusalName::SubstitutedEvidence,
                        Some(o),
                        "the operand of an exact witness is not the exact zero form".into(),
                    ));
                }
            }
            Evidence::Modular { fields, .. } => {
                if fields.is_empty() {
                    return Err(refuse(
                        RefusalName::EvidenceMissing,
                        Some(o),
                        "a modular record without evaluations".into(),
                    ));
                }
                // the family of the boundary: each evaluation is its field at its place, no characteristic twice
                let family = family(o.boundary);
                let mut primes: BTreeSet<u64> = BTreeSet::new();
                for (i, f) in fields.iter().enumerate() {
                    if !primes.insert(f.prime) {
                        return Err(refuse(
                            RefusalName::FieldFamily,
                            Some(o),
                            format!("the characteristic {} is evaluated twice", f.prime),
                        ));
                    }
                    let Some(df) = family.get(i) else {
                        return Err(refuse(
                            RefusalName::FieldFamily,
                            Some(o),
                            format!(
                                "{} evaluations, the family has {} fields",
                                fields.len(),
                                family.len()
                            ),
                        ));
                    };
                    if f.prime != df.prime || f.name != df.name || f.role != df.role {
                        return Err(refuse(
                            RefusalName::FieldFamily,
                            Some(o),
                            format!(
                                "evaluation {i} is {} {} ({}), the family's field {i} is {} {} ({})",
                                f.name, f.prime, f.role, df.name, df.prime, df.role
                            ),
                        ));
                    }
                }
                let zeros: Vec<bool> = fields.iter().map(|f| f.zero).collect();
                let says = if zeros.len() == family.len() {
                    if family.iter().any(|f| f.role == "standard") {
                        fields_verdict(&zeros).ok()
                    } else {
                        // the companion family: every field says the same, or nothing is said
                        zeros.iter().all(|z| *z == zeros[0]).then_some(zeros[0])
                    }
                } else if zeros == [false] {
                    // the faithful non-zero witness: non-zero in the first field is final
                    Some(false)
                } else {
                    return Err(refuse(
                        RefusalName::FieldFamily,
                        Some(o),
                        format!(
                            "a short family ({} of {} fields): a zero needs every field, only a non-zero in the first field is final",
                            zeros.len(),
                            family.len()
                        ),
                    ));
                };
                // the producers' fields: recorded, equal to those of the bound inputs, apart from EVERY independent
                // field of the family (the DECLARATION is checked, whatever the record evaluated; the non-zero
                // shortcut of the first field stands on disjoint declarations only)
                let Some(recorded) = &c.producer_fields else {
                    return Err(refuse(
                        RefusalName::ProducerFieldsMissing,
                        Some(o),
                        "the producers' fields are not declared".into(),
                    ));
                };
                let mut recorded = recorded.clone();
                recorded.sort_unstable();
                recorded.dedup();
                if recorded != bound {
                    return Err(refuse(
                        RefusalName::ProducerFieldsMismatch,
                        Some(o),
                        format!(
                            "the record's producers' fields {recorded:?} are not those of the bound inputs {bound:?}"
                        ),
                    ));
                }
                if let Some(f) = family
                    .iter()
                    .find(|f| f.role != "standard" && bound.contains(&f.prime))
                {
                    return Err(refuse(
                        RefusalName::FieldsOverlap,
                        Some(o),
                        format!(
                            "the independent field {} ({}) of the family is among the producers' declared fields",
                            f.prime, f.name
                        ),
                    ));
                }
                // the evaluations must say what the verdict says
                let expected = matches!(c.verdict, Verdict::Holds);
                if says != Some(expected) {
                    return Err(refuse(
                        RefusalName::SubstitutedEvidence,
                        Some(o),
                        "the evaluations do not give the verdict".into(),
                    ));
                }
                if c.operand.is_none() {
                    return Err(refuse(
                        RefusalName::OperandMissing,
                        Some(o),
                        "a modular record without its operand".into(),
                    ));
                }
            }
        }
        // the operand, where there is one, replays from the consumer's own inputs: a missing replay refuses
        if let Some(op) = &c.operand {
            match replay(c) {
                None => {
                    return Err(refuse(
                        RefusalName::OperandUnbound,
                        Some(o),
                        "the consumer has no replay of the operand".into(),
                    ));
                }
                Some(digest) if digest != op.sha256 => {
                    return Err(refuse(
                        RefusalName::OperandUnbound,
                        Some(o),
                        "the operand does not replay from its inputs".into(),
                    ));
                }
                Some(_) => {}
            }
        }
        match (&c.verdict, o.boundary.kind()) {
            (Verdict::Holds, BoundaryKind::Discard) if is_kept => {
                return Err(refuse(
                    RefusalName::SubstitutedEvidence,
                    Some(o),
                    "a kept candidate with a record that it is zero".into(),
                ));
            }
            (Verdict::Fails, BoundaryKind::Discard) if !is_kept => {
                return Err(refuse(
                    RefusalName::UnaccountedDecision,
                    Some(o),
                    "a candidate decided non-zero and absent from the result".into(),
                ));
            }
            (Verdict::Fails, BoundaryKind::Check) if must_hold => {
                return Err(refuse(
                    RefusalName::CheckFails,
                    Some(o),
                    c.proposition.clone(),
                ));
            }
            (Verdict::Holds, _) => report.holds += 1,
            _ => report.fails += 1,
        }
        if is_kept && matches!(c.verdict, Verdict::Fails) {
            report.kept += 1;
        }
    }
    Ok(report)
}

// ------------------------------------------------------------------------------ class-level obligations

/// The consumer's obligations at a class-level boundary (the reader's decoding at [`Boundary::ReadBack`]), DERIVED
/// FROM THE BOUND CLASSES BEFORE ANY DECODING: one identity per distinct class, in sorted order, of the call's
/// `scope`, `stage` and `check` (never from the records or the decoder's output). Verified with [`verify`] and
/// `must_hold` (a read-back must hold): an honest record per class passes; an omitted class refuses
/// `UnaccountedDecision`; a record for a class not bound refuses `SubstitutedEvidence`; a failing one `CheckFails`.
/// The alternative to records is the reader's verified class-level result for the same inventory,
/// [`consume_class_results`].
pub fn class_obligations(
    boundary: Boundary,
    scope: &str,
    stage: &str,
    check: &str,
    classes: &[Vec<String>],
) -> Vec<Identity> {
    let distinct: BTreeSet<&Vec<String>> = classes.iter().collect();
    distinct
        .into_iter()
        .map(|c| Identity::new(boundary, scope, stage, check, c))
        .collect()
}

/// The reader's verified class-level result of ONE class: what the reader's own class-level comparison returns for a
/// class (`forest_keys::ng_decode::decode_check`: the check in every field of [`decision_fields`], a disagreement of
/// the fields refused there by name, the counts of the first field), consumed here, never changed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassResult {
    /// The class (leg fields).
    pub class: Vec<String>,
    /// The comparisons the check made.
    pub compared: usize,
    /// The comparisons that differ.
    pub mismatches: usize,
}

/// Consumes the reader's verified class-level results for the inventory `obligations` ([`class_obligations`], derived
/// from the bound classes before decoding) in place of records: exactly one result per obligation's class, each with
/// ZERO mismatches.
///
/// # Errors
///
/// [`GateRefusal`]: `DuplicateEvidence` (two results for one class, or an obligation listed twice),
/// `SubstitutedEvidence` (a result for a class not bound), `UnaccountedDecision` (a bound class without its result),
/// `ReaderMismatch` (a result with mismatches).
pub fn consume_class_results(
    obligations: &[Identity],
    results: &[ClassResult],
) -> Result<GateReport, GateRefusal> {
    let refuse = |name: RefusalName, identity: Option<&Identity>, detail: String| GateRefusal {
        name,
        identity: identity.cloned().map(Box::new),
        detail,
    };
    let mut by_class: BTreeMap<&Vec<String>, &ClassResult> = BTreeMap::new();
    for r in results {
        if by_class.insert(&r.class, r).is_some() {
            return Err(refuse(
                RefusalName::DuplicateEvidence,
                None,
                format!("two results for the class {:?}", r.class),
            ));
        }
    }
    let bound: BTreeSet<&Vec<String>> = obligations.iter().map(|o| &o.class).collect();
    if let Some(r) = results.iter().find(|r| !bound.contains(&r.class)) {
        return Err(refuse(
            RefusalName::SubstitutedEvidence,
            None,
            format!("a result for the class {:?}, which is not bound", r.class),
        ));
    }
    let mut seen: BTreeSet<&Identity> = BTreeSet::new();
    let mut report = GateReport::default();
    for o in obligations {
        if !seen.insert(o) {
            return Err(refuse(
                RefusalName::DuplicateEvidence,
                Some(o),
                "an obligation listed twice".into(),
            ));
        }
        report.obligations += 1;
        let Some(r) = by_class.get(&o.class) else {
            return Err(refuse(
                RefusalName::UnaccountedDecision,
                Some(o),
                "a bound class without the reader's result".into(),
            ));
        };
        if r.mismatches > 0 {
            return Err(refuse(
                RefusalName::ReaderMismatch,
                Some(o),
                format!(
                    "the reader's check reports {} of {} comparisons differing",
                    r.mismatches, r.compared
                ),
            ));
        }
        report.holds += 1;
    }
    Ok(report)
}

// ------------------------------------------------------------------------------ the JSON form (hand-written)

const BOUNDARIES: [Boundary; 19] = [
    Boundary::OrderCheck,
    Boundary::CompareStores,
    Boundary::ReadBack,
    Boundary::KeyZero,
    Boundary::C9,
    Boundary::Support,
    Boundary::MultipletCheck,
    Boundary::RulesMin,
    Boundary::ModelValues,
    Boundary::Prune,
    Boundary::Vanishes,
    Boundary::TreeSideErasure,
    Boundary::WriterGroupZero,
    Boundary::WriterNonzero,
    Boundary::WriterIndexProduct,
    Boundary::WriterCoordinates,
    Boundary::StrictNormalisation,
    Boundary::FlavourCovariance,
    Boundary::ModelValuesNg,
];

const REFUSALS: [RefusalName; 18] = [
    RefusalName::FieldsDisagree,
    RefusalName::StandardPairDisagree,
    RefusalName::IndependentPairDisagree,
    RefusalName::FieldsOverlap,
    RefusalName::ProducerFieldsMissing,
    RefusalName::ProducerFieldsMismatch,
    RefusalName::FieldFamily,
    RefusalName::OperandMissing,
    RefusalName::EvidenceMissing,
    RefusalName::OperandUnbound,
    RefusalName::Undecided,
    RefusalName::UnaccountedDecision,
    RefusalName::DuplicateEvidence,
    RefusalName::SubstitutedEvidence,
    RefusalName::CheckFails,
    RefusalName::ReaderMismatch,
    RefusalName::NgEvidenceMismatch,
    RefusalName::BdPrunesNotCollected,
];

const DISPOSITIONS: [(Disposition, &str); 5] = [
    (Disposition::Admitted, "admitted"),
    (Disposition::Discarded, "discarded"),
    (Disposition::Erased, "erased"),
    (Disposition::Published, "published"),
    (Disposition::Kept, "kept"),
];

/// The object `v` at `path` of a [`CERTIFICATE_SCHEMA`] record holds no member outside `members`: an unknown member is
/// refused by name, as the result reader refuses one (`d18_result.rs`, `object`); a value that is no object is refused.
/// A missing member is refused by its own read (`power`, `word`, `operand`, `producer_fields` by name).
fn known_members(v: &Value, path: &str, members: &[&str]) -> Result<(), String> {
    let m = v
        .as_object()
        .ok_or_else(|| format!("{path}: not an object ({CERTIFICATE_SCHEMA})"))?;
    match m.keys().find(|k| !members.contains(&k.as_str())) {
        Some(k) => Err(format!(
            "UnknownMember: {path}.{k} is not a member of a {CERTIFICATE_SCHEMA} record (its members: {members:?}; refused by name)"
        )),
        None => Ok(()),
    }
}

fn get_str(v: &Value, k: &str) -> Result<String, String> {
    v[k].as_str()
        .map(str::to_owned)
        .ok_or_else(|| format!("{k}: not a string"))
}

fn get_u64(v: &Value, k: &str) -> Result<u64, String> {
    v[k].as_u64()
        .ok_or_else(|| format!("{k}: not an unsigned integer"))
}

fn get_u32(v: &Value, k: &str) -> Result<u32, String> {
    u32::try_from(get_u64(v, k)?).map_err(|e| format!("{k}: {e}"))
}

impl Boundary {
    /// The boundary of a stable name.
    pub fn from_name(name: &str) -> Option<Self> {
        BOUNDARIES.iter().copied().find(|b| b.name() == name)
    }
}

impl RefusalName {
    /// The refusal of a stable name.
    pub fn from_name(name: &str) -> Option<Self> {
        REFUSALS.iter().copied().find(|r| r.to_string() == name)
    }
}

impl Identity {
    fn to_json(&self) -> Value {
        json!({"boundary": self.boundary.name(), "scope": self.scope, "stage": self.stage, "check": self.check,
               "class": self.class, "key": self.key, "power": self.power, "word": self.word,
               "occurrence": self.occurrence, "multiplicity": self.multiplicity,
               "eta_power": self.eta_power, "components": self.components})
    }

    /// The identity of a record of [`CERTIFICATE_SCHEMA`]: every member REQUIRED (`multiplicity`, `eta_power` and
    /// `components` included); a missing or ill-typed member is a read error. `power` and `word` are required
    /// members too: a MISSING one is refused by its name; an explicit `null` is the declared absence.
    fn from_json(v: &Value) -> Result<Self, String> {
        // No unknown member
        known_members(
            v,
            "identity",
            &[
                "boundary",
                "scope",
                "stage",
                "check",
                "class",
                "key",
                "power",
                "word",
                "occurrence",
                "multiplicity",
                "eta_power",
                "components",
            ],
        )?;
        let b = get_str(v, "boundary")?;
        Ok(Self {
            boundary: Boundary::from_name(&b).ok_or_else(|| format!("boundary {b:?}"))?,
            scope: get_str(v, "scope")?,
            stage: get_str(v, "stage")?,
            check: get_str(v, "check")?,
            class: v["class"]
                .as_array()
                .ok_or("class: not a list")?
                .iter()
                .map(|x| {
                    x.as_str()
                        .map(str::to_owned)
                        .ok_or_else(|| "class: not strings".to_owned())
                })
                .collect::<Result<_, _>>()?,
            key: get_str(v, "key")?,
            power: match v.get("power").ok_or(
                "power: missing (refused by name; an explicit null is the declared absence)",
            )? {
                Value::Null => None,
                x => Some(x.as_i64().ok_or("power: not an integer")?),
            },
            word: match v.get("word").ok_or(
                "word: missing (refused by name; an explicit null is the declared absence)",
            )? {
                Value::Null => None,
                x => Some(x.as_str().ok_or("word: not a string")?.to_owned()),
            },
            occurrence: get_u32(v, "occurrence")?,
            multiplicity: get_u32(v, "multiplicity")?,
            eta_power: get_u32(v, "eta_power")?,
            components: v["components"]
                .as_array()
                .ok_or("components: not a list")?
                .iter()
                .map(|x| {
                    x.as_u64()
                        .and_then(|n| u32::try_from(n).ok())
                        .ok_or_else(|| "components: not unsigned integers of u32".to_owned())
                })
                .collect::<Result<_, _>>()?,
        })
    }
}

impl Certificate {
    /// The JSON form of a record (one line of `certificates.jsonl`).
    pub fn to_json(&self) -> Value {
        let disposition = DISPOSITIONS
            .iter()
            .find(|(d, _)| *d == self.disposition)
            .map_or("kept", |(_, n)| *n);
        let verdict = match &self.verdict {
            Verdict::Holds => json!({"verdict": "holds"}),
            Verdict::Fails => json!({"verdict": "fails"}),
            Verdict::Refused { name, detail } => {
                json!({"verdict": "refused", "name": name.to_string(), "detail": detail})
            }
        };
        let evidence = match &self.evidence {
            Evidence::Exact { witness } => json!({"kind": "exact", "witness": witness}),
            Evidence::Modular {
                fields,
                dims,
                samples,
            } => json!({
                "kind": "modular",
                "fields": fields.iter().map(|f| json!({"name": f.name, "role": f.role, "prime": f.prime, "zero": f.zero})).collect::<Vec<_>>(),
                "dims": dims,
                "samples": samples,
            }),
        };
        json!({
            "schema": self.schema,
            "identity": self.identity.to_json(),
            "proposition": self.proposition,
            "disposition": disposition,
            "verdict": verdict,
            "operand": self.operand.as_ref().map(|o| json!({"sha256": o.sha256, "inputs": o.inputs})),
            "producer_fields": match &self.producer_fields {
                None => Value::Null,
                Some(p) if p.is_empty() => json!(EXACT_INPUTS),
                Some(p) => json!(p),
            },
            "evidence": evidence,
        })
    }

    /// A record from its JSON form; another schema (`/3` and `/2` included), an unknown name or a missing member is
    /// refused. A MISSING `operand` (or identity `power` or `word`) is refused by its name; an explicit `null` is
    /// the declared absence.
    ///
    /// # Errors
    ///
    /// What does not read.
    pub fn from_json(v: &Value) -> Result<Self, String> {
        let schema = get_str(v, "schema")?;
        if schema != CERTIFICATE_SCHEMA {
            return Err(format!(
                "schema {schema:?}: only {CERTIFICATE_SCHEMA} is read (a record of an earlier schema is refused, nothing is defaulted)"
            ));
        }
        // No unknown member, in the record and in each of its objects (below)
        known_members(
            v,
            "record",
            &[
                "schema",
                "identity",
                "proposition",
                "disposition",
                "verdict",
                "operand",
                "producer_fields",
                "evidence",
            ],
        )?;
        let d = get_str(v, "disposition")?;
        let disposition = DISPOSITIONS
            .iter()
            .find(|(_, n)| *n == d)
            .map(|(x, _)| *x)
            .ok_or_else(|| format!("disposition {d:?}"))?;
        let vv = &v["verdict"];
        let verdict = match get_str(vv, "verdict")?.as_str() {
            "holds" => {
                known_members(vv, "verdict", &["verdict"])?;
                Verdict::Holds
            }
            "fails" => {
                known_members(vv, "verdict", &["verdict"])?;
                Verdict::Fails
            }
            "refused" => {
                known_members(vv, "verdict", &["verdict", "name", "detail"])?;
                let n = get_str(vv, "name")?;
                Verdict::Refused {
                    name: RefusalName::from_name(&n).ok_or_else(|| format!("refusal {n:?}"))?,
                    detail: get_str(vv, "detail")?,
                }
            }
            x => return Err(format!("verdict {x:?}")),
        };
        let operand = match v.get("operand").ok_or(
            "operand: missing (refused by name; an explicit null is the declared absence)",
        )? {
            Value::Null => None,
            o => Some(Operand {
                sha256: {
                    known_members(o, "operand", &["sha256", "inputs"])?;
                    get_str(o, "sha256")?
                },
                inputs: o["inputs"]
                    .as_array()
                    .ok_or("inputs: not a list")?
                    .iter()
                    .map(|x| {
                        x.as_str()
                            .map(str::to_owned)
                            .ok_or_else(|| "inputs: not strings".to_owned())
                    })
                    .collect::<Result<_, _>>()?,
            }),
        };
        // An EMPTY list is ambiguous (it may be missing, or declared as none, under one schema): refused; exact inputs
        // are said by EXACT_INPUTS; a MISSING `producer_fields` is refused by its name (it must not read as None, the
        // declared absence); an explicit `null` is the declared absence
        let producer_fields = match v.get("producer_fields").ok_or(
            "producer_fields: missing (refused by name; an explicit null is the declared absence)",
        )? {
            Value::Null => None,
            Value::String(s) if s == EXACT_INPUTS => Some(Vec::new()),
            Value::Array(a) if a.is_empty() => {
                return Err(format!(
                    "producer_fields: an EMPTY list is ambiguous (missing in older files, declared none in newer ones, under {CERTIFICATE_SCHEMA_R6}): refused; exact inputs are {EXACT_INPUTS:?} ({CERTIFICATE_SCHEMA})"
                ));
            }
            Value::Array(a) => Some(
                a.iter()
                    .map(|x| {
                        x.as_u64()
                            .ok_or_else(|| "producer_fields: not integers".to_owned())
                    })
                    .collect::<Result<_, _>>()?,
            ),
            x => {
                return Err(format!(
                    "producer_fields: {x} is neither a list of primes nor {EXACT_INPUTS:?} of {CERTIFICATE_SCHEMA} (schema {schema:?})"
                ));
            }
        };
        let ev = &v["evidence"];
        let evidence = match get_str(ev, "kind")?.as_str() {
            "exact" => {
                known_members(ev, "evidence", &["kind", "witness"])?;
                Evidence::Exact {
                    witness: get_str(ev, "witness")?,
                }
            }
            "modular" => Evidence::Modular {
                fields: ev["fields"]
                    .as_array()
                    .ok_or("fields: not a list")?
                    .iter()
                    .map(|f| {
                        known_members(f, "evidence.fields[]", &["name", "role", "prime", "zero"])?;
                        Ok(FieldOutcome {
                            name: get_str(f, "name")?,
                            role: get_str(f, "role")?,
                            prime: get_u64(f, "prime")?,
                            zero: f["zero"].as_bool().ok_or("zero: not a boolean")?,
                        })
                    })
                    .collect::<Result<_, String>>()?,
                dims: ev["dims"]
                    .as_array()
                    .ok_or("dims: not a list")?
                    .iter()
                    .map(|x| {
                        x.as_u64()
                            .and_then(|n| usize::try_from(n).ok())
                            .ok_or_else(|| "dims: not integers".to_owned())
                    })
                    .collect::<Result<_, _>>()?,
                samples: {
                    known_members(ev, "evidence", &["kind", "fields", "dims", "samples"])?;
                    get_str(ev, "samples")?
                },
            },
            x => return Err(format!("evidence {x:?}")),
        };
        let identity = Identity::from_json(&v["identity"])?;
        Ok(Self {
            schema,
            identity,
            proposition: get_str(v, "proposition")?,
            disposition,
            verdict,
            operand,
            producer_fields,
            evidence,
        })
    }
}

// ------------------------------------------------------------------------------ the invocation record of a boundary

/// The format of [`Invocation`].
pub const INVOCATION_SCHEMA: &str = "gamma5-boundary-invocation/1";

/// The record of ONE successful invocation of a certified boundary: bound to its input (digest), its candidates (the
/// obligations, from the input), its survivors (from the result, with the result's digest) and its verified evidence
/// (the digest of the records; their number, ZERO included: an all-kept invocation has a record too). A consumer that
/// finds no invocation record for a dependent operation refuses, also when the sink is empty.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Invocation {
    /// The boundary.
    pub boundary: Boundary,
    /// sha256 of the input's canonical text (the records' scope).
    pub input_sha256: String,
    /// The candidates (the input's classes), in order.
    pub candidates: Vec<Vec<String>>,
    /// The survivors (the result's classes), in order.
    pub survivors: Vec<Vec<String>>,
    /// sha256 of the result's canonical text.
    pub result_sha256: String,
    /// The number of records (dropped candidates), 0 included.
    pub records: usize,
    /// sha256 of the records' JSON lines (of the empty text for none).
    pub records_sha256: String,
    /// The producers' fields bound to the input.
    pub producer_fields: Vec<u64>,
}

impl Invocation {
    /// The JSON form (one line beside the step's results).
    pub fn to_json(&self) -> Value {
        json!({
            "schema": INVOCATION_SCHEMA,
            "boundary": self.boundary.name(),
            "input_sha256": self.input_sha256,
            "candidates": self.candidates,
            "survivors": self.survivors,
            "result_sha256": self.result_sha256,
            "records": self.records,
            "records_sha256": self.records_sha256,
            "producer_fields": self.producer_fields,
        })
    }
}

/// sha256 of the records' JSON lines (as [`write_jsonl`] writes them).
pub fn records_sha256(certs: &[Certificate]) -> String {
    let mut text = String::new();
    for c in certs {
        text.push_str(&c.to_json().to_string());
        text.push('\n');
    }
    sha256_hex(text.as_bytes())
}
