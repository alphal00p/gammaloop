//! THE DIRECT CLOSING (the direct subtraction method): one order `l` of the direct (coloured-vertex, no `eta`) method
//! for a target `T`, `1 <= l <= T`, on bound class records, with its store, its certificates and its report; and the
//! ONE composition of the insertion store of the next order.
//!
//! The module calls shared libraries as functions and never the tagged step's admission
//! (`order_loop::admit_lower_store`, `lower_entries`) or formation (`tree_side::form_order`).
//!
//! # The order-`l` direct store for target `T`
//!
//! | entry | for | loop order | role | bookkeeping | vertex | keys (all present) |
//! |---|---|---|---|---|---|---|
//! | `deltaS<j>` | `1 <= j <= l` | `j` | `ct_singular` | `Common` | yes | `(0,-k)`, `k = 1..=j` |
//! | `DeltaS<j>` | `1 <= j <= l` | `j` | `ct_finite` | `Common` | yes | `(0,0)` |
//! | `a<j>` | `1 <= j <= min(l, T-1)` | `j` | `breaking` | `Common` | yes | `(0,n)`, `n = 0..=T-j` |
//!
//! Anything else is refused at admission ([`admit_lower`]). Values carry the loop factor of their order; a zero slot is
//! stored as `LocalFunctional::default()`.
//!
//! # What does not exist yet (no stand-in; the module refuses by name)
//!
//! The certified prune inside `Brst::breaking`/`bd_image` (every `Prune` record refuses `UnaccountedDecision`), the emitters of the
//! shared deciders and the boundary `FitVerification` (every obligation without a record refuses
//! `UnaccountedDecision`); `sm_ng` functions (a symbolic model is [`Model::is_symbolic`]; the owed names that remain
//! are the graded route's refusals, the strict readers' and M13's public entry without a binding). The failing part of
//! an N2/N3 obstruction (`NoSolution::failing_part`, its gauge factors and leg class) is named by the solve's refusal;
//! a path without it names the stage and the component and demands none.

mod admission;
mod close;
mod closing;
mod compose;
mod composing;
mod decide;
mod diagnostic;
mod entries;
mod f1;
mod gate;
mod prunes;
mod restore;
mod scope;
mod second;
mod solve;
mod stage4;
mod step;
#[cfg(test)]
mod tests;

use std::collections::BTreeSet;

use serde_json::{Value, json};

use crate::spec::Model;
use crate::store::{Bookkeeping, LaurentKey, Role};

pub use admission::{AdmittedLower, admit_lower};
pub use closing::{StepOutput, producer_scope_step, step};
pub use scope::{D4_NOT_RUN_IN_SCOPE, StepScope};
pub use second::JoinedCampaign;
pub use stage4::{STAGE4_CHECK_FORMAT, SolvedStore, Stage4Output, stage4_check};
pub use f1::{F1_FORMAT, F1Inputs, F1Output, PinnedFile, ReportedStore, f1_compare};
pub use compose::{
    BoundPublication, Composed, DIRECT_M13_RULE, PublishedFiles, RunModelAdmission, VerifiedPublication, actual_layout,
    admit_run_model, bind_publication, composition, layout_hash, publication_manifest, verify_publication,
};
pub use close::{RestoringInput, fit_basis, restoring_input};
pub use composing::{CompositionInputs, CompositionOutput, composition_step, producer_scope_composition};
pub use decide::producer_scope_admission;
pub(crate) use diagnostic::read_ghost_one_space;
pub use diagnostic::{EmptyStamp, SubsetFits, SubsetReadouts, WithProvedEmpty, subset_fit, subset_readouts};
pub use step::{
    DirectStepInputs, LIMIT_BASIS_PRIMES_FROM_LINE_ARITHMETIC, LIMIT_ERASED_EXACT_ONLY,
    LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE, LIMIT_FIT_VERIFICATION_BOUNDARY_OWED, LIMIT_RECEIPTS_UNVERIFIED,
    LIMIT_RESTORING_SOLVE_RECORDS_OWED, Refused, admit_run_evidence, admitted_operators, graph_eligibility,
    lower_options_at, read_direct_binding,
};

/// The producer name every direct store and report carries (`provenance.producer`).
pub const PRODUCER: &str = "direct_closing";

/// The value form of the direct method (`provenance.value_form`).
pub const VALUE_FORM: &str = crate::direct::DIRECT_KEY_FORM;

macro_rules! refusals {
    ($($name:ident),* $(,)?) => {
        /// Every refusal of the module BY NAME: the variant's name is the first word of its text. `Gate` carries the
        /// certificate gate's own names; `Binding` the binding's admission's own (inner) names, typed
        /// (`VerifiedBinding::admit_typed`); `Layer` the reader's, the plan's and a layer's own refusal (its text
        /// names it).
        #[derive(Clone, Debug, PartialEq, Eq)]
        pub enum DirectClosingError {
            $(
                #[doc = concat!("`", stringify!($name), "`.")]
                $name(String),
            )*
            /// A refusal of the certificate gate (`certificate::verify`), by its own name.
            Gate(crate::certificate::GateRefusal),
            /// A refusal of the binding's admission (`VerifiedBinding::admit_typed`, the admission inside it), by
            /// its own (inner) name, typed where it is detected.
            Binding(crate::mu_ladder::binding::BindingRefusal),
            /// A refusal of a shared layer (binding, reader, plan, store, functional), its text naming it.
            Layer(String),
        }

        impl DirectClosingError {
            /// The refusal's name.
            #[must_use]
            pub fn name(&self) -> String {
                match self {
                    $( Self::$name(_) => stringify!($name).to_owned(), )*
                    Self::Gate(g) => g.name.to_string(),
                    Self::Binding(b) => b.name.to_owned(),
                    Self::Layer(_) => "Layer".to_owned(),
                }
            }

            /// What happened.
            #[must_use]
            pub fn detail(&self) -> String {
                match self {
                    $( Self::$name(d) => d.clone(), )*
                    // from the typed fields, WITHOUT the name (`Display` is "name: detail (identity)";
                    // nothing is stripped from a text)
                    Self::Gate(g) => format!("{} ({:?})", g.detail, g.identity),
                    Self::Binding(b) => b.detail().to_owned(),
                    Self::Layer(d) => d.clone(),
                }
            }
        }

        /// The names of every refusal variant (for the gate's coverage test).
        pub const REFUSAL_NAMES: &[&str] = &[ $( stringify!($name), )* ];
    };
}

// Fourteen names of refusals that nothing in this module gives yet are not variants (`OutOfNgSupport`,
// `NgEvidenceMismatch`, `SymbolicReaderOwed`, `FlavourCovarianceFails`, `NonHermitianRestoring`, `RestoringUndecided`,
// `RestoringReconstruction`, `MultiplicityInOperator`, `BreakingOutOfSupport`, `NotStrict`, `FlavourStructureMissing`,
// `DirectRecordsInTaggedStep`, `ReaderMismatch`, `BasesSampling`): each comes with its feature and a test in which it
// is given. `DirectRecordsInTaggedStep` stays the tagged door's own text (`mu_ladder::order_l`).
refusals! {
    // admission
    OrderOutsideTarget, LowerProducerNotPinned, LowerProducerUnreadable, LowerProducerNotThePin,
    LowerProducerMalformed, LowerStoreUnreadable, LowerStoreNotTheProducers, LowerStoreMalformed, LowerProducerOrder,
    LowerProducerTarget, LowerProducerUnbound, TaggedLowerStore, LowerProducerNotDirectClosing,
    DirectLowerOptionMismatch, LowerStoreTarget, LowerStampMismatch, TaggedRemainderInDirectStore,
    LowerStoreWrongOrder, UnexpectedLowerEntry, MissingLowerRecord, MissingSource, LowerEntryShape, LowerKeySet,
    LowerNormalisationNotStrict, DeltaSNotFourDimensional, SourceNotOfStore, N1Fails, ModelAdmission,
    SymbolicModelAdmissionOwed, DirectAdmissionBeyondOrderThree,
    // composition
    EpsTermInSource, SourceOneLegClassOwed,
    // step
    OrderThreeTreeTermsOwed, NoLowerStore, LowerAtOrderOne, TaggedDataInDirectStep, MixedForms,
    OptionNotTheRecords, IncompleteConstant, RunEvidenceMissing, FlaggedConstant, OneDeciderErasure,
    ReceiptsNotInVerdict, MixedExternalSpace, PhysicalOnlyOnGhostZero, HattedInPhysicalOnly,
    DirectBindingNotGateVerdict, ProducerFieldsMissing, ForeignSource, SourceAghClass, CountertermAghClass,
    NonAdmittedConstant, SymbolicSamplingCheckOwed, SymbolicSupportCheckOwed, PhysicalOnlyCarrierOwed,
    MissingPoleFit, NamedConstantInPole, NamedConstantInConstant, PoleIdentityFails, ConstantNotFitted,
    HattedPartInConstant, D4Fails, SourceProjectionFails,
    // A declared constant ADMITTED at its class key (ghost 0 `(0, 1)`, ghost 1 `(0, 0)` at order 3) is not
    // closable yet: the closing of constant channels is not built
    ConstantChannelClosingOwed,
    // the solve's outcome (step 11)
    NoSolutionUnderN4, N1N3Obstruction, ExistenceUntyped, Anomaly, NotUnique, VerificationFails, SolveMatching,
    ResidualFails,
    // the gate's own module refusal, the output
    UnaccountedDecision, OutputNotEmpty,
    // the binding of an admitted lower solution and of the published model (compared by exact replay only)
    AdmittedLowerMismatch, ExternalSpaceUnattested, WriterCertificatesOwed,
    PublicationManifestMismatch, ExactComparisonUnavailable,
    // The admitted verdict's option against the run's configured one
    DirectBindingOptionMismatch,
    // `--provisional-direct`: the tagged step's fit guard at step 6
    // (`mu_ladder::order_l::refuse_unverified_fits`, its name `order_l::UNVERIFIED_FIT`)
    UnverifiedFit,
    // The step's scope against the run's (plan, verdict), the scope's fit marks, the lower store's scope, and the
    // post-solve stage-4 check
    UnknownStageScope, UnlistedStageInScope, StageScopeNotCovered, StageScopeVerdictNotThePlans, StageScopeFitMismatch,
    LowerStoreStage4Unchecked, SolvedStoreNotThePin, Stage4CheckScopeMismatch, Stage4CheckNotThisRun,
    Stage4CheckSingularMismatch, Stage4DeltaSMismatch, Stage4CheckFails, Stage4PlanlessNotRestored,
    // A restricted step's stage 1 against the verified ghost-zero enumeration
    StageOneNotGhostZero,
    // The comparison of two verdicts' stores
    F1PinMismatch, F1ScopeMismatch, F1RunMismatch, F1InventoryMismatch, F1DeferredMismatch, F1DeferredNotRestored,
    F1S2NotChecked, F1EntryMismatch,
    // The retrospective path (`crate::model_admission`): the model admission record under the step's target
    // rule; the text names the inner refusal (`ModelAdmissionRecordOwed`, ...)
    ModelAdmissionRecord,
    // an order computed in two campaigns: the two are not of one order, or the proof of the join is not of the files
    // read here
    JoinedCampaignsDiffer, JoinProofNotOfThisStep,
}

impl std::fmt::Display for DirectClosingError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Gate(g) => write!(f, "{g}"),
            Self::Binding(b) => write!(f, "{b}"),
            Self::Layer(d) => write!(f, "{d}"),
            _ => write!(f, "{}: {}", self.name(), self.detail()),
        }
    }
}

impl std::error::Error for DirectClosingError {}

/// Shorthand of the module.
pub type Res<T> = Result<T, DirectClosingError>;

pub(crate) fn layer(what: &str, e: impl std::fmt::Display) -> DirectClosingError {
    DirectClosingError::Layer(format!("{what}: {e}"))
}

// ------------------------------------------------------------------------------------------ the process

static SERIAL: std::sync::Mutex<()> = std::sync::Mutex::new(());

/// THE process-wide lock of the module: EVERY public entry ([`admit_lower`], `composition`, `step`,
/// `admit_run_model`) takes it, installs the required producer fields bound to its token (or the step's declared
/// fields) under it, and holds it through the end of its verifications (the certificate sink, the admission scope
/// and the producer fields are process-wide). Not re-entrant: a public entry takes it once and calls the unlocked
/// bodies.
#[cfg(not(test))]
pub(crate) fn serial() -> std::sync::MutexGuard<'static, ()> {
    SERIAL.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// The thread that last took [`SERIAL`] (tests only: the re-entry detector of [`serial`]).
#[cfg(test)]
static SERIAL_OWNER: std::sync::Mutex<Option<std::thread::ThreadId>> = std::sync::Mutex::new(None);

/// How long a thread that already holds [`SERIAL`] waits on it again before the detector ends it (tests only).
#[cfg(test)]
pub(crate) const SERIAL_REENTRY_WAIT: std::time::Duration = std::time::Duration::from_secs(15);

/// THE lock, under `#[cfg(test)]` with a RE-ENTRY DETECTOR: the same mutex, taken by polling; a thread that waits on
/// it while it holds it itself (a public locking entry called under the lock: a deadlock) panics after
/// [`SERIAL_REENTRY_WAIT`], which unwinds its outer guard, so a test of such a mutant fails by its timeout and never
/// hangs the suite. Production [`serial`] is the plain blocking lock.
#[cfg(test)]
pub(crate) fn serial() -> std::sync::MutexGuard<'static, ()> {
    use std::sync::{PoisonError, TryLockError};
    let me = std::thread::current().id();
    let owner = || *SERIAL_OWNER.lock().unwrap_or_else(PoisonError::into_inner);
    let mut reentered: Option<std::time::Instant> = None;
    loop {
        let got = match SERIAL.try_lock() {
            Ok(g) => Some(g),
            Err(TryLockError::Poisoned(p)) => Some(p.into_inner()),
            Err(TryLockError::WouldBlock) => None,
        };
        if let Some(g) = got {
            *SERIAL_OWNER.lock().unwrap_or_else(PoisonError::into_inner) = Some(me);
            return g;
        }
        if owner() == Some(me) {
            let since = *reentered.get_or_insert_with(std::time::Instant::now);
            assert!(
                since.elapsed() < SERIAL_REENTRY_WAIT,
                "direct_closing::serial() re-entered by the thread that holds it: a public locking entry under the lock (a deadlock)"
            );
        } else {
            reentered = None;
        }
        std::thread::sleep(std::time::Duration::from_millis(1));
    }
}

/// The identity of a loaded model that an [`AdmittedLower`] binds: the sha256 of the model's canonical bytes
/// ([`model_canonical_bytes`]: never a derived `Debug` text).
#[must_use]
pub fn model_identity(model: &Model) -> String {
    crate::certificate::sha256_hex(&model_canonical_bytes(model))
}

/// The canonical bytes of a loaded model: its validated specification written field by field from the TYPED
/// specification (every field destructured, so that a new field fails to compile here; every list in its declared
/// order; a rational in its reduced text; a representation by its kind, a charge as `{"charge": q}`), in the canonical
/// JSON form of [`crate::index_model::canonical_json_bytes`] (keys sorted by byte order, no whitespace).
#[must_use]
pub fn model_canonical_bytes(model: &Model) -> Vec<u8> {
    use crate::spec::{
        FermionMultiplet, GaugeParameter, ModelSpec, Parameter, PotentialTerm, Regularisation, ScalarMultiplet,
        YukawaTerm,
    };
    fn rep(r: &crate::groups::Rep) -> Value {
        use crate::groups::Rep;
        match r {
            Rep::Singlet => json!("singlet"),
            Rep::Fundamental => json!("fundamental"),
            Rep::Antifundamental => json!("antifundamental"),
            Rep::Adjoint => json!("adjoint"),
            Rep::Charge(q) => json!({"charge": q.to_string()}),
        }
    }
    let reps = |r: &[(String, crate::groups::Rep)]| r.iter().map(|(g, x)| json!([g, rep(x)])).collect::<Vec<_>>();
    let ModelSpec {
        name,
        generations,
        group,
        fermions,
        scalars,
        parameters,
        potential,
        yukawas,
        gauge_fixing,
        regularisation,
    } = model.spec();
    let gauge: Vec<Value> = group
        .factors()
        .iter()
        .map(|f| json!({"name": f.name(), "group": f.group_name(), "coupling": f.coupling()}))
        .collect();
    let fermions: Vec<Value> = fermions
        .iter()
        .map(|FermionMultiplet { name, chirality, reps: r, flavoured }| {
            let chirality = match chirality {
                crate::fields::Chirality::Left => "L",
                crate::fields::Chirality::Right => "R",
            };
            json!({"name": name, "chirality": chirality, "reps": reps(r), "flavoured": flavoured})
        })
        .collect();
    let scalars: Vec<Value> = scalars
        .iter()
        .map(|ScalarMultiplet { name, complex, reps: r, flavoured }| {
            json!({"name": name, "complex": complex, "reps": reps(r), "flavoured": flavoured})
        })
        .collect();
    let parameters: Vec<Value> = parameters
        .iter()
        .map(|Parameter { name, real, flavour }| json!({"name": name, "real": real, "flavour": flavour}))
        .collect();
    let potential: Vec<Value> = potential
        .iter()
        .map(|PotentialTerm { coupling, bilinears, factor }| {
            json!({"coupling": coupling, "bilinears": bilinears, "factor": factor.to_string()})
        })
        .collect();
    let yukawa: Vec<Value> = yukawas
        .iter()
        .map(|YukawaTerm { coupling, fermion_bar, scalar, fermion }| {
            json!({"coupling": coupling, "fermion_bar": fermion_bar, "scalar": scalar, "fermion": fermion})
        })
        .collect();
    let gauge_fixing = match gauge_fixing {
        GaugeParameter::Parameter(p) => json!({"parameter": p}),
        GaugeParameter::Number(q) => json!({"number": q.to_string()}),
    };
    let regularisation = match regularisation {
        Regularisation::Bmhv => "bmhv",
    };
    // A numeric multiplicity is written as the number it is (byte-identical to the base's `usize`), a symbolic
    // one as its symbol
    let generations = match generations {
        crate::spec::Multiplicity::Number(n) => json!(n),
        crate::spec::Multiplicity::Symbol(s) => json!(s),
    };
    crate::index_model::canonical_json_bytes(&json!({
        "name": name, "generations": generations, "gauge": gauge, "fermions": fermions, "scalars": scalars,
        "parameters": parameters, "potential": potential, "yukawa": yukawa, "gauge_fixing": gauge_fixing,
        "regularisation": regularisation,
    }))
}

// ------------------------------------------------------------------------------------------ the symbolic arm

/// Whether `model` is a symbolic (`N_g`) model: [`Model::is_symbolic`] (the one-family model is not). Every
/// symbolic arm of the module is reached through this ONE predicate and refuses by its `*Owed` name
/// ([`symbolic_owed`]) until the function is merged.
#[must_use]
pub fn is_symbolic(model: &Model) -> bool {
    // TEST DOUBLE ONLY: the unit tests reach each symbolic arm through its real path
    #[cfg(test)]
    if decide::test_double::symbolic_is_on() {
        return true;
    }
    model.is_symbolic()
}

/// The refusal of a symbolic arm whose function is still owed.
pub(crate) fn symbolic_owed(make: fn(String) -> DirectClosingError, what: &str) -> DirectClosingError {
    make(format!(
        "{what}: the function for a symbolic model is not built; refused on a symbolic model"
    ))
}

// ------------------------------------------------------------------------------------------ the store's shape

/// One row of the exact shape of an order-`l` direct store for target `T`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EntryShape {
    /// The entry's name.
    pub name: String,
    /// Its loop order.
    pub loop_order: u32,
    /// Its role.
    pub role: Role,
    /// Its bookkeeping (always `Common`).
    pub bookkeeping: Bookkeeping,
    /// A vertex (always true).
    pub vertex: bool,
    /// Its keys, all present.
    pub keys: BTreeSet<LaurentKey>,
}

/// The name of the singular counterterm of order `j`.
#[must_use]
pub fn singular_name(j: u32) -> String {
    format!("deltaS{j}")
}

/// The name of the restoring counterterm of order `j`.
#[must_use]
pub fn restoring_name(j: u32) -> String {
    format!("DeltaS{j}")
}

/// The name of the source of order `j`.
#[must_use]
pub fn source_name(j: u32) -> String {
    format!("a{j}")
}

/// The exact shape of the order-`l` direct store of target `target`, in the order the table lists: per `j`,
/// `deltaS<j>`, `DeltaS<j>`, then `a<j>` where it exists.
#[must_use]
pub fn store_shape(l: u32, target: u32) -> Vec<EntryShape> {
    let mut out = Vec::new();
    for j in 1..=l {
        out.push(EntryShape {
            name: singular_name(j),
            loop_order: j,
            role: Role::CtSingular,
            bookkeeping: Bookkeeping::Common,
            vertex: true,
            keys: (1..=j).map(|k| (0u32, -(k as i32))).collect(),
        });
        out.push(EntryShape {
            name: restoring_name(j),
            loop_order: j,
            role: Role::CtFinite,
            bookkeeping: Bookkeeping::Common,
            vertex: true,
            keys: [(0u32, 0i32)].into_iter().collect(),
        });
        if j < target {
            out.push(EntryShape {
                name: source_name(j),
                loop_order: j,
                role: Role::Breaking,
                bookkeeping: Bookkeeping::Common,
                vertex: true,
                keys: (0..=(target - j)).map(|n| (0u32, n as i32)).collect(),
            });
        }
    }
    out
}

/// The normalisation rule text `DeltaS<j>` of a direct store records, EXACTLY.
#[must_use]
pub fn rule_text(j: u32) -> String {
    crate::order_loop::default_rule_text(j)
}

/// The entry names of the tagged bookkeeping that a direct store never holds.
#[must_use]
pub fn is_tagged_remainder(name: &str) -> bool {
    let stem = |p: &str| {
        name.strip_prefix(p)
            .is_some_and(|r| !r.is_empty() && r.bytes().all(|b| b.is_ascii_digit()))
    };
    stem("hatDelta") || stem("E") || stem("Lambda")
        || (name.starts_with("deltaS") && name.ends_with("_eta"))
}

/// The order of an entry name of the table (`deltaS<j>`, `DeltaS<j>`, `a<j>`), or `None`.
#[must_use]
pub fn table_order(name: &str) -> Option<u32> {
    for p in ["deltaS", "DeltaS", "a"] {
        if let Some(r) = name.strip_prefix(p)
            && !r.is_empty()
            && r.bytes().all(|b| b.is_ascii_digit())
            && !r.starts_with('0')
        {
            return r.parse().ok();
        }
    }
    None
}

/// Whether a report or store provenance carries the direct stamp (the value form of the direct method, at its top
/// level as this module writes it, or under `direct` as the runner wrote it).
#[must_use]
pub fn has_direct_stamp(v: &Value) -> bool {
    v["value_form"] == VALUE_FORM || v["direct"]["value_form"] == VALUE_FORM
}

/// The stamp fields of a direct store's provenance (check 6 compares the WHOLE provenance, these among it).
pub const STAMP_FIELDS: [&str; 6] = ["producer", "order", "target", "value_form", "direct_option", "binding"];

/// Section 1's provenance of an order-`l` direct store, ALL REQUIRED (check 6): the stamp fields, `final`,
/// `prime_sampling`, `external_space` (one per order `j <= l`); at `l >= 2` also [`PROVENANCE_LOWER_CHAIN`].
pub const PROVENANCE_REQUIRED: [&str; 9] = [
    "producer", "order", "target", "value_form", "direct_option", "binding", "final", "prime_sampling", "external_space",
];

/// The lower chain's digests of an order-`l >= 2` store's provenance (as `order_l::lower_provenance`).
pub const PROVENANCE_LOWER_CHAIN: [&str; 3] = ["lower_store_sha256", "producer_report_sha256", "producer_report_pin"];

/// The keys a producer report's `provenance` carries and its store's never does: the step's `inputs_allow_final` for
/// the CLI's seal and the seal's `outcome` (`mu_ladder::provenance::seal`; it also rewrites `final`, which for a
/// passing step is the store's); the `sampling` and `producer_offsets`, which the writer reads from a producer
/// report (`order_l::producer_offsets`; the store keeps `prime_sampling`). Check 6 compares every other key.
pub const PROVENANCE_REPORT_ONLY: [&str; 4] = ["inputs_allow_final", "outcome", "sampling", "producer_offsets"];
